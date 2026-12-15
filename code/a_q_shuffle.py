#!/usr/bin/env python
"""
q 的置换检验：破坏「q 与 p 的同向性」，保留「q 的全部离散」

为什么需要它：`a5_q.py` 的 CF1（令 q ≡ q̄）在 q̄ ≪ p̄ 时并不是中性的「冻结 q」——
它同时把污染的整体位移（向 q̄ 靠）也删掉了。此时 rho 回升可以完全与「离散」无关。
本脚本只置换、不删除：q_i 的取值集合与分布原封不动，只打乱它与 p_i 的配对。

    p̃_i = [(called_i - nfp_i)·p_tp_i + nfp_i·q'_i] / called_i

判读：
  rho_obs > perm 的 97.5%  → 实测的同向对齐在**保护**秩（打乱后更差）
  rho_obs < perm 的 2.5%   → 实测的对齐在**破坏**秩（打乱反而更好）
  落在区间内              → 对齐无贡献，rho 由别的东西决定

用法：
  python a_q_shuffle.py --per-donor gate_per_donor_all.csv --outdir q_analysis_all \
         [--n-perm 1000]
"""

import argparse
import csv
import math
import os

import numpy as np
from scipy.stats import spearmanr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-perm", type=int, default=1000)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    def num(x):
        try:
            v = float(x)
            return v if math.isfinite(v) else None
        except (TypeError, ValueError):
            return None

    rows = [r for r in csv.DictReader(open(args.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    rng = np.random.default_rng(args.seed)
    TAGS = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]

    out_rows = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for t in TAGS:
            recs = []
            for r in sub:
                pp = num(r["sfrp4_frac1_author"])
                cc = num(r.get(f"{t}_called"))
                nn = num(r.get(f"n_fp_{t}"))
                qq = num(r.get(f"q_fp_{t}"))
                tt = num(r.get(f"p_tp_{t}"))
                if None in (pp, cc, nn, qq, tt) or nn <= 0 or cc <= 0:
                    continue
                recs.append((pp, cc - nn, nn, qq, tt))
            if len(recs) < 8:
                continue
            p = np.array([x[0] for x in recs])
            tp_n = np.array([x[1] for x in recs], float)
            fp_n = np.array([x[2] for x in recs], float)
            q = np.array([x[3] for x in recs])
            ptp = np.array([x[4] for x in recs])
            called = tp_n + fp_n

            ptil = (tp_n * ptp + fp_n * q) / called
            rho_obs = spearmanr(p, ptil).statistic

            sims = np.empty(args.n_perm)
            for i in range(args.n_perm):
                qp = rng.permutation(q)
                sim = (tp_n * ptp + fp_n * qp) / called
                sims[i] = spearmanr(p, sim).statistic
            sims = sims[np.isfinite(sims)]
            lo, med, hi = (np.percentile(sims, 2.5), np.median(sims),
                           np.percentile(sims, 97.5))
            verdict = ("alignment_protects" if rho_obs > hi else
                       "alignment_hurts" if rho_obs < lo else "no_effect")
            out_rows.append({
                "dataset": ds, "rule": t, "n_donors": len(p),
                "n_perm": len(sims), "rho_obs": round(float(rho_obs), 4),
                "perm_med": round(float(med), 4),
                "perm_p025": round(float(lo), 4), "perm_p975": round(float(hi), 4),
                "obs_minus_perm_med": round(float(rho_obs - med), 4),
                "verdict": verdict,
            })

    out = os.path.join(args.outdir, "q_shuffle.csv")
    cols = ["dataset", "rule", "n_donors", "n_perm", "rho_obs", "perm_med",
            "perm_p025", "perm_p975", "obs_minus_perm_med", "verdict"]
    with open(out, "w", encoding="utf-8-sig", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(out_rows)
    print(f"写出 {out}（{len(out_rows)} 行）\n")
    print(f"{'队列':<9}{'规则':<15}{'n':>4}{'rho实测':>9}{'置换中位':>9}"
          f"{'2.5%':>8}{'97.5%':>8}{'差':>8}  判读")
    for r in out_rows:
        print(f"{r['dataset']:<9}{r['rule']:<15}{r['n_donors']:>4}{r['rho_obs']:>9.4f}"
              f"{r['perm_med']:>9.4f}{r['perm_p025']:>8.4f}{r['perm_p975']:>8.4f}"
              f"{r['obs_minus_perm_med']:>8.4f}  {r['verdict']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
