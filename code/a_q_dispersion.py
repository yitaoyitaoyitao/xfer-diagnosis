#!/usr/bin/env python
"""
q 的跨供者离散：真离散还是估计噪声？

背景：`a5_q.py` 的反事实 CF1（令 q 恒定）会把 q_i 换成合并值 q̄。
若 rho 因此从 0.88 跳到 0.998，看起来就是「q 的离散"解释了"低 rho」。
但 q_i 是 nfp_i 个错判细胞上的二项比例，**即使真实 q 完全恒定**，
抽样也会产生方差 ≈ q̄(1-q̄)/nfp_i。CF1 同时抹掉了这个抽样噪声，
所以它无法区分「机制」与「去噪」。

本脚本把两者分开：
  Var_obs  = Σ w_i (q_i - q̄)² / Σ w_i                 （w_i = nfp_i）
  Var_exp  = Σ w_i q̄(1-q̄)/nfp_i / Σ w_i               （真实 q 恒定时应有的抽样方差）
  phi      = Var_obs / Var_exp                          （φ≈1：全是噪声；φ≫1：确有真离散）
零模型：q_i ~ Binom(nfp_i, q̄)/nfp_i，2000 次，给 Var_obs 的零分布与单侧 p。

用法：
  python a_q_dispersion.py --per-donor gate_per_donor_all.csv \
         --rules-dir q_analysis_all --outdir q_analysis_all [--n-rep 2000]
"""

import argparse
import csv
import math
import os

import numpy as np

TAGS = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
SEED = 0


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def load_summary(path):
    out = {}
    if not os.path.exists(path):
        return out
    for r in csv.DictReader(open(path, encoding="utf-8-sig")):
        out[(r["dataset"], r["rule"])] = r
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", required=True)
    ap.add_argument("--rules-dir", required=True,
                    help="含 q_rule_summary.csv 的目录（用于取 rho 与 CF1）")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-rep", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=SEED)
    args = ap.parse_args()

    rows = [r for r in csv.DictReader(open(args.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    summ = load_summary(os.path.join(args.rules_dir, "q_rule_summary.csv"))
    rng = np.random.default_rng(args.seed)

    out_rows = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for t in TAGS:
            q, nfp = [], []
            for r in sub:
                qq, nn = num(r.get(f"q_fp_{t}")), num(r.get(f"n_fp_{t}"))
                if qq is None or nn is None or nn <= 0:
                    continue
                q.append(qq)
                nfp.append(nn)
            if len(q) < 4:
                continue
            q = np.array(q, float)
            nfp = np.array(nfp, float)
            w = nfp / nfp.sum()
            qbar = float(np.sum(w * q))
            var_obs = float(np.sum(w * (q - qbar) ** 2))
            var_exp = float(np.sum(w * qbar * (1 - qbar) / nfp)) if 0 < qbar < 1 else float("nan")
            phi = var_obs / var_exp if var_exp and math.isfinite(var_exp) and var_exp > 0 else float("nan")

            # 零模型：真实 q 恒定 = qbar，只在 nfp 个细胞上抽样
            sims = np.empty(args.n_rep)
            for i in range(args.n_rep):
                qs = rng.binomial(nfp.astype(int), np.clip(qbar, 0, 1)) / nfp
                qb = float(np.sum(w * qs))
                sims[i] = float(np.sum(w * (qs - qb) ** 2))
            p_exc = float(np.mean(sims >= var_obs)) if math.isfinite(var_obs) else float("nan")

            s = summ.get((ds, t), {})
            rho_obs = num(s.get("rho_obs"))
            rho_qc = num(s.get("rho_if_q_const"))
            out_rows.append({
                "dataset": ds, "rule": t, "n_donors": len(q),
                "nfp_median": round(float(np.median(nfp)), 1),
                "nfp_total": int(nfp.sum()),
                "qbar": round(qbar, 5),
                "sd_q_obs": round(float(np.sqrt(var_obs)), 4),
                "sd_q_exp": round(float(np.sqrt(var_exp)), 4) if math.isfinite(var_exp) else "",
                "phi": round(phi, 2) if math.isfinite(phi) else "",
                "null_var_p975": round(float(np.percentile(sims, 97.5)), 6),
                "p_excess": f"{p_exc:.3g}" if math.isfinite(p_exc) else "",
                "rho_obs": "" if rho_obs is None else round(rho_obs, 4),
                "rho_if_q_const": "" if rho_qc is None else round(rho_qc, 4),
                "delta_from_denoise": ("" if (rho_obs is None or rho_qc is None)
                                       else round(rho_qc - rho_obs, 4)),
            })

    p = os.path.join(args.outdir, "q_dispersion.csv")
    cols = ["dataset", "rule", "n_donors", "nfp_median", "nfp_total", "qbar",
            "sd_q_obs", "sd_q_exp", "phi", "null_var_p975", "p_excess",
            "rho_obs", "rho_if_q_const", "delta_from_denoise"]
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(out_rows)
    print(f"写出 {p}（{len(out_rows)} 行）\n")
    print(f"{'队列':<9}{'规则':<15}{'n':>4}{'nfp中位':>8}{'q̄':>8}"
          f"{'sd实测':>8}{'sd期望':>8}{'phi':>6}{'p超散':>9}{'rho':>7}{'CF1':>7}{'Δ':>7}")
    for r in out_rows:
        print(f"{r['dataset']:<9}{r['rule']:<15}{r['n_donors']:>4}{r['nfp_median']:>8}"
              f"{r['qbar']:>8}{r['sd_q_obs']:>8}{str(r['sd_q_exp']):>8}{str(r['phi']):>6}"
              f"{str(r['p_excess']):>9}{str(r['rho_obs']):>7}{str(r['rho_if_q_const']):>7}"
              f"{str(r['delta_from_denoise']):>7}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
