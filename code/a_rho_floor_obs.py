# -*- coding: utf-8 -*-
"""按「实测端点分布」重算 rho 的端点抽样参考分布，并按单元给出位置。

为什么不用 a_std_sim 的 `cohort_floor`（p ~ U(0.05,0.35)）：
  - 那个地板是为了画「地板 vs n」的通用曲线，p 的区间是拍的；
  - 结肠的作者域横跨 0.000–0.705 且大量取 0（并列），肺只有 0.206–0.469。
    p 的铺开程度直接决定 rho 能达到多高：p 越宽、并列越少，rho 越容易高。
    用拍出来的区间去判结肠「超出地板」是不成立的比较。

本脚本的口径（k=0：均值上无位移，仅重抽有限细胞的端点估计）：
  注意：这不是「零分类错误门控的结局」。真正零错判、called=author 时 p̂_i=p_i，rho=1。
  这里表示的是：每个供者的作者域比例 p_i 已知，但端点被 n_i 个目标细胞估计一次时的抽样波动。
  p_i        = 该样本实测的作者域 SFRP4⁺ 比例（固定，不重抽）
  n_i        = 该样本作者标注的目标细胞数 n_fib_author
  p̂_i        = Binom(n_i, p_i)/n_i          —— 只有「用有限细胞估计端点」这一件事
  rho_sim    = Spearman(p, p̂)                —— 2000 次
参考分布 = rho_sim 的 2.5/50/97.5 分位。
观测 rho 与参考区间的位置关系：
  rho_obs > floor_hi → 高于抽样参考上界
  rho_obs < floor_lo → 低于抽样参考下界（位移或额外噪声已把 ordering 改坏）
  其余            → 落在区间内

输出：results/coupling/reporting_standard/rho_floor_observed_p.csv
  （列名 floor_* 为历史遗留；同一参考分位在 floor_gate_correct.csv / Table S6 中叫 ceil_*）
"""
import argparse
import csv
import json
import os

import numpy as np
from scipy.stats import spearmanr

SEED = 0
NREP = 2000
RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]


def num(x):
    try:
        v = float(x)
        return v if np.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def floor_from_obs(p, n, nrep=NREP, seed=SEED):
    """固定实测 p、按各样本目标细胞数重抽端点，返回 rho 分布的分位。"""
    rng = np.random.default_rng(seed)
    p = np.asarray(p, dtype=float)
    n = np.asarray(n, dtype=float)
    ok = np.isfinite(p) & np.isfinite(n) & (n >= 1)
    p, n = p[ok], n[ok]
    if len(p) < 4:
        return None
    ni = np.rint(n).astype(int)
    out = np.empty(nrep)
    for k in range(nrep):
        ph = rng.binomial(ni, p) / ni
        if np.all(ph == ph[0]):
            out[k] = np.nan
            continue
        out[k] = spearmanr(p, ph).statistic
    out = out[np.isfinite(out)]
    lo, med, hi = np.percentile(out, [2.5, 50, 97.5])
    return {"floor_med": float(med), "floor_lo": float(lo), "floor_hi": float(hi),
            "halfwidth": float((hi - lo) / 2), "n_rep_ok": int(len(out))}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor",
                    default="results/a6/gate_per_donor_all_plus.csv")
    ap.add_argument("--pooled",
                    default="results/a6/summary_pooled_plus.csv")
    ap.add_argument("--outdir", default="results/coupling/reporting_standard")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rows = [r for r in csv.DictReader(open(a.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    pooled = {(r["dataset"], r["rule"]): r
              for r in csv.DictReader(open(a.pooled, encoding="utf-8-sig"))}

    out = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        p = [num(r.get("sfrp4_frac1_author")) for r in sub]
        nt = [num(r.get("n_fib_author")) for r in sub]
        fl = floor_from_obs(p, nt)
        if fl is None:
            continue
        # 该队列在 k=0 下的 rho 中位（同一 p、同一 n，与规则无关）
        pool = pooled.get((ds, "ruleA"), {})
        for rule in RULES:
            pairs = [(num(r.get("sfrp4_frac1_author")), num(r.get(f"sfrp4_frac1_{rule}")))
                     for r in sub]
            pairs = [(x, y) for x, y in pairs if x is not None and y is not None]
            if len(pairs) < 4:
                continue
            aa, gg = zip(*pairs)
            rho, pv = spearmanr(aa, gg)
            pos = ("above" if rho > fl["floor_hi"]
                   else "below" if rho < fl["floor_lo"] else "inside")
            # 机制量：rho 由位移的「离散」决定，精度由位移的「均值」决定（见 §4.5）
            d = np.array(gg) - np.array(aa)
            sd_d = float(np.std(d, ddof=1)) if len(d) > 1 else float("nan")
            sd_p = float(np.std(aa, ddof=1)) if len(aa) > 1 else float("nan")
            out.append({
                "dataset": ds, "rule": rule, "n_donors": len(pairs),
                "rho_obs": round(float(rho), 4), "p_value": float(f"{pv:.3g}"),
                "floor_med": round(fl["floor_med"], 4),
                "floor_lo": round(fl["floor_lo"], 4),
                "floor_hi": round(fl["floor_hi"], 4),
                "halfwidth": round(fl["halfwidth"], 4),
                "rho_minus_floor_med": round(float(rho) - fl["floor_med"], 4),
                "position": pos,
                "mean_d": round(float(np.mean(d)), 5),
                "sd_d": round(sd_d, 5),
                "sd_p": round(sd_p, 5),
                "sd_d_over_sd_p": round(sd_d / sd_p, 4) if sd_p and sd_p > 0 else "",
                "P_pooled": pooled.get((ds, rule), {}).get("precision_pooled", ""),
                "R_pooled": pooled.get((ds, rule), {}).get("recall_pooled", ""),
                "note": "" if pool else "无合并比",
            })

    p_out = os.path.join(a.outdir, "rho_floor_observed_p.csv")
    cols = ["dataset", "rule", "n_donors", "rho_obs", "p_value", "floor_med",
            "floor_lo", "floor_hi", "halfwidth", "rho_minus_floor_med",
            "position", "mean_d", "sd_d", "sd_p", "sd_d_over_sd_p",
            "P_pooled", "R_pooled", "note"]
    with open(p_out, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(out)

    json.dump({"seed": SEED, "n_rep": NREP,
               "null": "k=0（均值无位移）；p 固定为实测作者域比例，仅重抽有限细胞端点估计（非零错判门控的结局）",
               "p": "results/a6/gate_per_donor_all_plus.csv"},
              open(os.path.join(a.outdir, "rho_floor_observed_p_meta.json"), "w",
                   encoding="utf-8"), ensure_ascii=False, indent=2)

    print(f"{'队列':<10}{'规则':<14}{'n':>4}{'rho':>7}{'地板中位':>9}"
          f"{'[lo,hi]':>16}{'超出量':>8}{'位置':>7}{'P':>7}")
    for r in out:
        print(f"{r['dataset']:<10}{r['rule']:<14}{r['n_donors']:>4}{r['rho_obs']:>7.3f}"
              f"{r['floor_med']:>9.3f}"
              f"{'  [%.3f, %.3f]' % (r['floor_lo'], r['floor_hi']):>16}"
              f"{r['rho_minus_floor_med']:>8.3f}{r['position']:>7}{r['P_pooled']:>7}")
    print(f"\n写出 {p_out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
