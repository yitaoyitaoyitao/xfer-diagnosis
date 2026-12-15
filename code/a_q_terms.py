#!/usr/bin/env python
"""
rho 的单项复现：残余损伤来自「选择项」还是「混入项」？

分解（每个组分都是实测，不是反解）：
    p̃ = p + w(p_tp - p) + (1-w)(q_fp - p)
        └── 选择项 ──┘   └── 混入项 ──┘
两个单侧反事实（a5_q.py 的 CF3 / CF4）：
    p̃_sel = p + w(p_tp - p)          只留选择项
    p̃_mix = p + (1-w)(q_fp - p)      只留混入项
本脚本对每个 (队列×规则) 算 |rho_obs - rho_sel| 与 |rho_obs - rho_mix|，
判定哪一项复现了实测 rho，并与合并比 ratio 对照（ratio>1 过判 / <1 漏检）。

用法：
  python a_q_terms.py --rules-dir q_analysis_all --summary summary_pooled.csv \
         --outdir q_analysis_all
"""

import argparse
import csv
import math
import os

TOL = 0.005


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rules-dir", required=True)
    ap.add_argument("--summary", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    q = list(csv.DictReader(open(os.path.join(args.rules_dir, "q_rule_summary.csv"),
                                 encoding="utf-8-sig")))
    pool = {(r["dataset"], r["rule"]): r
            for r in csv.DictReader(open(args.summary, encoding="utf-8-sig"))}

    rows = []
    for r in q:
        k = (r["dataset"], r["rule"])
        o, s, m = num(r["rho_obs"]), num(r["rho_sel_only"]), num(r["rho_mix_only"])
        if None in (o, s, m):
            continue
        d_sel, d_mix = abs(o - s), abs(o - m)
        if d_sel < d_mix - TOL:
            who = "selection"
        elif d_mix < d_sel - TOL:
            who = "mixing"
        else:
            who = "tie"
        p = pool.get(k, {})
        rows.append({
            "dataset": r["dataset"], "rule": r["rule"],
            "n_donors": r["n_donors"], "rho_obs": o,
            "rho_sel_only": s, "rho_mix_only": m,
            "dist_sel": round(d_sel, 4), "dist_mix": round(d_mix, 4),
            "reconstructed_by": who,
            "ratio_pooled": p.get("ratio_pooled", ""),
            "precision_pooled": p.get("precision_pooled", ""),
            "recall_pooled": p.get("recall_pooled", ""),
            "error_type": ("over_call" if num(p.get("ratio_pooled")) and
                           num(p.get("ratio_pooled")) > 1.0 else "under_call"),
        })

    out = os.path.join(args.outdir, "q_term_dominance.csv")
    cols = ["dataset", "rule", "n_donors", "rho_obs", "rho_sel_only", "rho_mix_only",
            "dist_sel", "dist_mix", "reconstructed_by", "ratio_pooled",
            "precision_pooled", "recall_pooled", "error_type"]
    with open(out, "w", encoding="utf-8-sig", newline="") as fh:
        wr = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        wr.writeheader()
        wr.writerows(rows)

    print(f"写出 {out}（{len(rows)} 行）\n")
    print(f"{'队列':<9}{'规则':<15}{'rho':>7}{'sel':>7}{'mix':>7}"
          f"{'d_sel':>7}{'d_mix':>7}{'ratio':>7}  复现项 / 误差型")
    for r in rows:
        print(f"{r['dataset']:<9}{r['rule']:<15}{r['rho_obs']:>7.4f}"
              f"{r['rho_sel_only']:>7.4f}{r['rho_mix_only']:>7.4f}"
              f"{r['dist_sel']:>7.4f}{r['dist_mix']:>7.4f}{r['ratio_pooled']:>7}"
              f"  {r['reconstructed_by']:<10} {r['error_type']}")
    print()
    for et in ("over_call", "under_call"):
        sub = [r for r in rows if r["error_type"] == et]
        mix = sum(1 for r in sub if r["reconstructed_by"] == "mixing")
        sel = sum(1 for r in sub if r["reconstructed_by"] == "selection")
        print(f"  {et:<11} n={len(sub):>2}  混入复现 {mix:>2}  选择复现 {sel:>2}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
