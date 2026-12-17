#!/usr/bin/env python
"""
A-5 跑批 · 第 4 步：跨供者 rho（终点排序一致性）。

口径与 week3/22_compare_normal.py:188、13_robust.py:197 一致：
  每供者取「域内 SFRP4⁺ 比例」（log1p(CP10K)>=1.0 判阳），
  在「作者注释域」与「门控域」之间算 Spearman —— 这是 P1 说的那个 rho。

注意区分两种 rho，不可混写：
  - 本脚本的 rho = 跨供者终点排序一致性（正文用的那个）
  - 单供者内的 P/R = 细胞级一致性（不是 rho）

用法：python a5_rho.py --per-donor gate_per_donor.csv --outdir .
"""

import argparse
import csv
import math
from pathlib import Path

from scipy.stats import spearmanr

TAGS = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
NAMES = {"ruleA": "双轨·细胞级", "ruleB": "双轨·簇级", "ruleC": "聚类后 bulk 相关",
         "markerCOL1A1": "单标记 COL1A1", "markerPDGFRA": "单标记 PDGFRA"}


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    rows = [r for r in csv.DictReader(open(args.per_donor, encoding="utf-8-sig"))
            if r.get("status") == "ok"]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    res = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for tag in TAGS:
            pairs = []
            for r in sub:
                a = num(r.get("sfrp4_frac1_author"))
                g = num(r.get(f"sfrp4_frac1_{tag}"))
                if a is not None and g is not None:
                    pairs.append((a, g))
            if len(pairs) < 4:
                res.append({"dataset": ds, "rule": tag, "rule_name": NAMES[tag],
                            "n_donors": len(pairs), "rho": "", "p_value": "",
                            "note": "样本不足(<4 供者)"})
                continue
            a, g = zip(*pairs)
            rho, p = spearmanr(a, g)
            res.append({
                "dataset": ds, "rule": tag, "rule_name": NAMES[tag],
                "n_donors": len(pairs),
                "rho": round(float(rho), 4), "p_value": float(f"{p:.3g}"),
                "author_frac1_min": round(min(a), 4), "author_frac1_max": round(max(a), 4),
                "gate_frac1_min": round(min(g), 4), "gate_frac1_max": round(max(g), 4),
                "note": "",
            })

    p = out / "rho_endpoint.csv"
    cols = ["dataset", "rule", "rule_name", "n_donors", "rho", "p_value",
            "author_frac1_min", "author_frac1_max", "gate_frac1_min", "gate_frac1_max", "note"]
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(res)

    print(f"{'队列':<10}{'规则':<22}{'n':>3}{'rho':>8}{'p':>9}  {'作者域[min,max]':>18}  {'门控域[min,max]':>18}")
    for r in res:
        if r["rho"] == "":
            print(f"{r['dataset']:<10}{r['rule_name']:<22}{r['n_donors']:>3}   —")
            continue
        print(f"{r['dataset']:<10}{r['rule_name']:<22}{r['n_donors']:>3}{r['rho']:>8.3f}"
              f"{r['p_value']:>9.2g}  {r['author_frac1_min']:.3f}-{r['author_frac1_max']:<11.3f}"
              f"  {r['gate_frac1_min']:.3f}-{r['gate_frac1_max']:.3f}")
    print(f"\n写出 {p}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
