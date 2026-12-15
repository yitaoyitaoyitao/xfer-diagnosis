#!/usr/bin/env python
"""
A-6 补：30 单元的跨单元秩相关（C2 的承重数字）

为什么单独写一个脚本
--------------------
`A6_BREAST_MERGE.md` §4.2 引用了三个跨单元 Spearman：

  - 30 单元 原始：Spearman(rho, P) = +0.200
  - 30 单元 归一化：+0.056
  - 15 单元（仅原 3 组织）归一化：−0.061
  - 分规则：−0.429（ruleB）～ +0.657（markerPDGFRA）

这些值此前是**在对话里现算的，没有落盘**，等于正文引用了一个无法复算的数。
本脚本把它们写成 `results/a6/cross_unit_spearman.csv`，供 `FREEZE.md` 断言。

归一化口径（与 A5_BATCH_REPORT §4.4 一致，勿改）
------------------------------------------------
同一数据集内，rho 已经贴着各自的抽样地板。为了跨数据集可比，把每个数据集内
rho 的最小值当作地板、极差当作量程：

    excess_i = (rho_i − min(rho | 同数据集)) / (max(rho | 同数据集) − min(rho | 同数据集))

`excess` 的含义是「该单元把 rho 推到其数据集量程的百分之多少」。
只用原始 rho 会被 n 混淆（结肠 n=285 地板高、肺 n=15 地板低），故正文用归一化值为主。

用法：python code/a6_cross_unit.py --dir results/a6
"""

import argparse
import csv
import math
from pathlib import Path

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
ORIG3 = {"01ff5cf0", "31f657dc", "05a8c945"}          # 原 15 单元的三个组织
BREAST = {"GSE176078", "GSE198732", "CZI_TNBC101"}


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def rank(xs):
    idx = sorted(range(len(xs)), key=lambda i: xs[i])
    r = [0.0] * len(xs)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and xs[idx[j + 1]] == xs[idx[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def spearman(a, b):
    if len(a) < 4:
        return float("nan")
    ra, rb = rank(a), rank(b)
    n = len(a)
    ma, mb = sum(ra) / n, sum(rb) / n
    nu = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
    da = math.sqrt(sum((x - ma) ** 2 for x in ra))
    db = math.sqrt(sum((y - mb) ** 2 for y in rb))
    return nu / (da * db) if da and db else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="results/a6")
    args = ap.parse_args()
    d = Path(args.dir)

    rho = {}
    for r in csv.DictReader(open(d / "rho_endpoint_plus.csv", encoding="utf-8-sig")):
        v = num(r.get("rho"))
        if v is not None:
            rho[(r["dataset"], r["rule"])] = v
    pool = {}
    for r in csv.DictReader(open(d / "summary_pooled_plus.csv", encoding="utf-8-sig")):
        v = num(r.get("precision_pooled"))
        if v is not None:
            pool[(r["dataset"], r["rule"])] = v

    keys = sorted(k for k in rho if k in pool)
    # 每数据集的地板与量程
    floor, span = {}, {}
    for ds in {k[0] for k in keys}:
        vs = [rho[k] for k in keys if k[0] == ds]
        floor[ds], span[ds] = min(vs), (max(vs) - min(vs))

    def excess(k):
        s = span[k[0]]
        return (rho[k] - floor[k[0]]) / s if s > 0 else 0.0

    rows = []

    def add(scope, subset, metric, a, b):
        rows.append({"scope": scope, "n_units": len(subset), "metric": metric,
                     "spearman": round(spearman(a, b), 4) if len(a) >= 4 else "",
                     "note": ""})

    allP = [pool[k] for k in keys]
    allR = [rho[k] for k in keys]
    allE = [excess(k) for k in keys]
    add("30 单元（6 数据集 × 5 规则）", keys, "rho 原值 vs P", allR, allP)
    add("30 单元（6 数据集 × 5 规则）", keys, "rho 归一化超出量 vs P", allE, allP)

    for name, sub in (("15 单元（原 3 组织）", [k for k in keys if k[0] in ORIG3]),
                      ("15 单元（乳腺 3 队列）", [k for k in keys if k[0] in BREAST])):
        add(name, sub, "rho 原值 vs P", [rho[k] for k in sub], [pool[k] for k in sub])
        add(name, sub, "rho 归一化超出量 vs P", [excess(k) for k in sub], [pool[k] for k in sub])

    for rule in RULES:
        sub = [k for k in keys if k[1] == rule]
        add(f"分规则：{rule}（6 数据集）", sub, "rho 原值 vs P",
            [rho[k] for k in sub], [pool[k] for k in sub])

    out = d / "cross_unit_spearman.csv"
    with open(out, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["scope", "n_units", "metric", "spearman", "note"])
        w.writeheader()
        w.writerows(rows)
        w.writerow({"scope": "分规则符号", "n_units": "",
                    "metric": "min / max（说明方向不稳）",
                    "spearman": "%.3f / %.3f" % (
                        min(float(r["spearman"]) for r in rows if r["scope"].startswith("分规则")),
                        max(float(r["spearman"]) for r in rows if r["scope"].startswith("分规则"))),
                    "note": "符号随规则翻转，正文禁写「rho 与 P 同向/反向」"})
    print(f"写出 {out}")
    for r in rows:
        print("  %-30s n=%-3s %-22s %s" % (r["scope"], r["n_units"], r["metric"],
                                           r["spearman"] if r["spearman"] != "" else "-"))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
