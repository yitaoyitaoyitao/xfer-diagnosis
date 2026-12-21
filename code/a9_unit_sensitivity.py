#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""30 单元 rho–precision 相关的单元依赖敏感性（P1-2，2026-12-17）。

外部评审 1.E：30 个「数据集×规则」单元不是相互独立的观测（同一队列 5 条规则共享
供者与标签），逐队列相关甚至换号；把 30 个单元当独立样本的相关与区间会高估证据。
本脚本只做**描述性敏感性**，不把 6 个队列当成足够的分层模型：

  1. `cohort_level.csv`     —— 逐队列 Pearson r / Spearman rho + 全 30 单元总体值；
  2. `leave_one_out.csv`    —— 留一队列（6 种）与留一规则（5 种）后的 Pearson r 扫描；
  3. `bootstrap.csv`        —— 朴素单元 bootstrap 与按队列整块重抽（cluster bootstrap，
                               6 个 cluster 全部入样、可重复）的 95% 区间（各 20,000 次）；
  4. `donor_weight.csv`     —— 逐队列供者数、占比与按供者数加权的 Pearson r
                               （结肠 285/390 供者，占 73.1%：不平衡的权重检查）。

输入（均为冻结产物）：`results/a6/rho_endpoint_plus.csv`（列 `rho`）、
`results/a6/summary_pooled_plus.csv`（`precision_pooled`、`n_donors`）。
脚本内含全部自检（与主表 30 单元一致、四类扫描的端点值），输出表由 `freeze.py`
登记断言。用法：python code/a9_unit_sensitivity.py
"""

import collections
import csv
from pathlib import Path

import numpy as np

RES = Path(__file__).resolve().parent.parent / "results"
OUT = RES / "a9"
SEED = 0
NBOOT = 20000


def read(rel):
    with open(rel if isinstance(rel, Path) else RES / rel, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write(path, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)


def pearson(x, y):
    return float(np.corrcoef(x, y)[0, 1])


def rankdata(a):
    """平均秩（含并列），与 scipy.stats.spearmanr 的并列处理一致。"""
    a = np.asarray(a, dtype=float)
    order = np.argsort(a, kind="mergesort")
    s = a[order]
    ranks = np.empty(len(a))
    i = 0
    while i < len(a):
        j = i
        while j + 1 < len(a) and s[j + 1] == s[i]:
            j += 1
        ranks[order[i:j + 1]] = (i + j) / 2.0 + 1
        i = j + 1
    return ranks


def spearman(x, y):
    return pearson(rankdata(x), rankdata(y))


def build():
    rho = {(r["dataset"], r["rule"]): float(r["rho"]) for r in read("a6/rho_endpoint_plus.csv")}
    pooled = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    assert len(rho) == 30 and set(rho) == set(pooled), (len(rho), len(pooled))
    keys = sorted(rho)
    x = np.array([rho[k] for k in keys])
    y = np.array([float(pooled[k]["precision_pooled"]) for k in keys])
    donors = {k[0]: int(pooled[k]["n_donors"]) for k in keys}
    ds = sorted(donors)

    # 自检 A：总体相关与已冻结的 rho_precision_pearson.csv / 正文 0.237 一致
    r_all = pearson(x, y)
    s_all = spearman(x, y)
    assert abs(r_all - 0.2372) < 5e-4, r_all
    assert abs(s_all - 0.200) < 2e-3, s_all

    # 1) 逐队列
    cohort_rows = []
    for d in ds:
        idx = [i for i, k in enumerate(keys) if k[0] == d]
        xx, yy = x[idx], y[idx]
        assert len(idx) == 5, (d, len(idx))
        cohort_rows.append({
            "dataset": d, "n_units": len(idx), "n_donors": donors[d],
            "pearson_r": "%.4f" % pearson(xx, yy),
            "spearman_rho": "%.4f" % spearman(xx, yy),
        })
    cohort_rows.append({
        "dataset": "ALL", "n_units": 30,
        "n_donors": sum(donors.values()),
        "pearson_r": "%.4f" % r_all,
        "spearman_rho": "%.4f" % s_all,
    })

    # 2) 留一队列 / 留一规则
    loo_rows = []
    for d in ds:
        idx = [i for i, k in enumerate(keys) if k[0] != d]
        loo_rows.append({
            "kind": "drop_cohort", "dropped": d, "n_units": len(idx),
            "pearson_r": "%.4f" % pearson(x[idx], y[idx]),
            "spearman_rho": "%.4f" % spearman(x[idx], y[idx]),
        })
    rules = sorted({k[1] for k in keys})
    for ru in rules:
        idx = [i for i, k in enumerate(keys) if k[1] != ru]
        loo_rows.append({
            "kind": "drop_rule", "dropped": ru, "n_units": len(idx),
            "pearson_r": "%.4f" % pearson(x[idx], y[idx]),
            "spearman_rho": "%.4f" % spearman(x[idx], y[idx]),
        })

    # 3) bootstrap：朴素单元 vs 按队列整块重抽（二者共用同一 rng 顺序：先朴素后聚类）
    rng = np.random.default_rng(SEED)

    def ci(make_idx):
        out = []
        for _ in range(NBOOT):
            idx = make_idx()
            xx, yy = x[idx], y[idx]
            if xx.std() == 0 or yy.std() == 0:
                continue
            out.append(pearson(xx, yy))
        lo, hi = np.percentile(out, [2.5, 97.5])
        return float(lo), float(hi), float(np.median(out)), len(out)

    n_lo, n_hi, n_med, n_ok = ci(lambda: rng.integers(0, 30, 30))
    gid = {d: i for i, d in enumerate(ds)}
    by = collections.defaultdict(list)
    for i, k in enumerate(keys):
        by[gid[k[0]]].append(i)

    def cluster_idx():
        pick = rng.integers(0, len(ds), len(ds))
        idx = []
        for p in pick:
            idx += by[p]
        return np.array(idx)

    c_lo, c_hi, c_med, c_ok = ci(cluster_idx)
    boot_rows = [
        {"scheme": "naive_unit", "n_boot": n_ok, "seed": SEED,
         "ci_lo": "%.4f" % n_lo, "median": "%.4f" % n_med, "ci_hi": "%.4f" % n_hi},
        {"scheme": "cluster_cohort", "n_boot": c_ok, "seed": SEED,
         "ci_lo": "%.4f" % c_lo, "median": "%.4f" % c_med, "ci_hi": "%.4f" % c_hi},
    ]

    # 4) 供者权重
    total = sum(donors.values())
    w = np.array([donors[k[0]] for k in keys], dtype=float)
    wm_x = np.average(x, weights=w)
    wm_y = np.average(y, weights=w)
    wr = float(np.sum(w * (x - wm_x) * (y - wm_y)) /
               np.sqrt(np.sum(w * (x - wm_x) ** 2) * np.sum(w * (y - wm_y) ** 2)))
    wrows = []
    for d in ds:
        wrows.append({
            "dataset": d, "n_donors": donors[d], "total_donors": total,
            "share": "%.4f" % (donors[d] / total),
            "weighted_pearson_r": "%.4f" % wr,
        })

    # 自检 B：留一队列/留一规则的端点值与 2026-12-17 复算一致
    lo = [float(r["pearson_r"]) for r in loo_rows if r["kind"] == "drop_cohort"]
    lr = [float(r["pearson_r"]) for r in loo_rows if r["kind"] == "drop_rule"]
    assert abs(min(lo) - 0.021) < 1e-3 and abs(max(lo) - 0.546) < 1e-3, (min(lo), max(lo))
    assert abs(min(lr) - 0.024) < 1e-3 and abs(max(lr) - 0.368) < 1e-3, (min(lr), max(lr))
    # 自检 C：聚类 bootstrap 区间宽于（不窄于）朴素区间
    assert (c_hi - c_lo) >= (n_hi - n_lo) - 1e-9, (c_lo, c_hi, n_lo, n_hi)
    # 自检 D：结肠占供者权重 > 0.7（285/390）
    col = [r for r in wrows if r["dataset"] == "05a8c945"][0]
    assert col["n_donors"] == 285 and total == 390 and float(col["share"]) > 0.73, (col, total)

    return cohort_rows, loo_rows, boot_rows, wrows


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cohort_rows, loo_rows, boot_rows, wrows = build()
    write(OUT / "cohort_level.csv", cohort_rows)
    write(OUT / "leave_one_out.csv", loo_rows)
    write(OUT / "bootstrap.csv", boot_rows)
    write(OUT / "donor_weight.csv", wrows)
    print("[a9] cohort_level.csv   %d 行（6 队列 + ALL）" % len(cohort_rows))
    for r in cohort_rows:
        print("      %-10s n=%s donors=%s r=%s rho=%s" % (r["dataset"], r["n_units"],
                                                           r["n_donors"], r["pearson_r"], r["spearman_rho"]))
    print("[a9] leave_one_out.csv  %d 行（留一队列 6 + 留一规则 5）" % len(loo_rows))
    for r in boot_rows:
        print("      %-15s 95%%CI [%s, %s]" % (r["scheme"], r["ci_lo"], r["ci_hi"]))
    print("[a9] donor_weight.csv   %d 行；加权 r=%s" % (len(wrows), wrows[0]["weighted_pearson_r"]))
    print("[a9] 4 项自检通过")


if __name__ == "__main__":
    main()
