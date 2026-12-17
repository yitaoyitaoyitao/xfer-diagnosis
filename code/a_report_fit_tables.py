#!/usr/bin/env python
"""
补登记的两张拟合表（原先在对话里现算落盘，code/ 内无生成脚本）：

1. results/coupling/reporting_standard/rho_sd_fit.csv
   rho ~ sd(d)/sd(p) 的 OLS：全 15 单元（3 器官 × 5 规则）+ 三个器官各自 5 单元。
   输入：results/coupling/reporting_standard/rho_floor_observed_p.csv
   （含 rho_obs 与 sd_d_over_sd_p 两列）。
2. results/a6/rho_precision_pearson.csv
   30 单元（6 数据集 × 5 规则）的 Pearson(rho, precision_pooled)。
   输入：results/a6/rho_endpoint_plus.csv 与 results/a6/summary_pooled_plus.csv。

只读上游结果表，不改任何数；输出与冻结版逐字节一致（utf-8-sig、LF、固定小数位）。
用法：python code/a_report_fit_tables.py
"""

import csv
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
RS = RES / "coupling" / "reporting_standard"
A6 = RES / "a6"


def read(path):
    with open(path, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write(path, rows, fields):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r)


def ols(x, y):
    n = len(x)
    mx = math.fsum(x) / n
    my = math.fsum(y) / n
    sxx = math.fsum((a - mx) ** 2 for a in x)
    sxy = math.fsum((a - mx) * (b - my) for a, b in zip(x, y))
    syy = math.fsum((c - my) ** 2 for c in y)
    slope = sxy / sxx
    inter = my - slope * mx
    r2 = slope * sxy / syy
    return inter, slope, r2, n


def pearson(x, y):
    n = len(x)
    mx = math.fsum(x) / n
    my = math.fsum(y) / n
    sxx = math.fsum((a - mx) ** 2 for a in x)
    syy = math.fsum((b - my) ** 2 for b in y)
    sxy = math.fsum((a - mx) * (b - my) for a, b in zip(x, y))
    return sxy / math.sqrt(sxx * syy), n


def fit_sd():
    three = {"01ff5cf0", "05a8c945", "31f657dc"}
    d = [r for r in read(RS / "rho_floor_observed_p.csv") if r["dataset"] in three]
    assert len(d) == 15, "期望 15 单元（3 器官 × 5 规则），实得 %d" % len(d)
    NOTE_ALL = "rho ≈ a + b·sd(d)/sd(p)；仅 3 器官的经验关系，不得外推为机制"
    NOTE_ORGAN = "分器官斜率差异达 10 倍，说明同一轴线在不同器官上形式不同"
    scopes = [
        ("全 15 单元（3 器官 × 5 规则）", None, NOTE_ALL),
        ("仅 肺（5 规则）", "01ff5cf0", NOTE_ORGAN),
        ("仅 结肠（5 规则）", "05a8c945", NOTE_ORGAN),
        ("仅 胰腺（5 规则）", "31f657dc", NOTE_ORGAN),
    ]
    rows = []
    for name, ds, note in scopes:
        sub = d if ds is None else [r for r in d if r["dataset"] == ds]
        x = [float(r["sd_d_over_sd_p"]) for r in sub]
        y = [float(r["rho_obs"]) for r in sub]
        inter, slope, r2, n = ols(x, y)
        rows.append({
            "scope": name,
            "n_units": n,
            "intercept": "%.4f" % inter,
            "slope": "%.4f" % slope,
            "r2": "%.4f" % r2,
            "note": note,
        })
    write(RS / "rho_sd_fit.csv", rows, ["scope", "n_units", "intercept", "slope", "r2", "note"])
    # 自检 A：单元数
    assert [r["n_units"] for r in rows] == [15, 5, 5, 5], "单元数不符"
    # 自检 B：全 15 单元的 R² 必须与 a_report_corrections.py 自检 E 同量级 (>0.5)
    assert float(rows[0]["r2"]) > 0.5, "全 15 单元 R² 过低：%s" % rows[0]["r2"]
    return rows


def fit_pearson():
    rho = {}
    for r in read(A6 / "rho_endpoint_plus.csv"):
        try:
            rho[(r["dataset"], r["rule"])] = float(r["rho"])
        except (TypeError, ValueError):
            pass
    pool = {}
    for r in read(A6 / "summary_pooled_plus.csv"):
        try:
            pool[(r["dataset"], r["rule"])] = float(r["precision_pooled"])
        except (TypeError, ValueError):
            pass
    keys = sorted(set(rho) & set(pool))
    assert len(keys) == 30, "期望 30 单元（6 数据集 × 5 规则），实得 %d" % len(keys)
    pr, n = pearson([rho[k] for k in keys], [pool[k] for k in keys])
    rows = [{
        "scope": "30 单元（6 数据集 × 5 规则）",
        "n_units": n,
        "metric": "rho vs precision_pooled",
        "pearson": "%.6f" % pr,
        "note": "摘要「weakly related」的量化依据；pooled 口径，未做 n 归一化",
    }]
    write(A6 / "rho_precision_pearson.csv", rows, ["scope", "n_units", "metric", "pearson", "note"])
    # 自检 C：弱相关（|r| < 0.5），与摘要「weakly related」一致
    assert abs(pr) < 0.5, "Pearson=%.4f 不弱，摘要表述需复核" % pr
    return rows


if __name__ == "__main__":
    a = fit_sd()
    print("[1] rho_sd_fit.csv  4 行（15/5/5/5 单元）")
    for r in a:
        print("    %-28s n=%-3s a=%s b=%s r2=%s" % (r["scope"], r["n_units"], r["intercept"], r["slope"], r["r2"]))
    b = fit_pearson()
    print("[2] rho_precision_pearson.csv  n=%s r=%s" % (b[0]["n_units"], b[0]["pearson"]))
    print("DONE ->", RS, "与", A6)
