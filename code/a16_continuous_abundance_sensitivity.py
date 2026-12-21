#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · A-4 方向耦合：连续丰度敏感性（外部评审 v4 #7 的第二半）

背景
----
`beta_hat`（F20/F21）把参考定义丰度 `comp_true` 在中位数处二分为高/低两组，
`beta = 0.5*ln[(Σcalled/Σa)|高 ÷ (Σcalled/Σa)|低]`。外部评审 #7 在要求 bootstrap CI
之外，同时要求「连续丰度敏感性」：检查这一压缩结论是否依赖二分切点/中位切分本身。
本脚本只做敏感性描述，不改变 β̂ 的点估计、恒等式或任何既有产物。

三种连续/切点敏感性（均只用已冻结的逐供者输入表）
------------------------------------------------
1. **供者级 log–log OLS**：对每队列 n 个供者拟合
       ln(mu_i) = a + gamma * ln(comp_true_i),   mu_i = called_i / a_i
   gamma 是连续丰度弹性（d ln 产额因子 / d ln 区室丰度）。斜率由供者级
   nonparametric bootstrap（有放回、B=10,000、seed 0、percentile 95% 区间）给 CI。
2. **Theil–Sen 稳健斜率**：两两供者斜率 `(y_j-y_i)/(x_j-x_i)` 的中位数
   （x_i 相同者跳过），同样的供者级 bootstrap 给 95% CI。用于显示 OLS 斜率是否
   由少数供者/离群点驱动。
3. **切点敏感性**：把中位切分换成 q=0.35 / 0.50 / 0.65 分位（type-7）切分，按与
   β̂ 完全相同的合并产额比定义重算 beta_q；q=0.50 必须复现 F20/F21。

等效压缩换算（把连续斜率对回正文的 0.73 / 0.61）
------------------------------------------------
    implied_compression_ols = exp(gamma_OLS * (mean_x|g=1 - mean_x|g=0))
其中 g 为中位切分；与 `empirical_coupling.csv` 的 `comp_inflate`（=exp(2β̂)）对照。
它只是 log–log 线性假设下对实测高/低半区产额比的拟合值，是描述性对照，不是新估计量。

输入
----
`results/coupling/coupling_input_per_sample.csv`（已冻结；GSE176078 23 供者、GSE198732 26 供者；
字段含 cohort / sample / a / called / comp_true / mu / g）。
`results/coupling/empirical_coupling.csv`（仅用于自检对照 beta_hat 与 comp_inflate）。

自检（不过即非零退出）
----------------------
  a. 每行 mu 与 called/a 一致（|差| ≤ 1e-12）；
  b. q=0.50 的切分阈值 = statistics.median(comp_true)，beta_q50 = 冻结 beta_hat（|差| ≤ 1e-9）；
  c. OLS 与 Theil–Sen 的 bootstrap 95% CI 都包含各自点估计；
  d. x_gap_high_minus_low > 0；
  e. 切点 q=0.35/0.50/0.65 的两组均非空。

输出
----
`results/coupling/continuous_abundance_sensitivity.csv`（2 行 + 表头）。

用法：
    python code/a16_continuous_abundance_sensitivity.py
"""

import csv
import math
import random
import statistics
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SRC = ROOT / "results" / "coupling" / "coupling_input_per_sample.csv"
EMP = ROOT / "results" / "coupling" / "empirical_coupling.csv"
OUT = ROOT / "results" / "coupling" / "continuous_abundance_sensitivity.csv"

COHORTS = ["GSE176078", "GSE198732"]
B = 10000
SEED = 0
CI_LEVEL = 0.95
CUTS = [("q35", 0.35), ("q50", 0.50), ("q65", 0.65)]
TOL_MU = 1e-12
TOL_BETA = 1e-9


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def percentile(sorted_vals, p):
    """Type-7 线性插值分位数（等价 numpy.percentile 默认）。p 取 0–1。"""
    n = len(sorted_vals)
    h = (n - 1) * p
    lo = int(math.floor(h))
    hi = min(lo + 1, n - 1)
    return sorted_vals[lo] + (h - lo) * (sorted_vals[hi] - sorted_vals[lo])


def summarize(vals):
    n = len(vals)
    mean = sum(vals) / n
    sd = math.sqrt(sum((x - mean) ** 2 for x in vals) / (n - 1)) if n > 1 else float("nan")
    s = sorted(vals)
    return {
        "n": n,
        "mean": mean,
        "sd": sd,
        "lo": percentile(s, (1.0 - CI_LEVEL) / 2.0),
        "hi": percentile(s, 1.0 - (1.0 - CI_LEVEL) / 2.0),
    }


def ols_slope(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sxx = sum((a - mx) ** 2 for a in x)
    if sxx <= 0:
        return None
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / sxx


def theil_sen(x, y):
    pairs = sorted((y[j] - y[i]) / (x[j] - x[i])
                   for i in range(len(x)) for j in range(i + 1, len(x))
                   if x[j] != x[i])
    if not pairs:
        return None
    return statistics.median(pairs)


def beta_from_groups(rows, g):
    """合并产额比的 β：0.5*ln[(Σcalled/Σa)|g=1 ÷ (Σcalled/Σa)|g=0]；某组为空返回 None。"""
    c1 = a1 = c0 = a0 = 0.0
    for r, gi in zip(rows, g):
        if gi:
            c1 += r["called"]
            a1 += r["a"]
        else:
            c0 += r["called"]
            a0 += r["a"]
    if a1 <= 0 or a0 <= 0 or c1 <= 0 or c0 <= 0:
        return None
    return 0.5 * math.log((c1 / a1) / (c0 / a0))


def boot_ols(x, y):
    rng = random.Random(SEED)
    n = len(x)
    out, degen = [], 0
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        xb = [x[i] for i in idx]
        yb = [y[i] for i in idx]
        g = ols_slope(xb, yb)
        if g is None:
            degen += 1
        else:
            out.append(g)
    return out, degen


def boot_ts(x, y):
    rng = random.Random(SEED)
    n = len(x)
    out, degen = [], 0
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        xb = [x[i] for i in idx]
        yb = [y[i] for i in idx]
        g = theil_sen(xb, yb)
        if g is None:
            degen += 1
        else:
            out.append(g)
    return out, degen


def main():
    raw = read_csv(SRC)
    emp = {r["cohort"]: r for r in read_csv(EMP)}
    probs = []
    out_rows = []

    for cohort in COHORTS:
        rows = []
        for r in raw:
            if r["cohort"] != cohort:
                continue
            rows.append({
                "sample": r["sample"],
                "a": float(r["a"]),
                "called": float(r["called"]),
                "comp_true": float(r["comp_true"]),
                "mu": float(r["mu"]),
                "g": int(float(r["g"])),
            })
        if not rows:
            sys.exit(f"缺队列 {cohort}")
        n = len(rows)

        # --- 自检 a：mu = called/a
        for r in rows:
            if abs(r["mu"] - r["called"] / r["a"]) > TOL_MU * max(1.0, abs(r["mu"])):
                probs.append(f"{cohort} {r['sample']} mu={r['mu']} ≠ called/a={r['called']/r['a']}")

        x = [math.log(r["comp_true"]) for r in rows]
        y = [math.log(r["mu"]) for r in rows]

        # --- 连续斜率（点估计）
        g_ols = ols_slope(x, y)
        g_ts = theil_sen(x, y)
        if g_ols is None or g_ts is None:
            sys.exit(f"{cohort} 斜率无法计算")

        v_ols, d_ols = boot_ols(x, y)
        v_ts, d_ts = boot_ts(x, y)
        s_ols = summarize(v_ols)
        s_ts = summarize(v_ts)

        # --- 自检 c：CI 包含点估计
        if not (s_ols["lo"] < g_ols < s_ols["hi"]):
            probs.append(f"{cohort} OLS CI 不含点估计")
        if not (s_ts["lo"] < g_ts < s_ts["hi"]):
            probs.append(f"{cohort} Theil–Sen CI 不含点估计")

        # --- 切点敏感性
        comp_sorted = sorted(r["comp_true"] for r in rows)
        betas = {}
        for name, q in CUTS:
            thr = statistics.median(comp_sorted) if q == 0.50 else percentile(comp_sorted, q)
            if q == 0.50 and abs(thr - statistics.median(comp_sorted)) > 1e-12:
                probs.append(f"{cohort} q=0.50 阈值 ≠ median")
            gl = [1 if r["comp_true"] > thr else 0 for r in rows]
            if sum(gl) == 0 or sum(gl) == n:
                probs.append(f"{cohort} q={q} 切分后某组为空")
            b = beta_from_groups(rows, gl)
            if b is None:
                probs.append(f"{cohort} q={q} β 无法计算")
            betas[name] = b
            if q == 0.50:
                # 与输入表 g 列逐行一致
                for r, gi in zip(rows, gl):
                    if gi != r["g"]:
                        probs.append(f"{cohort} {r['sample']} q50 组别 ≠ 输入 g")
                # --- 自检 b：复现冻结 β̂
                beta_emp = float(emp[cohort]["beta_hat"])
                if abs(b - beta_emp) > TOL_BETA:
                    probs.append(f"{cohort} beta_q50 {b:.12f} ≠ 冻结 beta_hat {beta_emp:.12f}")

        # --- 等效压缩换算（高/低半区 = 中位切分 g）
        gx1 = [xi for xi, r in zip(x, rows) if r["g"] == 1]
        gx0 = [xi for xi, r in zip(x, rows) if r["g"] == 0]
        x_gap = sum(gx1) / len(gx1) - sum(gx0) / len(gx0)
        if not (x_gap > 0):
            probs.append(f"{cohort} x_gap={x_gap} ≤ 0")
        implied = math.exp(g_ols * x_gap)
        measured = float(emp[cohort]["comp_inflate"])

        out_rows.append({
            "cohort": cohort,
            "n_donors": n,
            "x_gap_high_minus_low": f"{x_gap:.6f}",
            "ols_slope": f"{g_ols:.6f}",
            "ols_boot_sd": f"{s_ols['sd']:.6f}",
            "ols_ci_lo": f"{s_ols['lo']:.6f}",
            "ols_ci_hi": f"{s_ols['hi']:.6f}",
            "ols_n_valid": s_ols["n"],
            "ts_slope": f"{g_ts:.6f}",
            "ts_boot_sd": f"{s_ts['sd']:.6f}",
            "ts_ci_lo": f"{s_ts['lo']:.6f}",
            "ts_ci_hi": f"{s_ts['hi']:.6f}",
            "ts_n_valid": s_ts["n"],
            "beta_q35": f"{betas['q35']:.6f}",
            "beta_q50": f"{betas['q50']:.6f}",
            "beta_q65": f"{betas['q65']:.6f}",
            "implied_compression_ols": f"{implied:.6f}",
            "measured_compression": f"{measured:.6f}",
            "n_boot": B,
            "seed": SEED,
            "ci_level": CI_LEVEL,
        })

    if probs:
        print("[FAIL] 自检未通过：")
        for p in probs:
            print("  -", p)
        sys.exit(1)

    cols = list(out_rows[0].keys())
    with open(OUT, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(out_rows)

    print("[ok] 自检通过；写出", OUT)
    for r in out_rows:
        print("  %s n=%s OLS %.4f [%s, %s] (sd %s) | TS %.4f [%s, %s] | "
              "beta q35/q50/q65 = %s/%s/%s | implied comp %s vs measured %s"
              % (r["cohort"], r["n_donors"], float(r["ols_slope"]), r["ols_ci_lo"], r["ols_ci_hi"],
                 r["ols_boot_sd"], float(r["ts_slope"]), r["ts_ci_lo"], r["ts_ci_hi"],
                 r["beta_q35"], r["beta_q50"], r["beta_q65"],
                 r["implied_compression_ols"], r["measured_compression"]))


if __name__ == "__main__":
    main()
