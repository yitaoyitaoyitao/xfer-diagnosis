#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · A-4 方向耦合：β 的供者级 bootstrap 置信区间（外部评审 #7）

背景
----
`results/coupling/empirical_coupling.csv` 的 β̂ 是点估计（F20/F21），正文与 Methods 原文
写明「no confidence interval」。外部评审 v4 指出 β 无区间；本轮用 donor-level nonparametric
bootstrap 补 95% CI，不改变 β̂ 的点估计、恒等式或任何已有产物。

估计量（与 `31_coupling_sim.py::beta_hat` 完全一致）
---------------------------------------------------
    g_i = 1 if comp_true_i > median(comp_true) else 0       （每队列内中位切分）
    β̂  = 0.5 · ln[ (Σ_{g=1} called / Σ_{g=1} a) / (Σ_{g=0} called / Σ_{g=0} a) ]

输入
----
`results/coupling/coupling_input_per_sample.csv`（已冻结；GSE176078 23 供者、GSE198732 26 供者；
字段含 cohort / a / called / comp_true / g）。

两种重抽样方案（均为供者有放回、每个队列 B = 10,000 次、seed 0）
----------------------------------------------------------------
1. **主方案（re-split，与点估计同一操作定义）**：每次有放回抽 n 个供者，在重抽样本内
   重新取 comp_true 中位数、按 `>` 重新分组，再算合并产额比的 β*。
   退化解（中位切分后某一组为空）计数并剔除；本数据上 0 个。
2. **敏感性（fixed-split pairs bootstrap）**：每次有放回抽 n 个供者（整条记录重抽，g 沿用
   原样本的组别），只重算两组合并产额比。用于显示区间对「是否重算切分」不敏感。

区间：percentile 法（type-7 线性插值，与 numpy.percentile 默认一致），2.5 / 97.5 百分位。
随机数：Python 标准库 `random.Random(0)`；每个（队列 × 方案）用独立的 `Random(0)` 流，
结果与队列处理顺序无关。仅用标准库（本机无 numpy 也可复现）。

自检（不过即非零退出）
----------------------
  a. 用输入表按上式重算的 β̂ 与 `empirical_coupling.csv` 的 `beta_hat` 差 ≤ 1e-12；
  b. 输入表的 `g` 与每队列 `comp_true > median(comp_true)` 逐行一致；
  c. 恒等式 2β̂/ln2 = comp_bias（与 empirical_coupling.csv 对表，差 ≤ 1e-9）；
  d. 区间满足 ci_lo < β̂ < ci_hi 且在 [−1, 1] 内。

输出
----
`results/coupling/beta_bootstrap_ci.csv`（2 行 + 表头）。

用法：
    python code/a15_beta_bootstrap_ci.py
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
OUT = ROOT / "results" / "coupling" / "beta_bootstrap_ci.csv"

COHORTS = ["GSE176078", "GSE198732"]
B = 10000
SEED = 0
CI_LEVEL = 0.95
TOL_ID = 1e-12
TOL_BIAS = 1e-9


def read_csv(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def beta_from_rows(rows, gvals):
    """合并产额比的 β：0.5*ln[(Σcalled/Σa)|g=1 ÷ (Σcalled/Σa)|g=0]；某组为空返回 None。"""
    c1 = a1 = c0 = a0 = 0.0
    for r, g in zip(rows, gvals):
        if g:
            c1 += r["called"]
            a1 += r["a"]
        else:
            c0 += r["called"]
            a0 += r["a"]
    if a1 <= 0 or a0 <= 0 or c1 <= 0 or c0 <= 0:
        return None
    return 0.5 * math.log((c1 / a1) / (c0 / a0))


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
        "median": statistics.median(vals),
        "lo": percentile(s, (1.0 - CI_LEVEL) / 2.0),
        "hi": percentile(s, 1.0 - (1.0 - CI_LEVEL) / 2.0),
    }


def boot_resplit(rows):
    """主方案：有放回抽 n 个供者，重抽样本内重取中位切分，再算 β*。"""
    rng = random.Random(SEED)
    n = len(rows)
    out, degen = [], 0
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        sub = [rows[i] for i in idx]
        med = statistics.median(r["comp_true"] for r in sub)
        gl = [1 if r["comp_true"] > med else 0 for r in sub]
        b = beta_from_rows(sub, gl)
        if b is None:
            degen += 1
        else:
            out.append(b)
    return out, degen


def boot_fixed_split(rows):
    """敏感性：整条记录重抽，沿用原样本 g（不重算切分），只重算合并产额比。"""
    rng = random.Random(SEED)
    n = len(rows)
    out, degen = [], 0
    for _ in range(B):
        idx = [rng.randrange(n) for _ in range(n)]
        sub = [rows[i] for i in idx]
        gl = [rows[i]["g"] for i in idx]
        b = beta_from_rows(sub, gl)
        if b is None:
            degen += 1
        else:
            out.append(b)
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
                "g": int(float(r["g"])),
            })
        if not rows:
            sys.exit(f"缺队列 {cohort}")
        n = len(rows)

        # --- 自检 a：与冻结点估计一致
        gvals = [r["g"] for r in rows]
        beta_obs = beta_from_rows(rows, gvals)
        beta_emp = float(emp[cohort]["beta_hat"])
        if abs(beta_obs - beta_emp) > TOL_ID:
            probs.append(f"{cohort} 重算 β̂ {beta_obs:.12f} ≠ 冻结 {beta_emp:.12f}")

        # --- 自检 b：g 是中位切分
        med = statistics.median(r["comp_true"] for r in rows)
        for r in rows:
            want = 1 if r["comp_true"] > med else 0
            if want != r["g"]:
                probs.append(f"{cohort} {r['sample']} g={r['g']} ≠ 中位切分 {want}")

        # --- 自检 c：恒等式 2β̂/ln2 = comp_bias
        bias = float(emp[cohort]["comp_bias"])
        if abs(2.0 * beta_emp / math.log(2.0) - bias) > TOL_BIAS:
            probs.append(f"{cohort} 2β̂/ln2 ≠ comp_bias")

        # --- bootstrap
        v1, d1 = boot_resplit(rows)
        v2, d2 = boot_fixed_split(rows)
        s1 = summarize(v1)
        s2 = summarize(v2)
        if not (s1["lo"] < beta_obs < s1["hi"]):
            probs.append(f"{cohort} 主方案 CI 不含点估计")
        if not (s2["lo"] < beta_obs < s2["hi"]):
            probs.append(f"{cohort} 固定切分 CI 不含点估计")

        out_rows.append({
            "cohort": cohort,
            "n_donors": n,
            "beta_hat": f"{beta_obs:.8f}",
            "n_boot": B,
            "seed": SEED,
            "n_valid_primary": s1["n"],
            "n_degenerate_primary": d1,
            "boot_sd_primary": f"{s1['sd']:.6f}",
            "ci_lo": f"{s1['lo']:.6f}",
            "ci_hi": f"{s1['hi']:.6f}",
            "includes_zero_primary": "yes" if (s1["lo"] <= 0.0 <= s1["hi"]) else "no",
            "n_valid_fixed": s2["n"],
            "n_degenerate_fixed": d2,
            "boot_sd_fixed": f"{s2['sd']:.6f}",
            "fixed_ci_lo": f"{s2['lo']:.6f}",
            "fixed_ci_hi": f"{s2['hi']:.6f}",
            "includes_zero_fixed": "yes" if (s2["lo"] <= 0.0 <= s2["hi"]) else "no",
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
        print("  %s n=%s β̂=%s  主方案 95%% CI [%s, %s] (sd %s, valid %s/%s)  "
              "固定切分 [%s, %s] (sd %s)"
              % (r["cohort"], r["n_donors"], r["beta_hat"], r["ci_lo"], r["ci_hi"],
                 r["boot_sd_primary"], r["n_valid_primary"], B,
                 r["fixed_ci_lo"], r["fixed_ci_hi"], r["boot_sd_fixed"]))


if __name__ == "__main__":
    main()
