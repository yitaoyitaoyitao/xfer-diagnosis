# -*- coding: utf-8 -*-
"""A（报告标准）所需的两个数值：

1) 纯抽样噪声下 rho 的 95% 区间宽度 vs 样本量 n —— 用于说明「0.85 线低于分辨率」，
   不涉及任何污染假设（k=0、called=a），只有「用有限细胞估计端点」这一件事。
2) 10 个（队列×规则）单元的 `sd(d)/sd(p)` —— 替代 rho 的标准化位移量，
   仅作一致性核对（rho 是 p 与 p+d 的函数，故此量接近代数关系，不作证据）。

输出：results/coupling/reporting_standard/
"""
import argparse
import csv
import json
import os

import numpy as np
from scipy.stats import spearmanr

SEED = 0
NREP = 2000
P_LO, P_HI = 0.05, 0.35  # 端点真实区间：与实测三队列 0.00–0.47 的前 90% 分位一致


def rho_floor(n, n_target, nrep=NREP, seed=SEED, rng=None):
    """k=0（没错判），只用 n_target 个目标细胞估计端点时 rho 的分布。"""
    rng = rng or np.random.default_rng(seed)
    out = np.empty(nrep)
    for i in range(nrep):
        p = rng.uniform(P_LO, P_HI, n)
        # 每样本 n_target 个真阳性细胞，观测到的阳性数 ~ Binom(n_target, p)
        ph = rng.binomial(int(n_target), p) / float(n_target)
        if np.all(ph == ph[0]):
            out[i] = np.nan
            continue
        out[i] = spearmanr(p, ph).statistic
    out = out[np.isfinite(out)]
    lo, hi = np.percentile(out, [2.5, 97.5])
    return float(np.median(out)), float(lo), float(hi), float((hi - lo) / 2), len(out)


def cohort_floor(n_targets, nrep=NREP, seed=SEED):
    """按队列真实的逐样本目标细胞数，算 k=0 时 rho 的 95% 区间。

    这比用中位数固定 N 更忠实：细胞数少的样本方差大，混合后会略微放宽区间。
    """
    rng = np.random.default_rng(seed)
    nt = np.asarray(n_targets, dtype=float)
    n = len(nt)
    out = np.empty(nrep)
    for i in range(nrep):
        p = rng.uniform(P_LO, P_HI, n)
        ph = rng.binomial(nt.astype(int), p) / nt
        if np.all(ph == ph[0]):
            out[i] = np.nan
            continue
        out[i] = spearmanr(p, ph).statistic
    out = out[np.isfinite(out)]
    lo, hi = np.percentile(out, [2.5, 97.5])
    return {"n_donors": n, "n_target_median": float(np.median(nt)),
            "n_target_min": float(nt.min()), "n_target_max": float(nt.max()),
            "rho_median": round(float(np.median(out)), 4),
            "ci_lo": round(float(lo), 4), "ci_hi": round(float(hi), 4),
            "ci_halfwidth": round(float((hi - lo) / 2), 4),
            "crosses_085": "yes" if lo < 0.85 <= hi else "no"}


def load_cohort_targets(root):
    """四个队列的逐样本目标细胞数（真值侧的细胞数）。"""
    out = {}
    f = os.path.join(root, "results/natural/176078_per_sample_precision.csv")
    fsim = os.path.join(root, "results/dilution/sim_input_all26.csv")
    if os.path.exists(f) and os.path.exists(fsim):
        auth = {r["sample"]: float(r["a"]) for r in csv.DictReader(
            open(fsim, encoding="utf-8-sig")) if r["cohort"] == "GSE176078"}
        v = [auth[r["gsm"]] for r in csv.DictReader(open(f, encoding="utf-8-sig"))]
        out["GSE176078(CAF>=20)"] = [x for x in v if x >= 20]
    f = os.path.join(root, "results/natural/198732_per_sample_metrics.csv")
    if os.path.exists(f):
        out["GSE198732"] = [float(r["n_fib_author"])
                            for r in csv.DictReader(open(f, encoding="utf-8-sig"))]
    # 优先用三队列并表（含结肠 05a8c945）；否则退回两队列表
    f = os.path.join(root, "results/coupling/benchmark/a5_batch/gate_per_donor_all.csv")
    if not os.path.exists(f):
        f = os.path.join(root, "results/coupling/benchmark/a5_batch/gate_per_donor.csv")
    if os.path.exists(f):
        rows = [r for r in csv.DictReader(open(f, encoding="utf-8-sig"))
                if r["status"] == "ok"]
        for ds in sorted({r["dataset"] for r in rows}):
            out[ds] = [float(r["n_fib_author"]) for r in rows if r["dataset"] == ds]
    return out


def displacement_table(per_donor, rules):
    rows = list(csv.DictReader(open(per_donor, encoding="utf-8-sig")))
    # 兼容两种输入：gate_per_donor.csv（有 status）与 q_donor_level.csv（无 status）
    rows = [r for r in rows if r.get("status", "ok") == "ok"]
    out = []
    for ds in sorted({r["dataset"] for r in rows}):
        sub = [r for r in rows if r["dataset"] == ds]
        for t in rules:
            pair = [(float(r["p"]), float(r[f"{t}_ptil"]))
                    for r in sub if r.get(f"{t}_ptil") not in ("", None)]
            if len(pair) < 5:
                continue
            p = np.array([a for a, _ in pair])
            d = np.array([b - a for a, b in pair])
            sp, sd = float(np.std(p, ddof=1)), float(np.std(d, ddof=1))
            out.append({
                "dataset": ds, "rule": t, "n_donors": len(pair),
                "mean_abs_d": round(float(np.mean(np.abs(d))), 5),
                "sd_d": round(sd, 5), "sd_p": round(sp, 5),
                "sd_d_over_sd_p": round(sd / sp, 4) if sp > 0 else "",
            })
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--per-donor", default="results/coupling/benchmark/a5_batch/gate_per_donor.csv")
    ap.add_argument("--outdir", default="results/coupling/reporting_standard")
    ap.add_argument("--root", default="", help="项目根目录（默认当前工作目录）")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)

    rng = np.random.default_rng(SEED)
    floor = []
    for n_target in (50, 100, 200, 500):
        for n in (6, 9, 12, 15, 20, 30, 50):
            med, lo, hi, hw, k = rho_floor(n, n_target, rng=rng)
            floor.append({"n_donors": n, "n_target_cells": n_target,
                          "rho_median": round(med, 4),
                          "ci_lo": round(lo, 4), "ci_hi": round(hi, 4),
                          "ci_halfwidth": round(hw, 4),
                          "crosses_085": "yes" if lo < 0.85 <= hi else "no",
                          "n_rep_ok": k})
    with open(os.path.join(a.outdir, "rho_sampling_floor.csv"), "w", newline="",
              encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(floor[0]))
        w.writeheader()
        w.writerows(floor)

    disp = displacement_table(a.per_donor,
                              ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"])
    with open(os.path.join(a.outdir, "displacement_units.csv"), "w", newline="",
              encoding="utf-8-sig") as f:
        w = csv.DictWriter(f, fieldnames=list(disp[0]))
        w.writeheader()
        w.writerows(disp)

    # 四个真实队列：按各自逐样本目标细胞数算无误差地板
    root = a.root or os.getcwd()
    cohorts = []
    for name, nt in load_cohort_targets(root).items():
        if len(nt) < 5:
            continue
        r = cohort_floor(nt)
        r["cohort"] = name
        cohorts.append(r)
    if cohorts:
        with open(os.path.join(a.outdir, "cohort_floor.csv"), "w", newline="",
                  encoding="utf-8-sig") as f:
            cols = ["cohort"] + [k for k in cohorts[0] if k != "cohort"]
            w = csv.DictWriter(f, fieldnames=cols)
            w.writeheader()
            w.writerows(cohorts)

    meta = {"seed": SEED, "n_rep": NREP, "p_range": [P_LO, P_HI],
            "note": "k=0（无错判）；rho 的离散只来自端点估计的细胞抽样",
            "per_donor": a.per_donor}
    json.dump(meta, open(os.path.join(a.outdir, "run_meta.json"), "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)

    print(f"{'n_target':>8}{'n_donors':>9}{'rho中位':>9}{'95%CI':>18}{'半宽':>7}  含0.85")
    for r in floor:
        print(f"{r['n_target_cells']:>8}{r['n_donors']:>9}{r['rho_median']:>9.3f}"
              f"{'  [%.2f, %.2f]' % (r['ci_lo'], r['ci_hi']):>18}"
              f"{r['ci_halfwidth']:>7.3f}  {r['crosses_085']}")
    print()
    print(f"{'队列':<10}{'规则':<14}{'n':>4}{'|d|均值':>9}{'sd(d)':>8}{'sd(p)':>8}{'比值':>7}")
    for r in disp:
        print(f"{r['dataset']:<10}{r['rule']:<14}{r['n_donors']:>4}"
              f"{r['mean_abs_d']:>9.4f}{r['sd_d']:>8.4f}{r['sd_p']:>8.4f}"
              f"{r['sd_d_over_sd_p']:>7.2f}")

    if cohorts:
        print()
        print(f"{'队列':<22}{'n':>4}{'目标细胞中位':>11}{'min':>6}{'max':>6}"
              f"{'95%CI':>17}{'半宽':>7}  含0.85")
        for r in cohorts:
            print(f"{r['cohort']:<22}{r['n_donors']:>4}{r['n_target_median']:>11.0f}"
                  f"{r['n_target_min']:>6.0f}{r['n_target_max']:>6.0f}"
                  f"{'  [%.2f, %.2f]' % (r['ci_lo'], r['ci_hi']):>17}"
                  f"{r['ci_halfwidth']:>7.3f}  {r['crosses_085']}")


if __name__ == "__main__":
    main()
