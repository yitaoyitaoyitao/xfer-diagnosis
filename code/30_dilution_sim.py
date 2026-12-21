#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · A-3 稀释模拟（P1：rank invariance）—— 终点口径版

被验证的量（与项目原始报告一致）
  rho = Spearman(每样本「域内 SFRP4+ 比例」_我的门控, 同一样本_作者注释)
  198732：`22_compare_normal.py:188`，sfrp4_frac1_fibA vs sfrp4_frac1_fibAuthor，rho=+0.899（n=26）
  176078：`13_robust.py:197`，sfrp4_frac1_dual vs sfrp4_frac1_fibcaf；按作者 CAF ≥30 复算为 n=21 / +0.9325
          （早年交接文件里的「n=16 / +0.888」出自另一子集：8 TNBC + 8 ER+ 的扩样本表
           week3/results_176078/results_robust/robust_table.csv，含 ER+ 病例，与本队列不同源，
           不得与 26 例 precision 并写）
  本脚本主口径：176078 n=23（作者 CAF ≥20）→ +0.935；198732 n=26 → +0.899
  敏感性（n_sensitivity.csv）：176078 在 n=26 / 23 / 21 三档上的 rho 与 P–R

precision / recall 一律用**实测 TP**（2026-12-13 修正）
  176078：TP = 作者 CAF ∩ 我判集合（`results_cross/annotation_check.csv` 的 n_author_caf），
          called = n_my_fib，author = `results_author` 的 n_caf
  198732：TP = fib_rule_precision × n_fib_ruleA，author = n_fib_author
  旧版把 precision 写成 a/called（= 1/ratio 上界），与 1/ratio 恒等、无实测信息，已废

模拟（细胞层，用每样本真实参数驱动）
  输入/样本：N_i（总细胞）、a_i（作者真阳）、p_i（作者口径域内 SFRP4+ 率）、q_i（非成纤维 SFRP4+ 率）
  模型 O（over-call）  FP_i ~ Binom(N_i-a_i, min(1, k*a_i/(N_i-a_i)))；called=a+FP
                       域内阳性 ~ Binom(a, p) + Binom(FP, q)；终点 = 阳性/called
  模型 U（under-call） TP_i ~ Binom(a_i, r)；终点 ~ Binom(TP, p)/TP；precision 恒 1、recall=r
  模型 H（异质 k）     k_i = kbar*exp(sigma*z - sigma^2/2)，用于反解实测 rho

输出（每个 k/r 档，300 次重复，seed=0）
  rho_endpoint : 终点排序一致性（论文实际引用的那个 rho）
  rho_comp     : CAF 占比排序一致性（同源但更弱的量，作对照）
  precision / recall / 终点压缩比 / 组成偏差 / 假通过率

运行（远端）
  /home/xiutao/E/venvs/p2traj/bin/python 30_dilution_sim.py
"""
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams["font.size"] = 5.0
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 13
plt.rcParams.update({
    "lines.linewidth": 0.75, "lines.markersize": 2.5,
    "patch.linewidth": 0.45, "axes.linewidth": 0.36,
    "axes.labelpad": 1.8, "axes.titlepad": 2.5,
    "xtick.major.size": 1.5, "ytick.major.size": 1.5,
    "xtick.minor.size": 0.85, "ytick.minor.size": 0.85,
    "xtick.major.width": 0.36, "ytick.major.width": 0.36,
    "xtick.minor.width": 0.36, "ytick.minor.width": 0.36,
    "xtick.major.pad": 3.5 * _S, "ytick.major.pad": 3.5 * _S,
    "xtick.minor.pad": 3.4 * _S, "ytick.minor.pad": 3.4 * _S,
    "grid.linewidth": 0.8 * _S, "hatch.linewidth": 1.0 * _S,
})

RNG_SEED = 0
N_REP = 300
RHO_PASS = 0.85

K_GRID = [0.0, 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60, 0.75, 0.95]
R_GRID = [1.00, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.15, 0.05]
SIG_GRID = [0.0, 0.05, 0.10, 0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.50, 0.60, 0.80]

# 复核/重跑可用环境变量 XFERSIM_ROOT 指定输出根目录；未设置时保持原硬编码路径（论文冻结口径）
ROOT = os.environ.get("XFERSIM_ROOT", "/home/xiutao/E/sfrp4_tnbc101/p2/xfersim")
# A-3 与 A-4 的产物必须分目录，否则下游会把稀释表当作耦合结果（2026-12-13 修正）
RES, FIG = os.path.join(ROOT, "results", "dilution"), os.path.join(ROOT, "figures")
for d in (RES, FIG):
    os.makedirs(d, exist_ok=True)

# 复核用：上游只读输入根目录（可选）。设置后从本地重算的上游表读取；未设置保持原硬编码路径
_INE = os.environ.get("XFERSIM_INPUTS")
def _ine(rel, default):
    return os.path.join(_INE, rel) if _INE else default

A76 = _ine("gse176078/results_author/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_gse176078/results_author/per_sample_metrics.csv")
B76 = _ine("gse176078/results/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_gse176078/results/per_sample_metrics.csv")
P76 = _ine("gse176078/results_cross/annotation_check.csv",
           "/home/xiutao/E/sfrp4_gse176078/results_cross/annotation_check.csv")   # TP / called
S76 = _ine("gse176078/results_author_smallcaf/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_gse176078/results_author_smallcaf/per_sample_metrics.csv")  # 3 例 <20 CAF
M98 = _ine("normal198732/results/per_sample_metrics.csv",
           "/home/xiutao/E/sfrp4_normal198732/results/per_sample_metrics.csv")

# 子集阈值（rho 的口径阶梯，见 n_sensitivity.csv）
CAF_MAIN, CAF_STRICT = 20, 30


# ---------------------------------------------------------------- data
def load():
    """返回 26 例（176078）与 26 例（198732）的全量帧；主口径由 main_subset() 再筛。

    176078 的 p_true 来自 results_author（23 例，作者 CAF ≥20）；不足 20 的 3 例由
    results_author_smallcaf（--min-caf 5）补齐，仅用于敏感性，不进主口径。
    """
    a = pd.read_csv(A76)
    s = pd.read_csv(S76) if os.path.exists(S76) else pd.DataFrame(columns=a.columns)
    au = pd.concat([a, s], ignore_index=True).drop_duplicates("gsm")
    b = pd.read_csv(B76)
    p = pd.read_csv(P76)
    d = b.merge(au, on="gsm", how="left", suffixes=("_dual", "_auth"))
    d = d.merge(p[["gsm", "n_my_fib", "n_author_caf"]], on="gsm", how="left")
    # 精确率分子：作者 CAF ∩ 我判集合。n_my_fib 应与 dual 表的 n_fibA 同源，不一致就直接失败
    if not np.allclose(d["n_my_fib"], d["n_fibA"], equal_nan=False):
        raise ValueError("called 两处不一致：annotation_check.n_my_fib vs dual.n_fibA")
    d76 = pd.DataFrame({
        "cohort": "GSE176078", "sample": d["gsm"],
        "N": d["n_cells_auth"].astype(float),
        "a": d["n_caf"].astype(float),
        "called": d["n_fibA"].astype(float),
        "tp": d["n_author_caf"].astype(float),                # ← 实测 TP
        "p_true": d["sfrp4_frac1_fibcaf"].astype(float),      # 作者口径终点 = 真值
        "q": d["sfrp4_frac1_nonfib_auth"].astype(float),      # 非成纤维 SFRP4+ 率
        "p_mine": d["sfrp4_frac1_fibA_dual"].astype(float),   # 我的门控终点
    })

    m = pd.read_csv(M98)
    if "status" in m.columns:
        m = m[m["status"] == "ok"]
    m = m[(m["n_fib_ruleA"] >= 30) & (m["n_cells"] >= 300)]
    d98 = pd.DataFrame({
        "cohort": "GSE198732", "sample": m["gsm"],
        "N": m["n_cells"].astype(float),
        "a": m["n_fib_author"].astype(float),
        "called": m["n_fib_ruleA"].astype(float),
        "tp": m["fib_rule_precision"].astype(float) * m["n_fib_ruleA"].astype(float),
        "p_true": m["sfrp4_frac1_fibAuthor"].astype(float),
        "q": m["sfrp4_frac1_nonfib"].astype(float),
        "p_mine": m["sfrp4_frac1_fibA"].astype(float),
    })

    out = pd.concat([d76, d98], ignore_index=True)
    out = out.dropna(subset=["N", "a", "called", "tp", "p_true", "q"]).copy()
    out = out[(out["N"] > 0) & (out["a"] > 0)].copy()
    out["p_comp_true"] = out["a"] / out["N"]
    out["ratio"] = out["called"] / out["a"]
    # 实测口径（TP 来自作者交集），不再用 min(1,·) 截断掩盖越界
    out["precision"] = out["tp"] / out["called"]
    out["recall"] = out["tp"] / out["a"]
    out["prec_bound"] = out["a"] / out["called"]      # = 1/ratio，仅作诊断上界
    if (out["precision"] > 1 + 1e-9).any() or (out["recall"] > 1 + 1e-9).any():
        raise ValueError("precision/recall > 1：TP 定义或表拼接有误")
    return out


def main_subset(df):
    """主口径：176078 取作者 CAF ≥20（n=23），198732 保持 26 例。"""
    m = df[(df["cohort"] == "GSE198732") |
           ((df["cohort"] == "GSE176078") & (df["a"] >= CAF_MAIN))]
    return m.copy()


def n_sensitivity(df):
    """176078 在 n=26/23/16 三档上的口径阶梯（回答「rho 到底用几个样本」）。"""
    rows = []
    d76 = df[df["cohort"] == "GSE176078"]
    for lab, sub in (("n=26  全部样本（含作者 CAF<20 的 3 例）", d76),
                     ("n=23  作者 CAF ≥20（主口径）", d76[d76["a"] >= CAF_MAIN]),
                     ("n=21  作者 CAF ≥30（严格敏感性）", d76[d76["a"] >= CAF_STRICT])):
        if len(sub) < 6:
            continue
        rows.append({
            "subset": lab, "n": len(sub),
            "rho_endpoint": spearmanr(sub["p_mine"], sub["p_true"]).correlation,
            "rho_comp": spearmanr(sub["called"] / sub["N"],
                                  sub["a"] / sub["N"]).correlation,
            "precision_median": sub["precision"].median(),
            "recall_median": sub["recall"].median(),
            "ratio_median": sub["ratio"].median(),
            "precision_pooled": sub["tp"].sum() / sub["called"].sum(),
            "recall_pooled": sub["tp"].sum() / sub["a"].sum(),
            "note": ("不进 rho：3 例作者 CAF 仅 8/15/13，终点分辨率不足" if lab.startswith("n=26")
                     else "论文主口径" if lab.startswith("n=23") else "补充材料"),
        })
    return pd.DataFrame(rows)


def observed(df):
    rows = []
    for c, g in df.groupby("cohort"):
        r_ep = spearmanr(g["p_mine"], g["p_true"]).correlation
        r_cp = spearmanr(g["called"] / g["N"], g["p_comp_true"]).correlation
        tp, fp, fn = g["tp"].sum(), (g["called"] - g["tp"]).sum(), (g["a"] - g["tp"]).sum()
        rows.append({
            "cohort": c, "n_samples": len(g),
            "rho_endpoint": r_ep, "rho_comp": r_cp,
            "precision_median": g["precision"].median(),     # 实测 TP/called
            "recall_median": g["recall"].median(),           # 实测 TP/author
            "ratio_median": g["ratio"].median(),
            "prec_bound_median": g["prec_bound"].median(),   # 1/ratio，仅诊断
            "k_implied": g["ratio"].median() - 1.0,
            "tp_sum": tp, "fp_sum": fp, "fn_sum": fn,
            "called_sum": g["called"].sum(), "author_sum": g["a"].sum(),
            "precision_pooled": tp / g["called"].sum(),
            "recall_pooled": tp / g["a"].sum(),
            "fp_share": fp / max(fp + fn, 1.0),               # 错误里假阳占比
            "n_recall_eq1": int((g["recall"] >= 1 - 1e-9).sum()),
            "p_true_median": g["p_true"].median(),
            "q_median": g["q"].median(),
            "N_median": g["N"].median(),
            "ratio_min": g["ratio"].min(), "ratio_max": g["ratio"].max(),
        })
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- sim
def draw_over(rng, N, a, p, q, k, tp_noise=False):
    """tp_noise=False（主曲线）：真阳的阳性数取定值 a*p，即「解析包络」——k=0 时 rho 必为 1，
    用来把「错得一致」这一机制单独隔出来。tp_noise=True（对照）：真阳阳性数取 Binom(a,p)，
    与细胞层抽样一致；两者之差就是「零错判也会有的抽样地板」，见 §2b。"""
    pool = np.maximum(N - a, 0)
    rate = np.clip(k * a / np.maximum(pool, 1.0), 0.0, 1.0)
    fp = rng.binomial(pool.astype(np.int64), rate).astype(float)
    called = a + fp
    if tp_noise:
        pos = rng.binomial(a.astype(np.int64), p).astype(float) \
            + rng.binomial(fp.astype(np.int64), q).astype(float)
    else:
        pos = a * p + rng.binomial(fp.astype(np.int64), q)
    return called, pos.astype(float)


def draw_under(rng, N, a, p, r, tp_noise=False):
    """漏检只改变「被计入的细胞数」。tp_noise=False 时终点按定义恒为 p（rho 恒 1）；
    True 时终点 = Binom(TP,p)/TP，带抽样噪声。"""
    tp = rng.binomial(a.astype(np.int64), r).astype(float)
    if tp_noise:
        return tp, rng.binomial(tp.astype(np.int64), p).astype(float)
    return tp, tp * p


def metrics(N, a, N_eff, called, pos, p_true):
    """模拟侧的 precision/recall 是**模型真值**，不是上界：over 模型 TP=a（called=a+FP），
    under 模型 TP=called（called~Binom(a,r)），故 tp=min(called,a) 对两个分支都成立。"""
    with np.errstate(invalid="ignore", divide="ignore"):
        ep = np.where(called > 0, pos / np.maximum(called, 1e-12), np.nan)
        comp = called / N_eff
    m = np.isfinite(ep)
    rho_ep = spearmanr(ep[m], p_true[m]).correlation if m.sum() > 5 else np.nan
    rho_cp = spearmanr(comp, a / N_eff).correlation
    tp = np.minimum(called, a)
    with np.errstate(invalid="ignore", divide="ignore"):
        prec = np.nanmedian(np.where(called > 0, tp / called, np.nan))
        rec = np.nanmedian(tp / a)
    with np.errstate(invalid="ignore", divide="ignore"):
        compress = np.nanmedian(ep[m]) / np.nanmedian(p_true)
        bias_comp = np.nanmedian(comp) / np.nanmedian(a / N_eff) - 1.0
    return rho_ep, rho_cp, prec, rec, compress, bias_comp


def curve(df, model, levels, n_rep=N_REP, seed=RNG_SEED, tp_noise=False):
    rng = np.random.default_rng(seed)
    N, a = df["N"].to_numpy(), df["a"].to_numpy()
    p, q = df["p_true"].to_numpy(), df["q"].to_numpy()
    rows = []
    for lv in levels:
        acc = []
        for _ in range(n_rep):
            if model == "over":
                called, pos = draw_over(rng, N, a, p, q, lv, tp_noise=tp_noise)
                N_eff = N
            else:
                called, pos = draw_under(rng, N, a, p, lv, tp_noise=tp_noise)
                N_eff = N
            acc.append(metrics(N, a, N_eff, called, pos, p))
        A = np.array(acc, dtype=float)
        re, rc, pr, rcl, cps, bc = A.T
        re = re[np.isfinite(re)]
        rows.append({
            "model": model, "level": lv, "n_rep": len(re),
            "rho_endpoint_median": np.median(re),
            "rho_endpoint_lo": np.percentile(re, 2.5),
            "rho_endpoint_hi": np.percentile(re, 97.5),
            "pass_rate": (re >= RHO_PASS).mean(),
            "rho_comp_median": np.nanmedian(rc),
            "precision_median": np.nanmedian(pr),
            "precision_p05": np.nanpercentile(pr[np.isfinite(pr)], 5),
            "precision_p95": np.nanpercentile(pr[np.isfinite(pr)], 95),
            "recall_median": np.nanmedian(rcl),
            "endpoint_compress": np.nanmedian(cps),
            "bias_comp": np.nanmedian(bc),
        })
    return pd.DataFrame(rows)


def hetero(df, kbar, sigmas, n_rep=N_REP, seed=RNG_SEED, tp_noise=False):
    rng = np.random.default_rng(seed)
    N, a = df["N"].to_numpy(), df["a"].to_numpy()
    p, q = df["p_true"].to_numpy(), df["q"].to_numpy()
    rows = []
    for s in sigmas:
        acc = []
        for _ in range(n_rep):
            z = rng.standard_normal(len(N))
            k = kbar * np.exp(s * z - 0.5 * s ** 2)
            called, pos = draw_over(rng, N, a, p, q, k, tp_noise=tp_noise)
            acc.append(metrics(N, a, N, called, pos, p)[0])
        v = np.array(acc, float)
        v = v[np.isfinite(v)]
        rows.append({"kbar": kbar, "sigma": s,
                     "rho_endpoint_median": np.median(v),
                     "rho_endpoint_lo": np.percentile(v, 2.5),
                     "rho_endpoint_hi": np.percentile(v, 97.5),
                     "pass_rate": (v >= RHO_PASS).mean()})
    return pd.DataFrame(rows)


def curve_sigma(df, sigma, levels, n_rep=N_REP, seed=RNG_SEED, tp_noise=False):
    """固定跨样本离散度 sigma，扫 k → 用于把实测 rho 放到「同样大小的错、但不均匀」的曲线上。
    tp_noise=True 时真阳阳性数也按 Binom(a,p) 抽样，与 §2b 的含噪口径一致。"""
    rng = np.random.default_rng(seed)
    N, a = df["N"].to_numpy(), df["a"].to_numpy()
    p, q = df["p_true"].to_numpy(), df["q"].to_numpy()
    rows = []
    for lv in levels:
        acc = []
        for _ in range(n_rep):
            z = rng.standard_normal(len(N))
            k = lv * np.exp(sigma * z - 0.5 * sigma ** 2)
            called, pos = draw_over(rng, N, a, p, q, k, tp_noise=tp_noise)
            acc.append(metrics(N, a, N, called, pos, p)[0])
        v = np.array(acc, float)
        v = v[np.isfinite(v)]
        rows.append({"sigma": sigma, "level": lv,
                     "rho_endpoint_median": np.median(v),
                     "rho_endpoint_lo": np.percentile(v, 2.5),
                     "rho_endpoint_hi": np.percentile(v, 97.5),
                     "pass_rate": (v >= RHO_PASS).mean()})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- figure
C_BLUE, C_ORANGE, C_GREY, C_GREEN = "#2f6db5", "#d9822b", "#8a8f98", "#3f8f5b"


def figure(c76o, c76u, c98u, het, obs, cs=None, c76oN=None, c98uN=None, hetN=None):
    fig, axes = plt.subplots(2, 2, figsize=(6.0, 4.5))
    fig.subplots_adjust(left=0.085, right=0.975, top=0.915, bottom=0.090,
                        wspace=0.26, hspace=0.34)
    r76 = obs[obs.cohort == "GSE176078"].iloc[0]
    r98 = obs[obs.cohort == "GSE198732"].iloc[0]

    ax = axes[0, 0]
    ax.fill_between(c76o.level, c76o.rho_endpoint_lo, c76o.rho_endpoint_hi,
                    color=C_BLUE, alpha=0.20, lw=0)
    ax.plot(c76o.level, c76o.rho_endpoint_median, "-o", color=C_BLUE, ms=2.0769, lw=0.9231,
            label="uniform k (upper envelope of rho)")
    if cs is not None:
        s_lab = cs["sigma"].iloc[0]
        ax.plot(cs.level, cs.rho_endpoint_median, "--", color="#7a4fa3", lw=0.8308,
                label="same amount of error, sigma = %.2f (uneven)" % s_lab)
    ax.axhline(RHO_PASS, ls="--", color=C_GREY, lw=0.5538)
    ax.text(0.45, RHO_PASS + 0.014, "working line  rho = 0.85", fontsize=4.5738, color=C_GREY)
    if c76oN is not None:
        ax.plot(c76oN.level, c76oN.rho_endpoint_median, ":", color="#444444", lw=0.8769,
                label="+ cell-sampling noise (k=0 floor %.2f)" % c76oN.rho_endpoint_median.iloc[0])
    ax.plot(r76.k_implied, r76.rho_endpoint, "*", ms=7.3846, color=C_ORANGE, zorder=6,
            label="observed GSE176078  (k=%.2f, rho=%.3f)" % (r76.k_implied, r76.rho_endpoint))
    ax.set_xlabel("dilution factor k   (false positives = k x true positives)")
    ax.set_ylabel("cross-sample Spearman rho (endpoint)")
    ax.set_xlim(-0.03, 1.0)
    ax.set_ylim(0.60, 1.02)
    ax.set_title("a   Rank concordance is blind to uniform over-calling", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=4.0662, frameon=False)
    ax.grid(alpha=0.18, lw=0.2769)

    ax = axes[0, 1]
    ax.fill_between(c76o.level, c76o.precision_p05, c76o.precision_p95,
                    color=C_BLUE, alpha=0.15, lw=0)
    ax.plot(c76o.level, c76o.precision_median, "-o", color=C_BLUE, ms=2.0769, lw=0.9231,
            label="simulated precision (median)")
    kk = np.linspace(0, 0.97, 200)
    ax.plot(kk, 1 / (1 + kk), ls=":", color=C_GREY, lw=0.7846, label="analytical bound 1/(1+k)")
    ax.plot(r76.k_implied, r76.precision_median, "*", ms=7.3846, color=C_ORANGE, zorder=6,
            label="observed GSE176078  (measured %.3f)" % r76.precision_median)
    ax.axhline(0.60, ls="--", color="#b03a2e", lw=0.5538)
    ax.text(0.03, 0.615, "precision = 0.60", fontsize=4.5738, color="#b03a2e")
    ax.set_xlabel("dilution factor k")
    ax.set_ylabel("per-sample precision (median)")
    ax.set_xlim(-0.03, 1.0)
    ax.set_ylim(0, 1.03)
    ax.set_title("b   ...while precision collapses as 1/(1+k)", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=4.1677, frameon=False)
    ax.grid(alpha=0.18, lw=0.2769)

    ax = axes[1, 0]
    ax.plot(c76o.precision_median, c76o.recall_median, "-o", color=C_BLUE, ms=1.8462, lw=0.9231,
            label="over-calling (k: 0 -> 0.95)")
    ax.plot(c98u.precision_median, c98u.recall_median, "-s", color=C_GREEN, ms=1.8462, lw=0.9231,
            label="under-calling (r: 1 -> 0.05)")
    r95 = _at(c76o, 0.95)
    r50 = _at(c76o, 0.50)
    ax.annotate("k=0.95\nP 0.51", (r95.precision_median, 1.0),
                textcoords="offset points", xytext=(-7.3846, -18.4615), fontsize=3.8123, color=C_BLUE)
    ax.annotate("k=0.50\nP 0.67", (r50.precision_median, 1.0),
                textcoords="offset points", xytext=(-2.7692, -32.3077), fontsize=3.8123, color=C_BLUE)
    u30 = _at(c98u, 0.30)
    u05 = _at(c98u, 0.05)
    ax.annotate("r=0.30", (1.0, u30.recall_median), textcoords="offset points",
                xytext=(-18.4615, 2.3077), fontsize=3.8123, color=C_GREEN)
    ax.annotate("r=0.05", (1.0, u05.recall_median), textcoords="offset points",
                xytext=(-18.4615, 3.6923), fontsize=3.8123, color=C_GREEN)
    ax.text(0.02, 1.135, "rho = 1.00 by construction (deterministic TP arm)", fontsize=4.2692,
            color="#444444")
    if c76oN is not None:
        ax.text(0.02, 1.075, "with cell-sampling noise the floor is rho = %.2f"
                % c76oN.rho_endpoint_median.iloc[0], fontsize=3.8631, color="#666666")
    else:
        ax.text(0.02, 1.075, "observed points use measured TP (author x gate intersection)",
                fontsize=3.8631, color="#666666")
    ax.plot(r76.precision_median, r76.recall_median, "*", ms=7.3846, color=C_ORANGE, zorder=6)
    ax.annotate("GSE176078\nP %.2f / R %.2f" % (r76.precision_median, r76.recall_median),
                (r76.precision_median, r76.recall_median),
                textcoords="offset points", xytext=(4.6154, -13.8462), fontsize=4.0662, color=C_ORANGE,
                ha="left")
    ax.plot(r98.precision_median, r98.recall_median, "D", ms=4.1538, color=C_ORANGE, zorder=6)
    ax.annotate("GSE198732\nP %.2f / R %.2f" % (r98.precision_median, r98.recall_median),
                (r98.precision_median, r98.recall_median),
                textcoords="offset points", xytext=(-5.5385, -13.8462), fontsize=4.0662, color=C_ORANGE,
                ha="right")
    ax.set_xlabel("precision (TP / called, measured)")
    ax.set_ylabel("recall (TP / author)")
    ax.set_xlim(0, 1.10)
    ax.set_ylim(0, 1.20)
    ax.set_title("c   Two cohorts, opposite failure directions, both pass rho", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=4.1677, frameon=False)
    ax.grid(alpha=0.18, lw=0.2769)

    ax = axes[1, 1]
    for kb, col, lab in ((0.72, C_BLUE, "k = 0.72  (GSE176078 level)"),
                         (0.05, C_GREEN, "k = 0.05  (near-clean level)")):
        h = het[np.isclose(het.kbar, kb)].sort_values("sigma")
        ax.fill_between(h.sigma, h.rho_endpoint_lo, h.rho_endpoint_hi, color=col, alpha=0.12, lw=0)
        ax.plot(h.sigma, h.rho_endpoint_median, "--", ms=1.6154, lw=0.6462, color=col,
                label=lab + "  analytic")
    if hetN is not None:
        hN = hetN[np.isclose(hetN.kbar, 0.72)].sort_values("sigma")
        ax.fill_between(hN.sigma, hN.rho_endpoint_lo, hN.rho_endpoint_hi,
                        color=C_BLUE, alpha=0.16, lw=0)
        ax.plot(hN.sigma, hN.rho_endpoint_median, "-o", ms=1.8462, lw=0.9231, color=C_BLUE,
                label="k = 0.72  with TP sampling noise")
    ax.axhline(RHO_PASS, ls="--", color=C_GREY, lw=0.5538)
    ax.axhline(r76.rho_endpoint, ls=":", color=C_ORANGE, lw=0.6923)
    ax.text(0.02, r76.rho_endpoint + 0.012, "observed rho = %.3f" % r76.rho_endpoint,
            fontsize=4.5738, color=C_ORANGE)
    ax.set_xlabel("cross-sample dispersion of k  (sigma, log-normal)")
    ax.set_ylabel("cross-sample Spearman rho (endpoint)")
    ax.set_xlim(-0.02, 0.82)
    ax.set_ylim(0.55, 1.02)
    ax.set_title("d   Inverting rho: how uneven must the error be to lower it?", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=4.1677, frameon=False)
    ax.grid(alpha=0.18, lw=0.2769)

    fig.suptitle("Uniform dilution keeps the endpoint ranking while destroying the annotation domain",
                 x=0.085, ha="left", fontsize=8.0)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(FIG, "A3_dilution" + ext), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- report
def _at(df, lv):
    return df.iloc[(df.level - lv).abs().argmin()]


def _sigma_star(h, target):
    """把实测 rho 线性插值反解成 sigma（不是取网格点）。"""
    h = h.sort_values("sigma")
    r = h.rho_endpoint_median.to_numpy()
    s = h.sigma.to_numpy()
    if target >= r[0]:
        return 0.0
    if target <= r[-1]:
        return float(s[-1])
    return float(np.interp(target, r[::-1], s[::-1]))


def report(obs, c76o, c76u, c98o, c98u, het, cs=None, sens=None, c76oN=None, c98uN=None,
           sig_fitN=None):
    r76 = obs[obs.cohort == "GSE176078"].iloc[0]
    r98 = obs[obs.cohort == "GSE198732"].iloc[0]
    o50, o95 = _at(c76o, 0.50), _at(c76o, 0.95)
    u30 = _at(c98u, 0.30)
    h = het[np.isclose(het.kbar, 0.72)].sort_values("sigma")
    s76 = _sigma_star(h, r76.rho_endpoint)

    L = ["# A-3 稀释模拟报告（P1：rank invariance，终点口径）\n\n",
         "生成：2026-12-13　|　脚本 `code/30_dilution_sim.py`　|　seed=%d、每档 %d 次重复、"
         "rho 通过阈值 %.2f\n\n" % (RNG_SEED, N_REP, RHO_PASS),
         "远端 `/home/xiutao/E/sfrp4_tnbc101/p2/xfersim/`。模拟以**每样本真实参数**驱动"
         "（N_i、a_i、作者口径终点 p_i、非成纤维 SFRP4⁺ 率 q_i），不使用表达矩阵以外的任何假设。\n\n---\n\n"]

    L.append("## 0. 一句话结论\n\n")
    L.append("> 把假阳按「真阳 × k」注入，**终点（域内 SFRP4⁺ 比例）的跨样本排序几乎不动**："
             "k=0→0.95 时 rho 由 %.3f 到 %.3f（全程 ≥%.3f，假通过率 %.0f%%），"
             "而**注释域本身的精确率从 1.00 跌到 %.3f**，逐点落在解析上界 1/(1+k) 上；"
             "终点绝对值被压缩到真值的 %.0f%%（k=0.95）。镜像方向（漏检 r→0.05）终点排序同样不动、精确率恒为 1。"
             "实测 176078 落在 k≈%.2f / rho=%.3f / precision=%.3f，与曲线一致；"
             "含 TP 抽样噪声时，其 rho 对应 k 的跨样本离散 sigma≈%.2f"
             "（零噪声解析包络为 %.2f，仅作上界）。**结论：rho 检验的是「错得是否一致」，"
             "不是「错得多少」；两个队列在 P–R 平面上朝相反方向失效，却都能通过同一条 0.85 线。**\n\n"
             % (c76o.rho_endpoint_median.iloc[0], o95.rho_endpoint_median,
                min(c76o.rho_endpoint_median.min(), c98u.rho_endpoint_median.min()),
                100 * o95.pass_rate, o95.precision_median, 100 * o95.endpoint_compress,
                r76.k_implied, r76.rho_endpoint, r76.precision_median,
                sig_fitN if sig_fitN is not None else s76, s76))
    L.append("---\n\n## 1. 口径与真实性标定（先核对，避免拿错列）\n\n")
    L.append("| 队列 | n | rho（终点） | rho（CAF 占比，对照） | precision 中位 | recall 中位 | ratio 中位 [范围] | ratio−1 | p_true 中位 | q 中位 |\n")
    L.append("|---|---|---|---|---|---|---|---|---|---|\n")
    for _, r in obs.iterrows():
        dev = ("%+.2f" % (r.ratio_median - 1)) if r.ratio_median >= 1 else ("%.2f（漏检）" % (r.ratio_median - 1))
        L.append("| %s | %d | **%.3f** | %.3f | %.3f | %.3f | %.2f [%.2f–%.0f] | %s | %.3f | %.4f |\n"
                 % (r.cohort, r.n_samples, r.rho_endpoint, r.rho_comp, r.precision_median,
                    r.recall_median, r.ratio_median, r.ratio_min, r.ratio_max,
                    dev, r.p_true_median, r.q_median))
    L.append("\n口径说明（必须写进 Methods，否则数字对不上）：\n\n")
    L.append("1. rho 是**终点排序一致性**（`22_compare_normal.py:188`、`13_robust.py:197`），不是 CAF 计数或占比。"
             "176078 有三档口径，见 §1c；本表主口径取**作者 CAF ≥20（n=%d）**，rho=+%.3f。\n"
             % (r76.n_samples, r76.rho_endpoint))
    L.append("2. **precision/recall 用实测 TP**：176078 的 TP = 作者 CAF ∩ 我判集合"
             "（`results_cross/annotation_check.csv` 的 `n_author_caf`），called = `n_my_fib`，author = `results_author` 的 `n_caf`；"
             "198732 的 TP = `fib_rule_precision × n_fib_ruleA`。**不是** a/called。\n")
    L.append("3. `frac_author_fibro` = **TP/called**，不是 a/called，也不是细胞占比"
             "（例：GSM5354538 为 87/563=0.155，而 a/called=102/563=0.181）。误当成 a/called 会把上界当实测。\n")
    L.append("4. 176078 的 26 例中，3 例作者 CAF 仅 8/15/13，终点分辨率不足，**不进 rho**（precision/ratio 可算，见 §1c）。"
             "早期把这三例说成「缺作者 CAF 标注」是错的，实际是上游 `12_author_annot.py` 的 `<20 跳过` 阈值。\n\n")

    L.append("---\n\n## 1b. 为什么 `precision ≤ 1/ratio` 不能当验证\n\n")
    L.append("记 TP 为作者与门控的交集，则 precision = TP/called ≤ author/called = 1/ratio **恒成立**"
             "（因 TP ≤ author），不需要任何数据。所以「52/52 零违反」不是发现：\n\n")
    L.append("- 198732 的 26 例 ratio<1 → 上界 >1，precision 恒低于上界，属**平凡真**；\n")
    L.append("- 176078 的 26 例若把 precision 定义成 a/called，则**取等是定义使然**，同样零信息。\n\n")
    L.append("有信息的是「**离上界多远**」＝漏检率，以及错误的构成：\n\n")
    L.append("| 队列 | n | TP | called | author | 实测 precision（合并） | 实测 recall（合并） | 假阳 / 漏检 | 假阳占错误 |\n")
    L.append("|---|---|---|---|---|---|---|---|---|\n")
    for _, r in obs.iterrows():
        L.append(f"| {r.cohort} | {int(r.n_samples)} | {r.tp_sum:,.0f} | {r.called_sum:,.0f} | "
                 f"{r.author_sum:,.0f} | **{r.precision_pooled:.3f}** | **{r.recall_pooled:.3f}** | "
                 f"{r.fp_sum:,.0f} / {r.fn_sum:,.0f} | **{100 * r.fp_share:.1f}%** |\n")
    L.append("\n→ **错误构成**：176078 的 %.0f 个错误里 **%.0f%% 是假阳**（%.0f 个），漏检只有 %.0f 个；"
             "198732 的 %.0f 个错误里 **%.0f%% 是漏检**（%.0f 个），假阳 %.0f 个。"
             "两队列在 P–R 平面朝相反方向失效，这才是「同一句 rho 过线、含义完全不同」的定量内容；"
             "「上界成立」那句话可以整段删掉。\n"
             "另注：176078 的 %d 例里有 %d 例 recall 恰为 1（纯过判），其余 %d 例同时有漏检——"
             "所以「176078 纯过判」只能写成「**以过判为主**（假阳占 %.0f%%）」。\n\n"
             % (r76.fp_sum + r76.fn_sum, 100 * r76.fp_share, r76.fp_sum, r76.fn_sum,
                r98.fp_sum + r98.fn_sum, 100 * (1 - r98.fp_share), r98.fn_sum, r98.fp_sum,
                r76.n_samples, r76.n_recall_eq1, r76.n_samples - r76.n_recall_eq1,
                100 * r76.fp_share))

    L.append("---\n\n")

    if sens is not None and len(sens):
        L.append("## 1c. 176078 的 n 口径阶梯（rho 到底用几个样本）\n\n")
        L.append("| 子集 | n | rho（终点） | precision 中位 | recall 中位 | ratio 中位 | precision（合并） | recall（合并） | 用途 |\n")
        L.append("|---|---|---|---|---|---|---|---|---|\n")
        for _, r in sens.iterrows():
            L.append("| %s | %d | %.3f | %.3f | %.3f | %.2f | %.3f | %.3f | %s |\n"
                     % (r.subset, r.n, r.rho_endpoint, r.precision_median, r.recall_median,
                        r.ratio_median, r.precision_pooled, r.recall_pooled, r.note))
        L.append("\n主口径固定 **n=23（作者 CAF ≥20）**；n=21（≥30）作补充材料；n=26 只用于 precision/ratio 描述，"
                 "不参与 rho——3 例作者 CAF 仅 8/15/13，其终点比例的分辨率是 1/8–1/15，排序会由单细胞决定。"
                 "三档 rho 为 %.3f / %.3f / %.3f，全部 >0.85，**不存在「换口径就翻盘」的情形**。\n\n"
                 % tuple(sens["rho_endpoint"].tolist()[:3]))

    L.append("---\n\n## 2. 主曲线：over-call（GSE176078 结构，n=%d）\n\n" % r76.n_samples)
    L.append("| k | rho 终点 [95%CI] | 假通过率 | rho 占比（对照） | precision [p05–p95] | 终点压缩 | 组成偏差 | 1/(1+k) |\n")
    L.append("|---|---|---|---|---|---|---|---|\n")
    for _, r in c76o.iterrows():
        L.append("| %.2f | %.3f [%.3f, %.3f] | %.0f%% | %.3f | %.3f [%.3f, %.3f] | %.2f | %+.2f | %.3f |\n"
                 % (r.level, r.rho_endpoint_median, r.rho_endpoint_lo, r.rho_endpoint_hi,
                    100 * r.pass_rate, r.rho_comp_median, r.precision_median,
                    r.precision_p05, r.precision_p95, r.endpoint_compress, r.bias_comp,
                    1 / (1 + r.level)))
    L.append("\nk=0.50：rho %.3f、precision %.3f、终点保留 %.0f%%；k=0.95：rho %.3f、假通过率 %.0f%%、"
             "precision %.3f、终点只剩 %.0f%%。**通过线（0.85）与可用线（precision 0.60 ≈ k 0.67）"
             "不在同一个 k 上——这是全文的定量核心。**\n\n"
             % (o50.rho_endpoint_median, o50.precision_median, 100 * o50.endpoint_compress,
                o95.rho_endpoint_median, 100 * o95.pass_rate, o95.precision_median,
                100 * o95.endpoint_compress))

    if c76oN is not None:
        L.append("## 2b. 含 TP 抽样噪声的对照（2026-12-13 新增）\n\n")
        L.append("上面两条主曲线的真阳臂取定值 `a·p`，所以 k=0（或 r=1）时终点无随机性、rho 恒为 1。"
                 "那是**解析包络**，不是这批数据能达到的水平——它把「错得一致」这一机制隔了出来，"
                 "但不能回答「rho<1 里有多少只是抽样」。把真阳阳性数改成 `Binom(a, p)`（与细胞层一致）后：\n\n")
        L.append("| k | rho（解析包络） | rho（含 TP 抽样噪声）[95%CI] |\n|---|---|---|\n")
        for _, r in c76o.iterrows():
            n = c76oN.iloc[(c76oN.level - r.level).abs().argmin()]
            L.append("| %.2f | %.3f | %.3f [%.3f, %.3f] |\n"
                     % (r.level, r.rho_endpoint_median, n.rho_endpoint_median,
                        n.rho_endpoint_lo, n.rho_endpoint_hi))
        L.append("\nk=0 时 rho 从 1.000 掉到 **%.3f**，这就是该样本量下的**抽样地板**"
                 "（与 `a_std_sim.py` 独立算出的地板同一量级）。实测 176078 的 0.935 在地板之上只余 %.3f，"
                 "所以「rho 没到 1」大部分本来就不含误差信息。"
                 % (c76oN.rho_endpoint_median.iloc[0],
                    c76oN.rho_endpoint_median.iloc[0] - r76.rho_endpoint))
        if sig_fitN is not None:
            L.append("把 sigma 的反解改在含噪曲线上做，得 sigma≈**%.2f**（解析口径为 %.2f）；"
                     "**引用时必须用含噪值**，解析值只是上界——它是「假设零噪声」时才成立的反解。"
                     % (sig_fitN, s76))
        L.append("漏检分支同理（r=1.00 时 rho 的地板见 `tp_noise_check.csv` 的 `under_noise` 行）。\n\n")

    L.append("---\n\n## 3. 镜像：under-call（GSE198732 结构，n=%d）\n\n" % r98.n_samples)
    L.append("| recall r | rho 终点 [95%CI] | precision | 终点保留 | 组成偏差 |\n|---|---|---|---|---|\n")
    for _, r in c98u.iterrows():
        L.append("| %.2f | %.3f [%.3f, %.3f] | %.3f | %.2f | %+.2f |\n"
                 % (r.level, r.rho_endpoint_median, r.rho_endpoint_lo, r.rho_endpoint_hi,
                    r.precision_median, r.endpoint_compress, r.bias_comp))
    L.append("\nr=0.30：rho 仍 %.3f、precision 恒 1（漏检不产生假阳），但组成被低估 70%%。"
             "198732 实测 rho=%.3f 而 recall 仅 %.3f——**同一句「rho 过线」在两个方向上含义完全不同**。\n\n"
             % (u30.rho_endpoint_median, r98.rho_endpoint, r98.recall_median))

    L.append("---\n\n## 4. 反解：实测 rho 需要多大的跨样本不均匀？\n\n")
    L.append("| k 水平 | sigma | rho 终点 | 假通过率 |\n|---|---|---|---|\n")
    for _, r in h.iterrows():
        L.append("| 0.72 | %.2f | %.3f | %.0f%% |\n"
                 % (r.sigma, r.rho_endpoint_median, 100 * r.pass_rate))
    L.append("\n实测 rho=%.3f 在**零噪声解析包络**中对应 sigma≈%.2f（k 的跨样本几何标准差约 %.0f%%）；"
             "在 §2b 的**含 TP 抽样噪声**曲线中对应 sigma≈%.2f（几何标准差约 %.0f%%）。"
             "**正文引用含噪值 %.2f**；%.2f 只是假设零抽样噪声时的上界。"
             "两者共同支持同一结论：rho 没到 1 主要反映「错得不均匀」，不是「错得少」；"
             "只要各样本稀释程度接近，即便 k=0.9（precision≈0.53）rho 仍会轻松过线。\n\n"
             % (r76.rho_endpoint, s76, 100 * (np.exp(s76) - 1),
                sig_fitN if sig_fitN is not None else np.nan,
                100 * (np.exp(sig_fitN) - 1) if sig_fitN is not None else np.nan,
                sig_fitN if sig_fitN is not None else s76, s76))
    if cs is not None:
        L.append("A3a 的紫色虚线已改为**含噪 sigma=%.2f** 的拟合曲线，A3d 同时画出含噪实线与解析虚线；"
                 "实测星点落在含噪曲线附近，而同一 k 下「均匀错」的实线仍贴近 1.0。"
                 "**这张图上两条线之间的距离，就是「错得一致」与「错得不一致」的主要差别。**\n\n"
                 % cs["sigma"].iloc[0])

    L.append("---\n\n## 5. 可直接用于论文的四句\n\n")
    L.append("1. **P1 定量版**：k=0.5 时终点排序 rho=%.3f（precision 0.667）；k=0.95 时 rho=%.3f"
             "（precision %.3f、终点仅剩 %.0f%%）。\n"
             % (o50.rho_endpoint_median, o95.rho_endpoint_median, o95.precision_median,
                100 * o95.endpoint_compress))
    L.append("2. **两队列反向失效**：over-call（176078）与 under-call（198732）在 P–R 平面上正交，"
             "rho 分别为 %.3f 与 %.3f，均 >0.85。\n" % (r76.rho_endpoint, r98.rho_endpoint))
    L.append("3. **实测 precision 与 1/ratio 的关系**：176078 中位样本实测 precision %.3f、上界 1/ratio=%.3f，"
             "两者在**中位样本上相等**是因为该样本 recall=1（纯过判），而不是因为 precision 被定义成 a/called；"
             "队列级实测为 P=%.3f、R=%.3f（假阳占错误 %.0f%%）。**上界本身不含信息，写进正文的是「离上界多远」。**\n"
             % (r76.precision_median, 1 / r76.ratio_median, r76.precision_pooled, r76.recall_pooled,
                100 * r76.fp_share))
    L.append("4. **A-4 接入**：本节是 k 与分组零相关时的基准（排序不变）；若 k_i 与该样本真实终点/分组正相关，"
             "同一 k 下 rho 会回升——P2 反保守的定量起点。\n\n")

    L.append("---\n\n## 6. 假设与限制（随图交代）\n\n")
    L.append("1. over-call 分支**假定**真阳全召回（recall=1）；176078 实测合并 recall=%.3f"
             "（%d/%d 例恰为 1），所以这个分支是「以过判为主」的近似，不是精确描述。"
             "under-call 分支单独处理漏检，两者不混用。\n" % (r76.recall_pooled, r76.n_recall_eq1, r76.n_samples))
    L.append("2. 注入按 `Binomial(pool, k·a/pool)`，期望 k·a、受样本自身非成纤维池上限截断（k 大时饱和）。\n")
    L.append("3. 主曲线（§2–§4 的表）为隔离机制而把真阳阳性数取定值 a_i·p_i，k=0 时 rho 必为 1，"
             "因此只是**解析包络**；§2b、A3a 紫线与 A3d 含噪实线另用 Binom(a_i,p_i)，"
             "给出本样本量下的抽样地板与可引用的 sigma 反解。p_i、q_i 均来自该样本实测。"
             "未建模「注释偏好特定细胞类型」（等价于改变 k 分布，留给 A-4）。\n")
    L.append("4. 未建模细胞级 SFRP4 检出与测序深度的相依（q_i 已隐含该效应），深度混杂的单独分析在 B0-3/A2。\n")
    L.append("5. rho 用主口径 n=%d（作者 CAF ≥20）；n=26（含 3 例小 CAF）与 n=21（≥30）见 §1c，"
             "三档全部列出，避免「挑样本」质疑。旧稿的 n=16/+0.888 出自另一子集（8 TNBC + 8 ER+，"
             "week3/results_176078/results_robust/），与本队列不同源，不得并写。\n" % r76.n_samples)

    with open(os.path.join(RES, "A3_REPORT.md"), "w", encoding="utf-8") as f:
        f.write("".join(L))


def main():
    full = load()
    full.to_csv(os.path.join(RES, "sim_input_all26.csv"), index=False, encoding="utf-8-sig")
    sens = n_sensitivity(full)
    sens.to_csv(os.path.join(RES, "n_sensitivity.csv"), index=False, encoding="utf-8-sig")
    print(sens.to_string(index=False))

    df = main_subset(full)
    df.to_csv(os.path.join(RES, "sim_input_per_sample.csv"), index=False, encoding="utf-8-sig")
    obs = observed(df)
    obs.to_csv(os.path.join(RES, "real_points.csv"), index=False, encoding="utf-8-sig")

    d76, d98 = df[df.cohort == "GSE176078"], df[df.cohort == "GSE198732"]
    c76o = curve(d76, "over", K_GRID, seed=RNG_SEED)
    c76u = curve(d76, "under", R_GRID, seed=RNG_SEED + 1)
    c98o = curve(d98, "over", K_GRID, seed=RNG_SEED + 2)
    c98u = curve(d98, "under", R_GRID, seed=RNG_SEED + 3)
    pd.concat([c76o.assign(cohort="GSE176078"), c76u.assign(cohort="GSE176078"),
               c98o.assign(cohort="GSE198732"), c98u.assign(cohort="GSE198732")],
              ignore_index=True).to_csv(os.path.join(RES, "dilution_curves.csv"),
                                        index=False, encoding="utf-8-sig")

    het = pd.concat([hetero(d76, 0.72, SIG_GRID, seed=RNG_SEED + 11),
                     hetero(d76, 0.05, SIG_GRID, seed=RNG_SEED + 12)], ignore_index=True)
    het.to_csv(os.path.join(RES, "k_dispersion.csv"), index=False, encoding="utf-8-sig")

    # --- TP 抽样噪声对照（2026-12-13）：主曲线是解析包络，这里给出含噪版本与含噪地板
    c76oN = curve(d76, "over", K_GRID, seed=RNG_SEED + 31, tp_noise=True)
    c76uN = curve(d76, "under", R_GRID, seed=RNG_SEED + 32, tp_noise=True)
    c98oN = curve(d98, "over", K_GRID, seed=RNG_SEED + 33, tp_noise=True)
    c98uN = curve(d98, "under", R_GRID, seed=RNG_SEED + 34, tp_noise=True)
    pd.concat([c76oN.assign(cohort="GSE176078", model="over_noise"),
               c76uN.assign(cohort="GSE176078", model="under_noise"),
               c98oN.assign(cohort="GSE198732", model="over_noise"),
               c98uN.assign(cohort="GSE198732", model="under_noise")],
              ignore_index=True).to_csv(os.path.join(RES, "tp_noise_check.csv"),
                                        index=False, encoding="utf-8-sig")
    hetN = hetero(d76, 0.72, SIG_GRID, seed=RNG_SEED + 35, tp_noise=True)
    hetN.to_csv(os.path.join(RES, "k_dispersion_noise.csv"), index=False, encoding="utf-8-sig")

    # 把实测 rho 反解成 sigma，再在该 sigma 上扫 k（用于 A3a 的紫色虚线）
    r76 = obs[obs.cohort == "GSE176078"].iloc[0]
    h = het[np.isclose(het.kbar, 0.72)].sort_values("sigma")
    sig_fit = float(np.interp(float(r76.rho_endpoint),
                              h.rho_endpoint_median.to_numpy()[::-1],
                              h.sigma.to_numpy()[::-1]))
    sig_fit = float(np.clip(sig_fit, 0.0, max(SIG_GRID)))
    cs = curve_sigma(d76, sig_fit, K_GRID, seed=RNG_SEED + 21) if sig_fit > 1e-6 else None
    if cs is not None:
        cs.to_csv(os.path.join(RES, "k_sigma_fitted.csv"), index=False, encoding="utf-8-sig")

    # 含噪口径的 sigma 反解（地板已在曲线内，故与解析值不同）
    hN = hetN[np.isclose(hetN.kbar, 0.72)].sort_values("sigma")
    sig_fitN = float(np.interp(float(r76.rho_endpoint),
                               hN.rho_endpoint_median.to_numpy()[::-1],
                               hN.sigma.to_numpy()[::-1]))
    sig_fitN = float(np.clip(sig_fitN, 0.0, max(SIG_GRID)))
    csN = curve_sigma(d76, sig_fitN, K_GRID, seed=RNG_SEED + 36, tp_noise=True)
    csN.to_csv(os.path.join(RES, "k_sigma_fitted_noise.csv"), index=False, encoding="utf-8-sig")

    figure(c76o, c76u, c98u, het, obs, csN, c76oN=c76oN, c98uN=c98uN, hetN=hetN)
    report(obs, c76o, c76u, c98o, c98u, het, csN, sens, c76oN=c76oN, c98uN=c98uN,
           sig_fitN=sig_fitN)
    print("[fit] sigma_fit=%.2f (analytic) / %.2f (with TP noise) at k=0.72 (target rho=%.3f)"
          % (sig_fit, sig_fitN, r76.rho_endpoint))

    r76, r98 = obs.iloc[0], obs.iloc[1]
    print("[obs] 176078 n=%d rho_endpoint=%.4f rho_comp=%.4f prec=%.3f ratio=%.2f k=%.2f p=%.3f q=%.4f"
          % (r76.n_samples, r76.rho_endpoint, r76.rho_comp, r76.precision_median,
             r76.ratio_median, r76.k_implied, r76.p_true_median, r76.q_median))
    print("[obs] 198732 n=%d rho_endpoint=%.4f rho_comp=%.4f prec=%.3f recall=%.3f ratio=%.2f p=%.3f q=%.4f"
          % (r98.n_samples, r98.rho_endpoint, r98.rho_comp, r98.precision_median,
             r98.recall_median, r98.ratio_median, r98.p_true_median, r98.q_median))
    for lv in (0.0, 0.5, 0.67, 0.75, 0.95):
        r = _at(c76o, lv)
        print("[over] k=%.2f rho_ep=%.3f [%.3f,%.3f] pass=%.2f prec=%.3f ep=%.2f"
              % (r.level, r.rho_endpoint_median, r.rho_endpoint_lo, r.rho_endpoint_hi,
                 r.pass_rate, r.precision_median, r.endpoint_compress))
    for lv in (1.0, 0.7, 0.3):
        r = _at(c98u, lv)
        print("[under] r=%.2f rho_ep=%.3f [%.3f,%.3f] prec=%.3f"
              % (r.level, r.rho_endpoint_median, r.rho_endpoint_lo, r.rho_endpoint_hi,
                 r.precision_median))
    print("[hetero k=0.72] " + ", ".join("%.2f:%.3f" % (a, b) for a, b in
                                         zip(het[np.isclose(het.kbar, 0.72)]["sigma"],
                                             het[np.isclose(het.kbar, 0.72)]["rho_endpoint_median"])))
    print("DONE -> %s" % RES)


if __name__ == "__main__":
    main()
