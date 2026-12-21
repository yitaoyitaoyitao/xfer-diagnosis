#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Paper A · A2（rho–precision 散点，重建于实测 TP 口径）

为什么重做
----------
旧版把 176078 的 precision 写成 a/called（= 1/ratio 上界），与横轴同源，
「precision 崩塌」会变成循环论证。本脚本一律用**实测 TP**：
  TP = 作者注释 ∩ 我的门控（176078 取 results_cross/annotation_check.csv 的 n_author_caf；
        198732 取 fib_rule_precision × n_fib_ruleA；CZI 取 ann_precision × n_fib_ruleA）

两张图
------
a  队列级：x = precision，y = rho。模拟曲线为背景（同一错误量下 rho 几乎不动），
   三个实测队列点落在「低 precision / 高 rho」区 → rho 看不见 precision。
b  逐样本：x = ratio（对数），y = precision。虚线为 1/ratio 上界；离虚线的垂直距离是到界的差距：
   ratio<1 时为 1 − precision（即 FP/called），ratio>1 时为 FN/called；不是 1 − recall。
   176078 贴线（recall≈1，纯过假阳），198732 位于 parity 以下（漏检为主），CZI 居中。

阈值计数统一由 a_stats.prec_cut_text 生成（`<0.6 = 16 / <=0.6 = 17`），
与 A1 面板 c 共用同一函数，避免两图各数一遍（详见 a_stats.py 文件头）。

运行（远端）
-----------
/home/xiutao/E/venvs/p2traj/bin/python 32_figA2.py
输出：results/dilution/A2_points.csv、figures/A2_rho_precision.png/.pdf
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
_S = 6.0 / 13.2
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

import a_stats

# 复核/重跑可用环境变量 XFERSIM_ROOT 指定输出根目录；未设置时保持原硬编码路径（论文冻结口径）
ROOT = os.environ.get("XFERSIM_ROOT", "/home/xiutao/E/sfrp4_tnbc101/p2/xfersim")
RES = os.path.join(ROOT, "results", "dilution")
FIG = os.path.join(ROOT, "figures")

DIL = os.path.join(RES, "dilution_curves.csv")
REAL = os.path.join(RES, "real_points.csv")
SAMP = os.path.join(RES, "sim_input_all26.csv")
# 复核用：上游只读输入根目录（可选）。设置后从本地重算的上游表读取；未设置保持原硬编码路径
_INE = os.environ.get("XFERSIM_INPUTS")
CZI = (os.path.join(_INE, "tnbc101/results_tnbc101/per_donor_metrics.csv") if _INE
       else "/home/xiutao/E/sfrp4_tnbc101/results_tnbc101/per_donor_metrics.csv")

RHO_PASS, PREC_OK = a_stats.RHO_PASS, a_stats.PREC_CUT
C_RED, C_BLUE, C_GREY = "#b03a2e", "#2f6db5", "#8a8f98"
C_ORANGE, C_GREEN, C_PURPLE = "#d9822b", "#3f8f5b", "#7a4fa3"


def czi_points():
    """CZI_TNBC101：29 位供者，门控 vs 作者。字段已含 ann_precision / ann_recall。"""
    if not os.path.exists(CZI):
        return None
    d = pd.read_csv(CZI)
    d = d[pd.to_numeric(d["n_fib_ruleA"], errors="coerce").gt(0)].copy()
    for c in ("n_fib_ruleA", "n_fib_author", "ann_precision", "ann_recall",
              "sfrp4_frac1_ruleA", "sfrp4_frac1_auth"):
        d[c] = pd.to_numeric(d[c], errors="coerce")
    d = d.dropna(subset=["ann_precision", "ann_recall", "n_fib_author"])
    tp = d["ann_precision"] * d["n_fib_ruleA"]
    rho = spearmanr(d["sfrp4_frac1_ruleA"], d["sfrp4_frac1_auth"]).correlation
    summ = {
        "cohort": "CZI_TNBC101", "n": len(d), "n_unit": "donors",
        "rho_endpoint": rho,
        "precision_median": d["ann_precision"].median(),
        "recall_median": d["ann_recall"].median(),
        "ratio_median": (d["n_fib_ruleA"] / d["n_fib_author"]).median(),
        "precision_pooled": tp.sum() / d["n_fib_ruleA"].sum(),
        "recall_pooled": tp.sum() / d["n_fib_author"].sum(),
    }
    per = pd.DataFrame({
        "cohort": "CZI_TNBC101",
        "ratio": d["n_fib_ruleA"] / d["n_fib_author"],
        "precision": d["ann_precision"],
        "recall": d["ann_recall"],
    })
    return summ, per


def main():
    c = pd.read_csv(DIL)
    real = pd.read_csv(REAL)
    samp = pd.read_csv(SAMP)

    over = c[(c.cohort == "GSE176078") & (c.model == "over")].sort_values("level")
    under = c[(c.cohort == "GSE198732") & (c.model == "under")].sort_values("level")

    czi = czi_points()
    rows = []
    for _, r in real.iterrows():
        rows.append({"cohort": r.cohort, "n": int(r.n_samples), "n_unit": "samples",
                     "rho_endpoint": r.rho_endpoint,
                     "precision_median": r.precision_median, "recall_median": r.recall_median,
                     "ratio_median": r.ratio_median,
                     "precision_pooled": r.precision_pooled, "recall_pooled": r.recall_pooled})
    if czi is not None:
        rows.append(czi[0])
    pts = pd.DataFrame(rows)
    pts.to_csv(os.path.join(RES, "A2_points.csv"), index=False, encoding="utf-8-sig")
    print(pts.to_string(index=False))

    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.5))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.870, bottom=0.115, wspace=0.22)

    # ---------------------------------------------------------------- a
    ax = axes[0]
    ax.plot(over.precision_median, over.rho_endpoint_median, "-", color=C_BLUE, lw=0.9091,
            label="simulated over-calling (k: 0 -> 0.95)")
    for _, r in under.iterrows():
        ax.plot(r.precision_median, r.rho_endpoint_median, "s", color=C_GREEN, ms=2.7273,
                label="simulated under-calling (r: 1 -> 0.05)" if r.level == 1.0 else None)
    ax.plot(under.precision_median, under.rho_endpoint_median, ":", color=C_GREEN, lw=0.9091)

    ax.axvspan(0, PREC_OK, color=C_RED, alpha=0.055, lw=0)
    ax.axhline(RHO_PASS, ls="--", color=C_GREY, lw=0.5455)
    ax.axvline(PREC_OK, ls="--", color=C_RED, lw=0.5455)
    ax.text(0.015, RHO_PASS + 0.008, "working line  rho = 0.85", fontsize=4.3682, color=C_GREY)
    ax.text(PREC_OK + 0.008, 1.012, "precision line  P = 0.60", fontsize=4.2682, color=C_RED,
            va="bottom", ha="left")
    ax.text(0.03, 0.775, "rho passes,\nprecision fails", fontsize=4.6727, color=C_RED, va="bottom")

    style = {"GSE176078": (C_ORANGE, "*", 7.7273), "GSE198732": (C_GREEN, "D", 4.5455),
             "CZI_TNBC101": (C_PURPLE, "o", 4.5455)}
    for _, r in pts.iterrows():
        col, mk, ms = style[r.cohort]
        ax.plot(r.precision_median, r.rho_endpoint, mk, ms=ms, color=col, zorder=6,
                label="%s  n=%d %s" % (r.cohort, int(r.n), r.n_unit))
        ax.plot(r.precision_pooled, r.rho_endpoint, mk, ms=ms * 0.72, mfc="none", mec=col,
                mew=0.6364, zorder=5)
    # v26: numeric labels moved from the crowded point cluster to the empty
    # lower-left corner (3 colour-matched blocks, same text, min tier 6.4*0.5)
    for k, (_, r) in enumerate(pts.iterrows()):
        ax.text(0.015, 0.298 - k * 0.092,
                "%s\nmedian P %.2f / pooled P %.2f\nrho %.3f"
                % (r.cohort, r.precision_median, r.precision_pooled, r.rho_endpoint),
                transform=ax.transAxes, va="top", ha="left", fontsize=3.25,
                color=style[r.cohort][0], linespacing=1.15)
    ax.set_xlabel("precision (TP / called, measured)")
    ax.set_ylabel("cross-sample Spearman rho (endpoint)")
    ax.set_xlim(0, 1.03)
    ax.set_ylim(0.60, 1.035)
    ax.set_title("a   rho is flat across a 0.58 -> 0.95 median precision range", loc="left", fontsize=6.0)
    ax.legend(loc="lower right", fontsize=4.0636, frameon=False, ncol=1)
    ax.grid(alpha=0.18, lw=0.2727)
    ax.text(0.015, 0.975, "filled = median over samples,  hollow = pooled",
            transform=ax.transAxes, va="top", fontsize=3.8591, color="#666666")

    # ---------------------------------------------------------------- b
    ax = axes[1]
    rr = np.linspace(0.28, 90.0, 500)
    ax.plot(rr, np.minimum(1.0, 1 / rr), ":", color=C_GREY, lw=0.7727,
            label="upper bound  precision = 1/ratio")
    ax.axhline(PREC_OK, ls="--", color=C_RED, lw=0.5)
    ax.axhline(1.0, ls="-", color="#cccccc", lw=0.4091)

    colors = {"GSE176078": C_ORANGE, "GSE198732": C_GREEN, "CZI_TNBC101": C_PURPLE}
    markers = {"GSE176078": "o", "GSE198732": "s", "CZI_TNBC101": "^"}
    for coh, g in samp.groupby("cohort"):
        if coh == "GSE176078":
            keep = g.a >= 20
            ax.scatter(g.ratio[keep], g.precision[keep], s=7.0248, color=colors[coh],
                       marker=markers[coh], alpha=0.75, edgecolor="white", linewidth=0.2273,
                       label="%s (n=%d; open = %d below 20 author CAF)"
                       % (coh, len(g), int((~keep).sum())))
            ax.scatter(g.ratio[~keep], g.precision[~keep], s=8.2645, facecolor="none",
                       edgecolor=colors[coh], marker=markers[coh], linewidth=0.5909, zorder=5)
        else:
            ax.scatter(g.ratio, g.precision, s=7.0248, color=colors[coh], marker=markers[coh],
                       alpha=0.75, edgecolor="white", linewidth=0.2273,
                       label="%s (n=%d)" % (coh, len(g)))
    if czi is not None and len(czi[1]):
        g = czi[1]
        ax.scatter(g.ratio, g.precision, s=7.8512, color=C_PURPLE, marker="^", alpha=0.55,
                   edgecolor="white", linewidth=0.2273, label="CZI_TNBC101 (n=%d donors)" % len(g))

    n76 = samp[samp.cohort == "GSE176078"]
    fp = (n76.called - n76.tp).sum()
    fn = (n76.a - n76.tp).sum()
    ax.annotate("GSE176078, all %d sequenced samples:\n"
                "%s\n"
                "pooled P %.3f / R %.3f\n"
                "FP = %.0f%% of errors; %d/%d have R<1"
                % (len(n76), a_stats.prec_cut_text(n76.precision),
                   n76.tp.sum() / n76.called.sum(), n76.tp.sum() / n76.a.sum(),
                   100 * fp / (fp + fn), int((n76.recall < 1 - 1e-9).sum()), len(n76)),
                (2.6, 0.63), fontsize=3.25, color=C_ORANGE, ha="left", va="bottom")
    n98 = samp[samp.cohort == "GSE198732"]
    ax.annotate("GSE198732: median recall %.2f\n(below parity: gap to the bound = 1 - precision, FP/called)"
                % n98.recall.median(),
                (1.45, 0.91), fontsize=3.8591, color=C_GREEN, ha="left")
    ax.set_xscale("log")
    ax.set_xlabel("ratio  =  called / author  (log scale)")
    ax.set_ylabel("precision (TP / called, measured)")
    ax.set_xlim(0.28, 110)
    ax.set_ylim(0, 1.08)
    ax.set_title("b   Which side of the bound each cohort sits on", loc="left", fontsize=6.0)
    ax.legend(loc="lower left", fontsize=3.9636, frameon=False)
    ax.grid(alpha=0.18, lw=0.2727, which="both")

    fig.suptitle("Rank concordance survives the annotation failure it cannot see",
                 x=0.065, ha="left", fontsize=8.0)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(FIG, "A2_rho_precision" + ext), dpi=300)
    plt.close(fig)
    print("DONE ->", FIG)


if __name__ == "__main__":
    main()
