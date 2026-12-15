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
b  逐样本：x = ratio（对数），y = precision。虚线为 1/ratio 上界；离虚线的垂直距离 = 漏检率。
   176078 贴线（recall≈1，纯过假阳），198732 远离右下方（漏检为主），CZI 居中。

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
    """CZI/ARTEMIS：29 位供者，门控 vs 作者。字段已含 ann_precision / ann_recall。"""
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
        "cohort": "CZI/ARTEMIS", "n": len(d), "n_unit": "donors",
        "rho_endpoint": rho,
        "precision_median": d["ann_precision"].median(),
        "recall_median": d["ann_recall"].median(),
        "ratio_median": (d["n_fib_ruleA"] / d["n_fib_author"]).median(),
        "precision_pooled": tp.sum() / d["n_fib_ruleA"].sum(),
        "recall_pooled": tp.sum() / d["n_fib_author"].sum(),
    }
    per = pd.DataFrame({
        "cohort": "CZI/ARTEMIS",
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

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 5.6))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.885, bottom=0.115, wspace=0.22)

    # ---------------------------------------------------------------- a
    ax = axes[0]
    ax.plot(over.precision_median, over.rho_endpoint_median, "-", color=C_BLUE, lw=2.0,
            label="simulated over-calling (k: 0 -> 0.95)")
    for _, r in under.iterrows():
        ax.plot(r.precision_median, r.rho_endpoint_median, "s", color=C_GREEN, ms=6,
                label="simulated under-calling (r: 1 -> 0.05)" if r.level == 1.0 else None)
    ax.plot(under.precision_median, under.rho_endpoint_median, ":", color=C_GREEN, lw=2.0)

    ax.axvspan(0, PREC_OK, color=C_RED, alpha=0.055, lw=0)
    ax.axhline(RHO_PASS, ls="--", color=C_GREY, lw=1.2)
    ax.axvline(PREC_OK, ls="--", color=C_RED, lw=1.2)
    ax.text(0.015, RHO_PASS + 0.008, "conventional pass line  rho = 0.85", fontsize=8.6, color=C_GREY)
    ax.text(PREC_OK + 0.008, 1.012, "P = 0.60", fontsize=8.4, color=C_RED,
            va="bottom", ha="left")
    ax.text(0.03, 0.775, "rho passes,\nprecision fails", fontsize=9.2, color=C_RED, va="bottom")

    style = {"GSE176078": (C_ORANGE, "*", 17), "GSE198732": (C_GREEN, "D", 10),
             "CZI/ARTEMIS": (C_PURPLE, "o", 10)}
    off = {"GSE176078": ((-10, 6), "right"), "GSE198732": ((-8, -24), "right"),
           "CZI/ARTEMIS": ((2, 13), "center")}
    for _, r in pts.iterrows():
        col, mk, ms = style[r.cohort]
        ax.plot(r.precision_median, r.rho_endpoint, mk, ms=ms, color=col, zorder=6,
                label="%s  n=%d %s" % (r.cohort, int(r.n), r.n_unit))
        ax.plot(r.precision_pooled, r.rho_endpoint, mk, ms=ms * 0.72, mfc="none", mec=col,
                mew=1.4, zorder=5)
        xy, ha = off[r.cohort]
        ax.annotate("%s\nP %.2f / rho %.3f" % (r.cohort, r.precision_median, r.rho_endpoint),
                    (r.precision_median, r.rho_endpoint), textcoords="offset points",
                    xytext=xy, fontsize=8.0, color=col, ha=ha)
    ax.set_xlabel("precision (TP / called, measured)")
    ax.set_ylabel("cross-sample Spearman rho (endpoint)")
    ax.set_xlim(0, 1.03)
    ax.set_ylim(0.60, 1.035)
    ax.set_title("a   rho is flat across a 0.58 -> 0.95 precision range", loc="left", fontsize=11)
    ax.legend(loc="lower right", fontsize=8.0, frameon=False, ncol=1)
    ax.grid(alpha=0.18, lw=0.6)
    ax.text(0.015, 0.975, "filled = median sample,  hollow = pooled",
            transform=ax.transAxes, va="top", fontsize=7.6, color="#666666")
    ax.text(0.015, 0.30, "176078: n=23 here (rho needs author CAF>=20);\n"
            "panel b draws all 26, open = 3 below 20 CAF",
            transform=ax.transAxes, va="top", fontsize=7.2, color="#777777")

    # ---------------------------------------------------------------- b
    ax = axes[1]
    rr = np.linspace(0.28, 90.0, 500)
    ax.plot(rr, np.minimum(1.0, 1 / rr), ":", color=C_GREY, lw=1.7,
            label="upper bound  precision = 1/ratio")
    ax.axhline(PREC_OK, ls="--", color=C_RED, lw=1.1)
    ax.axhline(1.0, ls="-", color="#cccccc", lw=0.9)

    colors = {"GSE176078": C_ORANGE, "GSE198732": C_GREEN, "CZI/ARTEMIS": C_PURPLE}
    markers = {"GSE176078": "o", "GSE198732": "s", "CZI/ARTEMIS": "^"}
    for coh, g in samp.groupby("cohort"):
        if coh == "GSE176078":
            keep = g.a >= 20
            ax.scatter(g.ratio[keep], g.precision[keep], s=34, color=colors[coh],
                       marker=markers[coh], alpha=0.75, edgecolor="white", linewidth=0.5,
                       label="%s (n=%d; open = %d below 20 author CAF)"
                       % (coh, int(keep.sum()), int((~keep).sum())))
            ax.scatter(g.ratio[~keep], g.precision[~keep], s=40, facecolor="none",
                       edgecolor=colors[coh], marker=markers[coh], linewidth=1.3, zorder=5)
        else:
            ax.scatter(g.ratio, g.precision, s=34, color=colors[coh], marker=markers[coh],
                       alpha=0.75, edgecolor="white", linewidth=0.5,
                       label="%s (n=%d)" % (coh, len(g)))
    if czi is not None and len(czi[1]):
        g = czi[1]
        ax.scatter(g.ratio, g.precision, s=38, color=C_PURPLE, marker="^", alpha=0.55,
                   edgecolor="white", linewidth=0.5, label="CZI/ARTEMIS (n=%d donors)" % len(g))

    n76 = samp[samp.cohort == "GSE176078"]
    fp = (n76.called - n76.tp).sum()
    fn = (n76.a - n76.tp).sum()
    ax.annotate("GSE176078, all %d sequenced samples://n"
                "%s\n"
                "pooled P %.3f / R %.3f\n"
                "FP = %.0f%% of errors; %d/%d have R<1"
                % (len(n76), a_stats.prec_cut_text(n76.precision),
                   n76.tp.sum() / n76.called.sum(), n76.tp.sum() / n76.a.sum(),
                   100 * fp / (fp + fn), int((n76.recall < 1 - 1e-9).sum()), len(n76)),
                (2.6, 0.63), fontsize=6.4, color=C_ORANGE, ha="left", va="bottom")
    n98 = samp[samp.cohort == "GSE198732"]
    ax.annotate("GSE198732: recall %.2f\n(vertical gap to the bound = missed cells)"
                % n98.recall.median(),
                (1.45, 0.91), fontsize=8.2, color=C_GREEN, ha="left")
    ax.set_xscale("log")
    ax.set_xlabel("ratio  =  called / author  (log scale)")
    ax.set_ylabel("precision (TP / called, measured)")
    ax.set_xlim(0.28, 110)
    ax.set_ylim(0, 1.08)
    ax.set_title("b   Which side of the bound each cohort sits on", loc="left", fontsize=11)
    ax.legend(loc="lower center", fontsize=7.8, frameon=False)
    ax.grid(alpha=0.18, lw=0.6, which="both")

    fig.suptitle("A2   Rank concordance survives the annotation failure it cannot see",
                 x=0.065, ha="left", fontsize=12.5)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(FIG, "A2_rho_precision" + ext), dpi=320)
    plt.close(fig)
    print("DONE ->", FIG)


if __name__ == "__main__":
    main()
