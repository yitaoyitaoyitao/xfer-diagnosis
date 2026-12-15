#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · 图 6（A6）决策流程：只能排除，不能证明

这张图画的是 `A_REPORTING_STANDARD.md` §2–§4 的四支决策（D1–D4）与三条上界（B1/B2/B3′），
不是新分析。所有阈值与读数都从产物读，不手写。

四个面板
--------
a  流程图本身：先问「有没有逐细胞标签 / 参考计数 / 表达矩阵」，落到 D1–D4 四支；
   每支给出「能报什么」与「能下什么结论」。右侧一列始终写着同一句话：
   **便宜的只有排除，没有证明**。
b  两条计数界的「活性」：比值落在 1 的哪一侧，决定哪条界是活的（B1 紧 / B2 平凡）。
   横轴 ratio（对数），纵轴该界给出的上界值；标出实测的四个走例。
c  第三条界（非目标纯度）的操作曲线：阈值 t 变化时，过关组里仍不合格的比例
   与被打掉组里其实合格的比例。这张图说明为什么阈值取 0.15 而不是 0.25。
d  第三条界为什么只能单侧用：同一 t=0.15 下，肺的灵敏度接近满值、胰腺明显更低；
   以及「字面定义」版本会打掉大多数合格单元。

纪律
----
- 面板 b 的曲线是公式，实测点是产物；两者的口径在图上分别标注。
- 面板 c/d 的每个点都来自 `r2_calib/` 的表，脚本只做排序与绘制。
- 负号 ASCII，PDF fonttype 42。

运行：python code/35_figA6.py
输出：figures/A6_workflow.png/.pdf
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")

C_RED, C_BLUE, C_GREY = "#b2182b", "#2166ac", "#8a8f98"
C_GREEN, C_ORANGE, C_PURPLE = "#3f8f5b", "#d9822b", "#7a4fa3"
C_BOX = "#f7f7f7"

plt.rcParams.update({
    "font.size": 9,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 120,
})


def read(rel):
    with open(os.path.join(RES, rel), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


# ---------------------------------------------------------------- a 流程图
def box(ax, x, y, w, h, text, fc=C_BOX, ec="#666666", fs=7.6, weight="normal", tc="#111111"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02",
                                facecolor=fc, edgecolor=ec, linewidth=0.9, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            color=tc, weight=weight, linespacing=1.55, zorder=3)


def arrow(ax, p0, p1, color="#666666", rad=0.0):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", mutation_scale=9,
                                 color=color, lw=0.9, zorder=1,
                                 connectionstyle="arc3,rad=%s" % rad))


def panel_a(ax):
    """四支决策 + 一个结论。

    2026-12-14 第二版：D4 原来单独占一行、压住了 D1–D3 三块的下沿，显得像"第四列"。
    现改为：问题框 → 三问横向三分 → 三支结果；D4 作为"三问都不满足"的兜底，
    放在三支结果的**正下方、横跨整宽**，位置本身就是它的语义（谁都不要的落到这里）。
    """
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_axis_off()
    ax.set_title("a   four branches, one conclusion", loc="left", fontsize=10, pad=8)

    box(ax, 0.02, 0.880, 0.96, 0.085,
        "What do you have besides the called cells?", fc="#eaeef4", fs=8.4, weight="bold")

    cols = [(0.020, 0.300, "per-cell labels  (D1)", C_GREEN, "#eef6ef",
             "report precision\nand recall\n\nthe standard is only\na consistency check"),
            (0.350, 0.300, "reference counts  (D2)", C_BLUE, "#eaf1f8",
             "R0 + R1 (+R3)\n\nratio outside the sentinels,\nor purity above 0.15\n-> unusable, stop\n\nelse: not excluded"),
            (0.680, 0.300, "expression matrix  (D3)", C_ORANGE, "#fdf3e6",
             "R0 + R2 only\n\npurity >= 0.5 -> disqualify\n\n0.15 to 0.5 -> suspect,\ncannot decide here\n\n< 0.15 -> no evidence")]
    for x, w, head, ec, fc, body in cols:
        box(ax, x, 0.730, w, 0.095, head, fc=fc, ec=ec, fs=7.8, weight="bold")
        arrow(ax, (x + w / 2, 0.880), (x + w / 2, 0.825))
        arrow(ax, (x + w / 2, 0.730), (x + w / 2, 0.692))
        box(ax, x, 0.415, w, 0.275, body, fc=fc, ec=ec, fs=7.0)

    # D4：三问都不满足
    box(ax, 0.020, 0.298, 0.960, 0.078,
        "none of the three  ->  D4: the endpoint comparison is not identifiable.  Write that sentence; "
        "do not put rho or a p-value in its place.",
        fc="#fdecea", ec=C_RED, fs=7.4)

    # 唯一结论
    box(ax, 0.020, 0.122, 0.960, 0.132,
        "Every path ends in the same place: a transfer can be cheaply disqualified, never cheaply certified.\n"
        "Inside the sentinels means not excluded, not verified.",
        fc="#f4f4f4", ec="#333333", fs=7.8, weight="bold")
    for x, w, _, _, _, _ in cols:
        arrow(ax, (x + w / 2, 0.415), (x + w / 2, 0.378))
    arrow(ax, (0.5, 0.298), (0.5, 0.262))

    # 右侧两条注记
    box(ax, 0.020, 0.012, 0.470, 0.090,
        "rho may be reported, but only with R0 and the\nno-error interval; never as the criterion.",
        fc="#f0f0f0", ec="#666666", fs=7.2)
    box(ax, 0.510, 0.012, 0.470, 0.090,
        "three bounds, no lower bound: precision asks about an\nintersection, and only one of the two sets is observed.",
        fc="#f0f0f0", ec="#666666", fs=7.2)
    return ax


# ---------------------------------------------------------------- b 两条界的活性
def panel_b(ax):
    r = np.logspace(np.log10(0.35), np.log10(3.2), 400)
    b1 = np.where(r > 1, 1.0 / r, np.nan)
    b2 = np.where(r < 1, r, np.nan)
    ax.plot(r, b1, lw=1.9, color=C_BLUE, label="B1  precision <= 1/ratio")
    ax.plot(r, b2, lw=1.9, color=C_RED, label="B2  recall <= ratio")
    ax.plot(r, np.minimum(b1, b2), lw=0, color="none")

    cases = [("GSE176078", 1.719, 0.628, C_BLUE),
             ("GSE198732", 0.781, 0.928, C_RED)]
    pts = {x["cohort"]: x for x in read("dilution/real_points.csv")}
    for name, _, _, col in cases:
        x = float(pts[name]["ratio_median"])
        ax.plot([x, x], [0.05, 1.0], color="#cccccc", lw=0.7, ls=(0, (2, 2)), zorder=1)
        ax.scatter([x], [float(pts[name]["precision_pooled"])], s=52, color=col,
                   zorder=4, edgecolor="white", linewidth=1.0)
        if x < 1:   # GSE198732：点在高处，标签放左上，避开 parity 竖线
            ax.annotate("%s\nratio %.2f" % (name, x), (x, float(pts[name]["precision_pooled"])),
                        xytext=(-46, -4), textcoords="offset points", ha="right", va="center",
                        fontsize=6.8, color=col, linespacing=1.4,
                        arrowprops=dict(arrowstyle="-", color=col, lw=0.55,
                                        shrinkA=0, shrinkB=4,
                                        connectionstyle="arc3,rad=-0.15"))
        else:       # GSE176078：标签放右下
            ax.annotate("%s\nratio %.2f" % (name, x), (x, float(pts[name]["precision_pooled"])),
                        xytext=(-46, -4), textcoords="offset points", ha="right", va="center",
                        fontsize=6.8, color=col, linespacing=1.4,
                        arrowprops=dict(arrowstyle="-", color=col, lw=0.55,
                                        shrinkA=0, shrinkB=4,
                                        connectionstyle="arc3,rad=-0.15"))

    ax.axvline(1.0, color="#666666", lw=0.9)
    ax.text(1.02, 0.11, "parity", fontsize=7.2, color="#666666", va="bottom")

    ax.set_xscale("log")
    ax.set_xlim(0.35, 3.4)
    ax.set_ylim(0.03, 1.12)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.4, 0.6, 1.0, 1.6, 2.4, 3.2]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(["0.4", "0.6", "1.0", "1.6", "2.4", "3.2"]))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("call ratio (called / reference)")
    ax.set_ylabel("upper bound on precision (B1) or recall (B2)")
    ax.set_title("b   which bound is alive", loc="left", fontsize=10, pad=8)
    ax.legend(fontsize=6.8, frameon=False, loc="upper right", handlelength=1.7,
              borderaxespad=0.2, labelspacing=0.3)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


# ---------------------------------------------------------------- c 操作曲线
def panel_c(ax):
    rows = read("coupling/r2_calib/r2_operational.csv")
    for variant, col, lab in (("purInd", C_GREEN, "disjoint panel"), ("pur1", C_RED, "literal definition")):
        sel = [r for r in rows if r["variant"] == variant]
        t = [float(r["t"]) for r in sel]
        fbad = [float(r["pass_bad_frac"]) for r in sel]
        fcxl = [float(r["flag_good_frac"]) for r in sel]
        ax.plot(t, fbad, "-o", ms=3.4, lw=1.5, color=col, label="%s: still bad after passing" % lab)
        ax.plot(t, fcxl, "--s", ms=3.0, lw=1.1, color=col, alpha=0.75,
                label="%s: good but discarded" % lab)
    ax.axvline(0.15, color="#333333", lw=0.9, ls=(0, (3, 2)))
    ax.text(0.152, 0.78, "threshold in use", fontsize=7.0, color="#333333", va="top")
    ax.set_xlabel("off-target purity threshold t")
    ax.set_ylabel("fraction of units")
    ax.set_ylim(0, 1.0)
    ax.set_xlim(0.095, 0.262)
    ax.set_title("c   what the third bound costs", loc="left", fontsize=10, pad=8)
    ax.legend(fontsize=6.0, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.26),
              ncols=2, handlelength=1.5, columnspacing=0.8, borderaxespad=0.0,
              labelspacing=0.22)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


def main():
    fig = plt.figure(figsize=(14.2, 5.9))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.55, 1.0], wspace=0.17)
    gs_r = gs[0, 1].subgridspec(2, 1, hspace=0.50)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs_r[0, 0])
    ax_c = fig.add_subplot(gs_r[1, 0])
    panel_a(ax_a)
    panel_b(ax_b)
    panel_c(ax_c)

    fig.subplots_adjust(left=0.03, right=0.985, top=0.90, bottom=0.17)
    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A6_workflow." + ext), dpi=300)
    print("DONE ->", os.path.join(FIG, "A6_workflow.png/.pdf"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
