#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · 图 6（A6）决策流程：只能排除，不能证明

这张图画的是 `A_REPORTING_STANDARD.md` §2–§4 的四支决策（D1–D4）、两条计数上界（B1/B2）
与 R2 非目标占比诊断（不是第三条界），不是新分析。所有阈值与读数都从产物读，不手写。

四个面板
--------
a  流程图本身：先问「有没有逐细胞标签 / 参考计数 / 表达矩阵」，落到 D1–D4 四支；
   每支给出「能报什么」与「能下什么结论」。右侧一列始终写着同一句话：
   **便宜的只有排除，没有证明**。
b  两条计数界的「活性」：比值落在 1 的哪一侧，决定哪条界是活的（B1 紧 / B2 平凡）。
   横轴 pooled ratio（对数），纵轴该界给出的上界值；标出实测的两个走例（圆点 = 该侧
   受约束量的合并值：ratio>1 取 precision、ratio<1 取 recall，与曲线同一组合并计数）。
c  R2 非目标占比诊断的操作曲线：阈值 t 变化时，过关组里仍不合格的比例
   与被打掉组里其实合格的比例。这张图说明为什么阈值取 0.15 而不是 0.25。
d  第三条界为什么只能单侧用：同一 t=0.15 下，肺的灵敏度接近满值、胰腺明显更低；
   以及「字面定义」版本会打掉大多数合格单元。

纪律
----
- 面板 b 的曲线是公式，实测点是产物；两者同为合并计数口径（x = pooled ratio，y = 该侧受约束量的
  合并值），不得用 median ratio 配 pooled precision。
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
    "font.size": 5.0,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
})
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 14.2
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


def read(rel):
    with open(os.path.join(RES, rel), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


# ---------------------------------------------------------------- a 流程图
def box(ax, x, y, w, h, text, fc=C_BOX, ec="#666666", fs=3.862, weight="normal", tc="#111111"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.012,rounding_size=0.02",
                                facecolor=fc, edgecolor=ec, linewidth=0.3803, zorder=2))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center", fontsize=fs,
            color=tc, weight=weight, linespacing=1.25, zorder=3)


def arrow(ax, p0, p1, color="#666666", rad=0.0):
    ax.add_patch(FancyArrowPatch(p0, p1, arrowstyle="-|>", shrinkA=2 * _S, shrinkB=2 * _S, mutation_scale=3.8028,
                                 color=color, lw=0.3803, zorder=1,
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
    ax.set_title("a   four branches, one conclusion (cutoffs provisional)", loc="left", fontsize=6.0, pad=3.3803)

    box(ax, 0.02, 0.880, 0.96, 0.085,
        "What do you have besides the called cells?", fc="#eaeef4", fs=4.2676, weight="bold")

    cols = [(0.020, 0.300, "per-cell labels  (D1)", C_GREEN, "#eef6ef",
             "R0-R3 all available\nreport precision\nand recall\nthe checklist is only\na consistency check"),
            (0.350, 0.300, "reference counts  (D2)", C_BLUE, "#eaf1f8",
             "R0 (incl. per-donor N_i, absolute counts)\n+ R1 (+R2)\npooled ratio outside sentinels,\nor off-target fraction >= 0.15\n-> flag, further checks; else not flagged\nR3 needs per-cell labels"),
            (0.680, 0.300, "expression matrix  (D3)", C_ORANGE, "#fdf3e6",
             "R2 only; no reference counts\n(no full R0, ratio, TP lower bound;\nN_i and donors still reportable)\nR2 >= 0.5 -> flag, checks\n0.15 to < 0.5 -> suspect\n< 0.15 -> no evidence")]
    for x, w, head, ec, fc, body in cols:
        box(ax, x, 0.730, w, 0.095, head, fc=fc, ec=ec, fs=3.9634, weight="bold")
        arrow(ax, (x + w / 2, 0.880), (x + w / 2, 0.825))
        arrow(ax, (x + w / 2, 0.730), (x + w / 2, 0.692))
        box(ax, x, 0.415, w, 0.275, body, fc=fc, ec=ec, fs=3.5577)

    # D4：三问都不满足
    box(ax, 0.020, 0.298, 0.960, 0.078,
        "none of the three  ->  D4: the endpoint comparison is not identifiable.\nWrite that sentence; "
        "do not put rho or a p-value in its place.",
        fc="#fdecea", ec=C_RED, fs=3.7606)

    # 唯一结论
    box(ax, 0.020, 0.122, 0.960, 0.132,
        "Every path ends in the same place: a transfer can be cheaply flagged, never cheaply certified.\n"
        "Inside the sentinels means not flagged, not verified.\n"
        "Cutoffs are provisional internal calibration values, not a validated standard.",
        fc="#f4f4f4", ec="#333333", fs=3.6, weight="bold")
    for x, w, _, _, _, _ in cols:
        arrow(ax, (x + w / 2, 0.415), (x + w / 2, 0.378))
    arrow(ax, (0.5, 0.298), (0.5, 0.262))

    # 右侧两条注记（v39：2026-12-21 第三方审阅 M1——删除绝对「no lower bound」，
    # 改为两计数上界 + 以每供者总数 N_i 为第三计数的容斥下界；R2 仍不是界）
    box(ax, 0.020, 0.008, 0.470, 0.100,
        "rho may be reported, but only with R0 and the\nno-error interval; never as the criterion.",
        fc="#f0f0f0", ec="#666666", fs=3.6592)
    box(ax, 0.510, 0.008, 0.470, 0.100,
        "Two count-only upper bounds; adding per-donor N_i gives\n"
        "a lower bound TP_i >= max(0, called_i + author_i - N_i).\n"
        "R2 is an assumption-dependent diagnostic, not a bound.",
        fc="#f0f0f0", ec="#666666", fs=3.25)
    return ax


# ---------------------------------------------------------------- b 两条界的活性
def panel_b(ax):
    """两条计数界的活性。

    2026-12-20（v15，第三方审评对 v14 第 1 条）：实测点必须与曲线同口径。
    x 用合并调用比（`a6/summary_pooled_plus.csv` ruleA 的 `ratio_pooled`），
    y 按 x 的符号取该侧受约束的量（x>1 取 `precision_pooled`，x<1 取 `recall_pooled`），
    两点均满足 §3.2 的精确计数不等式；不得再用 median ratio 配 pooled precision。
    """
    r = np.logspace(np.log10(0.35), np.log10(3.2), 400)
    b1 = np.where(r > 1, 1.0 / r, np.nan)
    b2 = np.where(r < 1, r, np.nan)
    ax.plot(r, b1, lw=0.8028, color=C_BLUE, label="B1  precision <= 1/ratio")
    ax.plot(r, b2, lw=0.8028, color=C_RED, label="B2  recall <= ratio")

    pooled = {x["dataset"]: x for x in read("a6/summary_pooled_plus.csv") if x["rule"] == "ruleA"}
    # v16（第三方审评对 v15 第 2 条）：红点标注原为 (-50, 16) 右对齐，文字左缘越出 y 轴、
    # 贴在 0.8 刻度上；现收短水平偏移并上移到对角线上方的空白区，整块文字落在坐标轴内。
    cases = [("GSE176078", C_BLUE, "precision_pooled", "precision", (-21.9718, -8.4507), "right"),
             ("GSE198732", C_RED, "recall_pooled", "recall", (-4.2254, 10.9859), "right")]
    for name, col, ycol, ylab, offset, ha in cases:
        row = pooled[name]
        x = float(row["ratio_pooled"])
        y = float(row[ycol])
        ax.plot([x, x], [0.05, 1.0], color="#cccccc", lw=0.2958, ls=(0, (2, 2)), zorder=1)
        ax.scatter([x], [y], s=9.2839, color=col, zorder=4, edgecolor="white", linewidth=0.4225)
        ax.annotate("%s\npooled ratio %.2f\n%s %.2f" % (name, x, ylab, y), (x, y),
                    xytext=offset, textcoords="offset points", ha=ha, va="center",
                    fontsize=3.4563, color=col, linespacing=1.4,
                    arrowprops=dict(arrowstyle="-", color=col, lw=0.2324,
                                    shrinkA=0, shrinkB=1.6901,
                                    connectionstyle="arc3,rad=-0.15"))

    ax.axvline(1.0, color="#666666", lw=0.3803)
    ax.text(1.02, 0.11, "parity", fontsize=3.6592, color="#666666", va="bottom")

    ax.set_xscale("log")
    ax.set_xlim(0.35, 3.4)
    ax.set_ylim(0.03, 1.12)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([0.4, 0.6, 1.0, 1.6, 2.4, 3.2]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(["0.4", "0.6", "1.0", "1.6", "2.4", "3.2"]))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.set_xlabel("call ratio (called / reference)")
    ax.set_ylabel("upper bound on precision (B1) or recall (B2)")
    ax.set_title("b   which bound is alive", loc="left", fontsize=6.0, pad=3.3803)
    ax.legend(fontsize=3.4563, frameon=False, loc="upper right", handlelength=1.7,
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
        ax.plot(t, fbad, "-o", ms=1.4366, lw=0.6338, color=col, label="%s: still bad after passing" % lab)
        ax.plot(t, fcxl, "--s", ms=1.2676, lw=0.4648, color=col, alpha=0.75,
                label="%s: good but discarded" % lab)
    ax.axvline(0.15, color="#333333", lw=0.3803, ls=(0, (3, 2)))
    ax.axvline(0.50, color="#333333", lw=0.3803, ls=(0, (3, 2)))
    ax.text(0.152, 0.78, "0.15 (D2/D3)", fontsize=3.3507, color="#333333", va="top")
    ax.text(0.498, 0.78, "0.50 (D3)", fontsize=3.3507, color="#333333", va="top", ha="right")
    ax.set_xlabel("off-target fraction threshold t")
    ax.set_ylabel("fraction of units")
    ax.set_ylim(0, 1.0)
    ax.set_xlim(0.095, 0.52)
    ax.set_title("c   what the R2 diagnostic costs", loc="left", fontsize=6.0, pad=3.3803)
    ax.legend(fontsize=3.2493, frameon=False, loc="upper right", bbox_to_anchor=(0.95, 1.0),
              ncols=1, handlelength=1.5, columnspacing=0.8, borderaxespad=0.0,
              labelspacing=0.22)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


def main():
    fig = plt.figure(figsize=(6.0, 5.0))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.55, 1.0], width_ratios=[1.0, 1.0],
                          wspace=0.20, hspace=0.33)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    panel_a(ax_a)
    panel_b(ax_b)
    panel_c(ax_c)

    fig.subplots_adjust(left=0.03, right=0.985, top=0.93, bottom=0.060)
    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A6_workflow." + ext), dpi=300)
    print("DONE ->", os.path.join(FIG, "A6_workflow.png/.pdf"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
