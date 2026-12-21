#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · A5 benchmark 热图（30 单元 × rho / precision）

图要说的三件事
--------------
a  主矩阵：6 数据集 × 5 规则的 **rho** 与 **precision** 两张热图并列。
   读法只有一个：两张图颜色对不上。若 rho 能代替 precision，两图应逐格同色。
   三处反例已用黑框标出——胰腺 ruleB（rho 0.939 / P 0.135）、肺 COL1A1（rho 0.039 / P 0.209）、
   胰腺 PDGFRA（rho −0.231 / P 0.749）：红蓝方向完全颠倒。
b  阈值在常用供者数下缺少分辨力（resolving power）：横轴每供者目标细胞数（中位），纵轴 rho。竖条是有限细胞端点抽样参考
   （固定作者比例、按 n_i 细胞重估端点）的 2.5–97.5 百分位区间（每队列 2,000 次重抽），空心点是实测。竖条横跨阈值线
   表示在该目标细胞数下抽样波动本身就能跨线。
c  跨 30 单元 rho 与 precision 的散点，按规则分色；Spearman 与 Pearson 标在图上，
   两者都由数据算出、不手写。

纪律
----
- 数值全部读自 `results/`，不手抄；格内保留两位小数（三位已在正文与断言里）。
- 负号用 ASCII（与 A2/A3/A4 同一约定），`axes.unicode_minus=False`。
- 两张热图共用一套色带与 vmin/vmax，否则「颜色对不上」这句话本身就不成立。

运行：python code/33_figA5.py
输出：figures/A5_benchmark.png/.pdf
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")

DS_ORDER = ["01ff5cf0", "05a8c945", "31f657dc", "CZI_TNBC101", "GSE176078", "GSE198732"]
DS_LABEL = {
    "01ff5cf0": "lung\n(adj. normal)",
    "05a8c945": "colon\n(tumour)",
    "31f657dc": "pancreas\n(normal, adult)",
    "CZI_TNBC101": "breast TNBC\n(tumour)",
    "GSE176078": "breast\n(tumour)",
    "GSE198732": "breast\n(normal)",
}
RULE_ORDER = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
RULE_LABEL = {
    "ruleA": "ruleA\ncell",
    "ruleB": "ruleB\ncluster",
    "ruleC": "ruleC\nbulk",
    "markerCOL1A1": "ruleD\nCOL1A1",
    "markerPDGFRA": "ruleE\nPDGFRA",
}
GROUP_BREAK = 3      # 前 3 行 = 肺/结肠/胰腺，后 3 行 = 乳腺三队列

C_RED, C_BLUE, C_GREY = "#b03a2e", "#2f6db5", "#8a8f98"
C_ORANGE, C_GREEN, C_PURPLE = "#d9822b", "#3f8f5b", "#7a4fa3"
RULE_COL = {"ruleA": C_RED, "ruleB": C_BLUE, "ruleC": C_GREEN,
            "markerCOL1A1": C_ORANGE, "markerPDGFRA": C_PURPLE}

plt.rcParams.update({
    "font.size": 5.0,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
})
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 15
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

# 两张热图共用：−0.3 … 1.0。共用是刻意的——否则「颜色对不上」这句话本身不成立。
CMAP = LinearSegmentedColormap.from_list("h", ["#2166ac", "#f4f4f4", "#b2182b"])
VMIN, VMAX = -0.3, 1.0


def read(rel):
    with open(os.path.join(RES, rel), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def matrix():
    pooled = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    rho = {(r["dataset"], r["rule"]): r for r in read("a6/rho_endpoint_plus.csv")}
    out = {}
    for ds in DS_ORDER:
        for rule in RULE_ORDER:
            k = (ds, rule)
            assert k in pooled, "缺 pooled：%s" % (k,)
            assert k in rho, "缺 rho：%s" % (k,)
            out[k] = {
                "P": float(pooled[k]["precision_pooled"]),
                "R": float(pooled[k]["recall_pooled"]),
                "ratio": float(pooled[k]["ratio_pooled"]),
                "rho": float(rho[k]["rho"]),
                "n": int(pooled[k]["n_donors"]),
            }
    assert len(out) == 30, "主矩阵应为 30 单元，实得 %d" % len(out)
    return out


def _rank(x):
    """平均秩，只用 numpy（环境无 scipy）。"""
    x = np.asarray(x, dtype=float)
    order = x.argsort()
    ranks = np.empty(len(x), dtype=float)
    ranks[order] = np.arange(1, len(x) + 1, dtype=float)
    _, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    for k in np.nonzero(cnt > 1)[0]:
        m = inv == k
        ranks[m] = ranks[m].mean()
    return ranks


def pearson(x, y):
    return float(np.corrcoef(np.asarray(x, float), np.asarray(y, float))[0, 1])


def spearman(x, y):
    return pearson(_rank(x), _rank(y))


# ---------------------------------------------------------------- 面板 a
HILITE = [("31f657dc", "ruleB"), ("01ff5cf0", "markerCOL1A1"), ("31f657dc", "markerPDGFRA")]


def panel_a(ax, M):
    """rho 与 precision 并成一个坐标系：左 5 列 rho，中间留一列空白，右 5 列 precision。

    为什么不用两个 axes：两张图的宽度一旦不同（matplotlib 的 width_ratios 与标题长度都会影响），
    读者会看到「左图比右图宽」，进而怀疑两图不是同一批格子。并成一个坐标系后，
    行高逐行严格相同，唯一的不同只剩颜色——这正是本图要读者看到的唯一差异。
    """
    rho = np.array([[M[(ds, r)]["rho"] for r in RULE_ORDER] for ds in DS_ORDER])
    pre = np.array([[M[(ds, r)]["P"] for r in RULE_ORDER] for ds in DS_ORDER])
    gap = np.full((len(DS_ORDER), 1), np.nan)
    data = np.hstack([rho, gap, pre])

    ax.imshow(data, cmap=CMAP, vmin=VMIN, vmax=VMAX, aspect="auto")
    ax.set_xticks(range(data.shape[1]))
    labels = [RULE_LABEL[r] for r in RULE_ORDER] + [""] + [RULE_LABEL[r] for r in RULE_ORDER]
    ax.set_xticklabels(labels, fontsize=3.86, rotation=0, ha="center", va="top", linespacing=1.15)
    ax.set_yticks(range(len(DS_ORDER)))
    ax.set_yticklabels([DS_LABEL[d] for d in DS_ORDER], fontsize=3.964, linespacing=1.15)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=0, pad=5.0)
    for s in ax.spines.values():
        s.set_visible(False)

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            if not np.isfinite(v):
                continue
            frac = (v - VMIN) / (VMAX - VMIN)
            ax.text(j, i, "%.2f" % v, ha="center", va="center", fontsize=4.064,
                    color="white" if (frac < 0.18 or frac > 0.82) else "#111111")

    ax.axhline(GROUP_BREAK - 0.5, color="white", lw=1.2)
    ax.axhline(GROUP_BREAK - 0.5, color="#333333", lw=0.28)
    # 图组标题
    ax.text(2.0, -0.78, "rho", ha="center", va="bottom", fontsize=5.08)
    ax.text(8.0, -0.78, "pooled precision", ha="center", va="bottom", fontsize=5.08)
    # 黑框标三处反例（两张图同一格都框）
    for ds, rule in HILITE:
        i, j = DS_ORDER.index(ds), RULE_ORDER.index(rule)
        for jj in (j, j + len(RULE_ORDER) + 1):
            ax.add_patch(Rectangle((jj - 0.5, i - 0.5), 1, 1, fill=False,
                                   edgecolor="#111111", lw=0.76, zorder=5))
    ax.set_xlabel("3 boxed cells: high rho / low precision; low rho / high precision; low on both",
                  fontsize=5.0, labelpad=3.2)
    return ax


# ---------------------------------------------------------------- 面板 b
def panel_b(ax, M):
    floor = read("coupling/reporting_standard/floor_gate_correct.csv")
    corpus = {r["dataset"]: r for r in read("coupling/reporting_standard/corpus_cohort.csv")}

    seen = set()
    for r in floor:
        if r["dataset"] in seen:
            continue
        seen.add(r["dataset"])
        x = float(corpus[r["dataset"]]["target_cells_median"])
        lo, hi, med = float(r["ceil_lo"]), float(r["ceil_hi"]), float(r["ceil_med"])
        ax.plot([x, x], [lo, hi], color=C_BLUE, lw=0.88, alpha=0.85,
                solid_capstyle="round", zorder=2)
        ax.plot([x], [med], marker="_", ms=4.4, color=C_BLUE, zorder=3)

    for ds in DS_ORDER:
        x = float(corpus[ds]["target_cells_median"])
        ys = [M[(ds, r)]["rho"] for r in RULE_ORDER]
        jit = np.linspace(-0.075, 0.075, len(ys)) * (x ** 0.62)
        ax.scatter(np.full(len(ys), x) + jit, ys, s=4, zorder=4,
                   facecolor="white", edgecolor="#222222", linewidth=0.34)

    ax.set_xscale("log")
    ax.axhline(0.85, color=C_RED, lw=0.44, ls=(0, (4, 3)))
    # 右侧留白放阈值标签与说明框，避免压在竖条/实测点上
    ax.set_xlim(70, 540)
    ax.xaxis.set_major_locator(matplotlib.ticker.FixedLocator([100, 200, 300, 400, 500]))
    ax.xaxis.set_major_formatter(matplotlib.ticker.FixedFormatter(
        ["100", "200", "300", "400", "500"]))
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax.text(0.99, 0.862, "threshold", color=C_RED, fontsize=3.964, va="bottom", ha="right",
            transform=ax.get_yaxis_transform())
    ax.set_xlabel("median target cells per donor")
    ax.set_ylabel("Spearman rho")
    ax.set_ylim(-0.42, 1.08)
    ax.set_title("b   resolving power at the donor counts in use", loc="left", fontsize=6.0, pad=2.4)
    ax.text(0.985, 0.030,
            "vertical bars: endpoint-sampling interval\n(2.5th-97.5th percentile, 2,000 draws;\nfixed author proportion, re-estimated\nfrom n target cells); hollow circles:\nobserved, one per rule",
            transform=ax.transAxes, fontsize=3.556, va="bottom", ha="right", color="#333333",
            linespacing=1.40)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


# ---------------------------------------------------------------- 面板 c
def panel_c(ax, M):
    short = {k: v.split("\n")[0] for k, v in RULE_LABEL.items()}   # ruleA … ruleE
    for rule in RULE_ORDER:
        ax.scatter([M[(ds, rule)]["P"] for ds in DS_ORDER],
                   [M[(ds, rule)]["rho"] for ds in DS_ORDER],
                   s=6.4, color=RULE_COL[rule], edgecolor="white", linewidth=0.28,
                   label=short[rule], zorder=3)
    xs = [M[k]["P"] for k in M]
    ys = [M[k]["rho"] for k in M]
    ax.axhline(0.85, color=C_RED, lw=0.4, ls=(0, (4, 3)))
    ax.axvline(0.60, color=C_GREY, lw=0.4, ls=(0, (4, 3)))
    ax.text(0.605, -0.36, "precision line 0.60", fontsize=3.456, color=C_GREY, va="bottom")
    ax.set_xlabel("pooled precision")
    ax.set_ylabel("Spearman rho")
    ax.set_title("c   the same 30 units, paired", loc="left", fontsize=6.0, pad=2.4)
    # 图例放在数据区最稀的下半区（rho<0.3 只有 PDGFRA 一个点，位于 x~0.75）
    ax.legend(fontsize=3.504, frameon=False, loc="lower right", bbox_to_anchor=(1.0, -0.35),
              bbox_transform=ax.transData, ncols=1, handletextpad=0.25, columnspacing=0.9, borderaxespad=0.0,
              labelspacing=0.28, handlelength=1.1)
    ax.set_ylim(-0.42, 1.08)
    ax.set_xlim(0.05, 1.04)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.07, -0.30,
            "over all 30 units:\nPearson r = %.2f,  Spearman rho = %.2f"
            % (pearson(xs, ys), spearman(xs, ys)),
            transform=ax.transData, ha="left", va="center", fontsize=3.556,
            linespacing=1.5)
    return ax


def main():
    M = matrix()
    fig = plt.figure(figsize=(6.0, 4.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.12, 1.0], width_ratios=[1.0, 1.0],
                          wspace=0.30, hspace=0.50)
    ax_a = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_c = fig.add_subplot(gs[1, 1])
    panel_a(ax_a, M)
    panel_b(ax_b, M)
    panel_c(ax_c, M)
    fig.text(0.006, 0.972, "a   if rho could stand in for precision, these two halves would match cell for cell",
             fontsize=6.0, va="top")
    fig.subplots_adjust(left=0.105, right=0.985, top=0.900, bottom=0.060)

    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A5_benchmark." + ext), dpi=300)
    print("DONE ->", os.path.join(FIG, "A5_benchmark.png/.pdf"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
