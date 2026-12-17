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
b  阈值没有分辨力：横轴每供者目标细胞数（中位），纵轴 rho。竖条是有限细胞端点抽样参考
   （固定作者比例、按 n_i 细胞重估端点）的 95% 区间，空心点是实测。竖条横跨阈值线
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
    "ruleA": "A score\ncell",
    "ruleB": "B score\ncluster",
    "ruleC": "C bulk\ncorr",
    "markerCOL1A1": "COL1A1\n>=1",
    "markerPDGFRA": "PDGFRA\n>=1",
}
GROUP_BREAK = 3      # 前 3 行 = 肺/结肠/胰腺，后 3 行 = 乳腺三队列

C_RED, C_BLUE, C_GREY = "#b03a2e", "#2f6db5", "#8a8f98"
C_ORANGE, C_GREEN, C_PURPLE = "#d9822b", "#3f8f5b", "#7a4fa3"
RULE_COL = {"ruleA": C_RED, "ruleB": C_BLUE, "ruleC": C_GREEN,
            "markerCOL1A1": C_ORANGE, "markerPDGFRA": C_PURPLE}

plt.rcParams.update({
    "font.size": 9,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 120,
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
    ax.set_xticklabels(labels, fontsize=7.6, linespacing=1.15)
    ax.set_yticks(range(len(DS_ORDER)))
    ax.set_yticklabels([DS_LABEL[d] for d in DS_ORDER], fontsize=7.8, linespacing=1.15)
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)

    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            v = data[i, j]
            if not np.isfinite(v):
                continue
            frac = (v - VMIN) / (VMAX - VMIN)
            ax.text(j, i, "%.2f" % v, ha="center", va="center", fontsize=8.0,
                    color="white" if (frac < 0.18 or frac > 0.82) else "#111111")

    ax.axhline(GROUP_BREAK - 0.5, color="white", lw=3.0)
    ax.axhline(GROUP_BREAK - 0.5, color="#333333", lw=0.7)
    # 图组标题
    ax.text(2.0, -0.78, "rho", ha="center", va="bottom", fontsize=10)
    ax.text(8.0, -0.78, "pooled precision", ha="center", va="bottom", fontsize=10)
    # 黑框标三处反例（两张图同一格都框）
    for ds, rule in HILITE:
        i, j = DS_ORDER.index(ds), RULE_ORDER.index(rule)
        for jj in (j, j + len(RULE_ORDER) + 1):
            ax.add_patch(Rectangle((jj - 0.5, i - 0.5), 1, 1, fill=False,
                                   edgecolor="#111111", lw=1.9, zorder=5))
    ax.set_xlabel("3 circled cells: rho and precision disagree in opposite directions",
                  fontsize=7.6, labelpad=8)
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
        ax.plot([x, x], [lo, hi], color=C_BLUE, lw=2.2, alpha=0.85,
                solid_capstyle="round", zorder=2)
        ax.plot([x], [med], marker="_", ms=11, color=C_BLUE, zorder=3)

    for ds in DS_ORDER:
        x = float(corpus[ds]["target_cells_median"])
        ys = [M[(ds, r)]["rho"] for r in RULE_ORDER]
        jit = np.linspace(-0.075, 0.075, len(ys)) * (x ** 0.62)
        ax.scatter(np.full(len(ys), x) + jit, ys, s=25, zorder=4,
                   facecolor="white", edgecolor="#222222", linewidth=0.85)

    ax.set_xscale("log")
    ax.axhline(0.85, color=C_RED, lw=1.1, ls=(0, (4, 3)))
    # 放在左端、数据点最稀的位置（右侧 9e2 附近有两个点压在阈值线上）
    ax.text(0.02, 0.862, "threshold", color=C_RED, fontsize=7.8, va="bottom", ha="left",
            transform=ax.get_yaxis_transform())
    ax.set_xlabel("median target cells per donor")
    ax.set_ylabel("Spearman rho")
    ax.set_ylim(-0.42, 1.08)
    ax.set_title("b   resolution at the donor counts in use", loc="left", fontsize=10, pad=6)
    ax.text(0.03, 0.035,
            "vertical bars: 95% endpoint-sampling reference\n(fixed author proportion, re-estimated\nfrom n target cells); hollow circles:\nobserved, one per rule",
            transform=ax.transAxes, fontsize=7.4, va="bottom", color="#333333", linespacing=1.45)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


# ---------------------------------------------------------------- 面板 c
def panel_c(ax, M):
    for rule in RULE_ORDER:
        ax.scatter([M[(ds, rule)]["P"] for ds in DS_ORDER],
                   [M[(ds, rule)]["rho"] for ds in DS_ORDER],
                   s=40, color=RULE_COL[rule], edgecolor="white", linewidth=0.7,
                   label=RULE_LABEL[rule].replace("\n", " "), zorder=3)
    xs = [M[k]["P"] for k in M]
    ys = [M[k]["rho"] for k in M]
    ax.axhline(0.85, color=C_RED, lw=1.0, ls=(0, (4, 3)))
    ax.axvline(0.60, color=C_GREY, lw=1.0, ls=(0, (4, 3)))
    ax.text(0.605, -0.36, "usable line 0.60", fontsize=6.8, color=C_GREY, va="bottom")
    ax.set_xlabel("pooled precision")
    ax.set_ylabel("Spearman rho")
    ax.set_title("c   the same 30 units, paired", loc="left", fontsize=10, pad=6)
    # 图例放在数据区最稀的下半区（rho<0.3 只有 PDGFRA 一个点，位于 x~0.75）
    ax.legend(fontsize=6.9, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.155),
              ncols=3, handletextpad=0.25, columnspacing=0.9, borderaxespad=0.0,
              labelspacing=0.28, handlelength=1.1)
    ax.set_ylim(-0.42, 1.08)
    ax.set_xlim(0.05, 1.04)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.0, -0.395,
            "over all 30 units:  Pearson r = %.2f,  Spearman rho = %.2f"
            % (pearson(xs, ys), spearman(xs, ys)),
            transform=ax.transAxes, ha="left", va="top", fontsize=7.0)
    return ax


def main():
    M = matrix()
    fig = plt.figure(figsize=(15.0, 5.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[2.05, 1.0, 1.05], wspace=0.30)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[0, 2])
    panel_a(ax_a, M)
    panel_b(ax_b, M)
    panel_c(ax_c, M)
    fig.text(0.006, 0.968, "a   if rho could stand in for precision, these two halves would match cell for cell",
             fontsize=10.2, va="top")
    fig.subplots_adjust(left=0.055, right=0.988, top=0.815, bottom=0.26)

    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A5_benchmark." + ext), dpi=300)
    print("DONE ->", os.path.join(FIG, "A5_benchmark.png/.pdf"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
