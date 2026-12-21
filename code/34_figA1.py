#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · 图 1（问题图）：一个指标通过，两个相反的失败都通过

图要说的四件事
--------------
a  **同一句判据、两个反向失败**。两个乳腺队列的 rho 只差一点点（0.935 与 0.899），
   但一个错误 99% 是假阳（过判 1.72 倍），另一个 88% 是漏检。横轴 ratio、纵轴 rho：
   rho 在这个平面上几乎是水平的两条线，ratio 却分在阈值两侧。→ rho 看不到方向。
b  **过判的病不在一个离群样本**。GSE176078 逐样本 precision 的分布：
   26 例里 16 例低于 0.6，中位 0.568；最极端的一例（GSM5354533）判出 924 个，作者注释参考细胞 13 个、其中真阳 12 个，
   把它剔掉中位几乎不动。→ 是系统性过判，不是个别样本。
c  **稀释让 rho 不动、精度按 1/(1+k) 落**。k 从未受污染加到接近全污染，
   rho 只从 1.000 掉到 0.995，精度却从 1.000 落到 0.512，逐点贴着解析线 1/(1+k)。
   → 「排序被保住」与「量被保住」是两件事，且后者有闭式解。
d  **一句话的形式**：rho 是位移的离散的函数，不是位移大小的函数。
   用 c 的同一批模拟点画 rho 对 precision，说明这条曲线在 rho>0.9 的整段里
   precision 可以从 1.0 滑到 0.5——横轴几乎不动，纵轴掉了 50 个点。

纪律
----
- 所有数字读自 `results/`，图上不手写结果值。
- 面板 a 的误差构成（假阳/漏检占比）由 `real_points.csv` 的 fp_sum / fn_sum 现算，
  不引用别处的百分比。
- 负号 ASCII，PDF fonttype 42。

运行：python code/34_figA1.py
输出：figures/A1_problem.png/.pdf
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Rectangle

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")

C_RED, C_BLUE, C_GREY = "#b2182b", "#2166ac", "#8a8f98"
C_ORANGE, C_GREEN = "#d9822b", "#3f8f5b"

plt.rcParams.update({
    "font.size": 5.0,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
})
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 7.6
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


# ---------------------------------------------------------------- a 两个反向失败
def panel_a(ax):
    """两个反向失败画成「图内表格」而不是散点。

    为什么不用散点：两条 rho 只差 0.036，散点在纵轴上几乎重合，标签必然互相踩；
    而这张图要说的是「rho 相同、方向相反」，表格比散点更直接——两行并排，
    一列 rho 几乎一样，另一列方向相反。误差构成条画在行内，用于给出「错误都去哪了」。
    """
    pts = {r["cohort"]: r for r in read("dilution/real_points.csv")}
    rows = [("GSE198732", C_BLUE, "breast, normal"),
            ("GSE176078", C_RED, "breast, tumour")]
    x_bar0, x_bar1 = 0.02, 0.97          # 误差构成条拉宽到整行宽（轴坐标）
    for i, (name, col, tissue) in enumerate(rows):
        r = pts[name]
        y = 0.725 - i * 0.366
        rho = float(r["rho_endpoint"])
        ratio = float(r["ratio_median"])
        fp, fn = float(r["fp_sum"]), float(r["fn_sum"])
        share = fp / (fp + fn)

        ax.text(0.02, y + 0.075, name, transform=ax.transAxes, fontsize=4.3658,
                color=col, va="center", weight="bold")
        ax.text(0.02, y + 0.005, "%s, n = %s" % (tissue, r["n_samples"]),
                transform=ax.transAxes, fontsize=3.7579, color=col, va="center")
        ax.text(0.02, y - 0.053,
                "rho %.3f   median ratio %.2f  (%s)" % (rho, ratio,
                                                    "under" if ratio < 1 else "over"),
                transform=ax.transAxes, fontsize=3.8605, color=col, va="center")

        # 误差构成条：实色 = 假阳，浅色 = 漏检；放在 rho 行下方并拉宽到整行
        w = x_bar1 - x_bar0
        ax.add_patch(Rectangle((x_bar0, y - 0.179), w * share, 0.036,
                               transform=ax.transAxes, color=col, lw=0))
        ax.add_patch(Rectangle((x_bar0 + w * share, y - 0.179), w * (1 - share), 0.036,
                               transform=ax.transAxes, color="#dedede", lw=0))
        lab = ("%.0f%% false positives" % (100 * share) if share > 0.5
               else "%.0f%% missed cells" % (100 * (1 - share)))
        ax.text(x_bar0, y - 0.104, lab, transform=ax.transAxes, fontsize=3.7579,
                color=col, va="center")

    # 「通过线」只用一句话交代，不再画成会与表格打架的水平线
    ax.text(0.02, 0.919, "both pass the working line  rho = 0.85",
            transform=ax.transAxes, fontsize=4.0658, color="#444444", va="center",
            style="italic")
    # 条的构成图例：两小块并排，说明实色=假阳、浅色=漏检
    leg_x = 0.33
    ax.add_patch(Rectangle((leg_x, 0.065), 0.048, 0.026, transform=ax.transAxes,
                           color="#8a8f98", lw=0))
    ax.add_patch(Rectangle((leg_x + 0.048, 0.065), 0.048, 0.026, transform=ax.transAxes,
                           color="#dedede", lw=0))
    ax.text(leg_x + 0.10, 0.078, "false positives / missed cells",
            transform=ax.transAxes, fontsize=3.3553, color="#666666", va="center")
    ax.set_axis_off()
    ax.set_title("a   same rho verdict, opposite error modes", loc="left", fontsize=6.0, pad=7.8947)
    return ax


# ---------------------------------------------------------------- b 逐样本分布
def panel_b(ax):
    rows = read("natural/176078_per_sample_precision.csv")
    # 列名已更正：n_tp 为真阳数（原误名 n_author_caf）；作者注释参考细胞数取 sim_input 的 a。
    sim = {r["sample"]: r for r in read("dilution/sim_input_all26.csv")
           if r["cohort"] == "GSE176078"}
    auth = {g: int(float(r["a"])) for g, r in sim.items()}
    tp = {g: int(float(r["tp"])) for g, r in sim.items()}
    for r in rows:
        assert int(float(r["n_tp"])) == tp[r["gsm"]], r["gsm"]
    recs = sorted((float(r["frac_author_fibro"]), auth[r["gsm"]]) for r in rows)
    p = np.array([x[0] for x in recs])
    caf = np.array([x[1] for x in recs])
    n = len(p)
    y = np.arange(1, n + 1)
    # 低于 20 细胞供者下限的 3 例画空心点：主统计用 23 位保留供者，逐样本图展示全部 26 个测序样本
    keep = caf >= 20
    ax.scatter(p[keep], y[keep], s=16.205, color=C_RED, zorder=3,
               edgecolor="white", linewidth=0.4737,
               label=">= 20 author CAF (n = %d)" % int(keep.sum()))
    ax.scatter(p[~keep], y[~keep], s=18.6981, facecolor="none", edgecolor=C_GREY,
               linewidth=0.8684, zorder=4,
               label="< 20 author CAF (n = %d), shown open" % int((~keep).sum()))
    ax.legend(loc="lower right", fontsize=3.2526, frameon=False,
              borderaxespad=0.3, handletextpad=0.4, labelspacing=0.25)
    med = float(np.median(p))
    ax.axvline(med, color=C_RED, lw=0.7895, ls=(0, (4, 3)))
    ax.text(med - 0.015, n * 0.90, "median %.3f" % med, color=C_RED, fontsize=3.7579,
            va="center", ha="right")
    ax.axvline(0.6, color=C_GREY, lw=0.7895, ls=(0, (2, 2)))
    n_low = int((np.array(p) < 0.6).sum())
    ax.text(0.545, n * 0.70, "%d of %d below 0.6" % (n_low, n), color="#444444",
            fontsize=3.7579, ha="right", va="center")
    # 标出最极端一例（数值取自逐样本表与 sim_input，不手写）
    worst = min(rows, key=lambda r: float(r["frac_author_fibro"]))
    wg = worst["gsm"]
    ax.annotate("%s\n%d called, %d reference\n%d true positives"
                % (wg, int(float(worst["n_my_fib"])), auth[wg], tp[wg]),
                (p[0], 1), xytext=(0.008, n * 0.42),
                fontsize=3.6553, color="#333333", ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.5526,
                                connectionstyle="arc3,rad=0.2"))
    ax.set_xlim(-0.02, 1.02)
    ax.set_ylim(0, n + 1.5)
    ax.set_xlabel("per-sample precision\n"
                  "GSE176078, one marker panel and one threshold")
    ax.set_ylabel("samples (one per donor), ranked")
    ax.set_title("b   the over-calling is systematic", loc="left", fontsize=6.0, pad=7.0)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ax


# ---------------------------------------------------------------- c 稀释曲线
def panel_c(ax):
    rows = [r for r in read("dilution/dilution_curves.csv")
            if r["model"] == "over" and r["cohort"] == "GSE176078"]
    # 抽样噪声版本（正文引用的口径）；只取 GSE176078 行（与图注、F11–F14 同队列）
    nz = [r for r in read("dilution/tp_noise_check.csv")
          if r["model"] == "over_noise" and r["cohort"] == "GSE176078"]
    k = np.array([float(r["level"]) for r in rows])
    rho = np.array([float(r["rho_endpoint_median"]) for r in rows])
    prec = np.array([float(r["precision_median"]) for r in rows])
    kn = np.array([float(r["level"]) for r in nz])
    rhon = np.array([float(r["rho_endpoint_median"]) for r in nz])

    ax.plot(k, rho, "-o", ms=2.8421, lw=1.2632, color=C_BLUE, label="rho (analytic envelope)")
    ax.plot(kn, rhon, "-s", ms=2.5263, lw=1.1053, color=C_BLUE, alpha=0.55,
            label="rho (binomial true positives)")
    ax.plot(k, prec, "-o", ms=2.8421, lw=1.2632, color=C_RED, label="precision")
    ax.plot(k, 1.0 / (1.0 + k), "--", lw=0.9474, color="#333333", label="1/(1+k)")
    ax.axhline(0.85, color="#444444", lw=0.7105, ls=(0, (4, 3)))
    ax.set_xlabel("contamination share k (held constant across donors)")
    ax.set_ylabel("value")
    ax.set_ylim(0.4, 1.03)
    ax.set_xlim(-0.02, 1.06)
    ax.set_title("c   rank survives, magnitude does not", loc="left", fontsize=6.0, pad=7.8947)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    # 两端标注
    # 端点值改写进图例标签，避免右边缘挤字（图例本身只 4 项，位置够）
    handles, labels = ax.get_legend_handles_labels()
    labels = [
        "rho, analytic (%.3f at k = 0.95)" % rho[-1] if l.startswith("rho (analytic") else
        "rho, binomial true positives" if l.startswith("rho (binomial") else
        "precision (%.3f at k = 0.95)" % prec[-1] if l == "precision" else
        "1/(1+k)"
        for l in labels]
    ax.legend(handles, labels, fontsize=3.4579, frameon=False, loc="lower left",
              handlelength=1.6, labelspacing=0.28, borderaxespad=0.15,
              bbox_to_anchor=(0.01, 0.02))
    return ax


# ---------------------------------------------------------------- d rho–precision 轨迹
def panel_d(ax):
    rows = [r for r in read("dilution/dilution_curves.csv")
            if r["model"] == "over" and r["cohort"] == "GSE176078"]
    rho = np.array([float(r["rho_endpoint_median"]) for r in rows])
    prec = np.array([float(r["precision_median"]) for r in rows])
    ax.plot(rho, prec, "-o", ms=3.1579, lw=1.4211, color=C_ORANGE, zorder=3)
    for i in (0, len(rows) - 1):
        label = "k = %.2f" % float(rows[i]["level"])
        if i == 0:
            ax.annotate(label, (rho[i], prec[i]), xytext=(6.5, -2.2),
                        textcoords="offset points", fontsize=5.0, color=C_ORANGE)
        else:
            ax.annotate(label, (rho[i], prec[i]), xytext=(0.0, -9.0),
                        textcoords="offset points", fontsize=5.0, color=C_ORANGE,
                        ha="center", va="top")
    ax.axvline(0.85, color="#444444", lw=0.7105, ls=(0, (4, 3)))
    ax.set_xlim(0.98, 1.006)
    ax.set_ylim(0.4, 1.03)
    ax.set_xlabel("Spearman rho")
    ax.set_ylabel("precision")
    ax.set_title("d   all of it stays past the threshold", loc="left",
                 fontsize=6.0, pad=7.8947)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.text(0.5, -0.165, "precision halves while rho moves by a few thousandths",
            transform=ax.transAxes, fontsize=5.0, color=C_ORANGE, ha="center", va="top")
    return ax


def main():
    # 2x2 嵌套 GridSpec：画布宽 7.6 in（原 14.4 in），面板绝对宽度近原值，
    # 插入 15 cm 宽时的缩放系数由 ~0.41 升到 ~0.78。
    fig = plt.figure(figsize=(6.0, 4.0))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.0],
                             left=0.088, right=0.952, top=0.94, bottom=0.11,
                             hspace=0.50)
    top = outer[0].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.26)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.0, 1.0], wspace=0.26)
    ax_a = fig.add_subplot(top[0, 0])
    ax_b = fig.add_subplot(top[0, 1])
    ax_c = fig.add_subplot(bot[0, 0])
    ax_d = fig.add_subplot(bot[0, 1])
    panel_a(ax_a)
    panel_b(ax_b)
    panel_c(ax_c)
    panel_d(ax_d)

    os.makedirs(FIG, exist_ok=True)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A1_problem." + ext), dpi=300)
    print("DONE ->", os.path.join(FIG, "A1_problem.png/.pdf"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
