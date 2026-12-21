#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Paper A · 图 7（A7）第二谱系（non-CAF）公共数据验证：10 个单元的双 rho 与决策四格

数据（全部读自 results/lineage2/，脚本不手写结果数字）
------------------------------------------------------
  summary_lineage2_units.csv    2 数据集 × 5 规则：pooled precision、endpoint rho、
                                compartment-share rho、敏感性终点 rho 等
  decision_lineage2_counts.csv  数据集 × rho 口径 × (pass_pass / pass_fail / fail_pass / fail_fail)

两个面板
--------
a  10 个单元在 (pooled precision, rho) 平面：实心 = endpoint rho（主口径），空心 = compartment-share rho；
   同一单元两口径用细竖线相连。横轴为 pooled precision，竖虚线 0.60（pooled-precision 线）；
   纵轴为 rho，横虚线 0.85（rho 工作线）。颜色区分数据集（KPMP 肾上皮 / OneK1K T 细胞），
   形状区分五条规则（A–E）。
b  决策四格计数：三个范围（KPMP / OneK1K / 合并 10 单元）× 两个 rho 口径。
   pass_pass（两线都过）与 fail_pass（rho 未过线而 precision 达标）堆叠；
   本数据中 pass_fail 与 fail_fail 均为 0（无单元低于 0.60 线），图内直接注明。

负号 ASCII，PDF fonttype 42；输出 figures/A7_second_lineage.png/.pdf。
环境变量 L2_RESULTS / L2_FIGDIR 可覆盖数据与输出目录（远端运行时用）。

运行：python code/36_figA7.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.environ.get("L2_RESULTS", os.path.join(ROOT, "results", "lineage2"))
FIG = os.environ.get("L2_FIGDIR", os.path.join(ROOT, "figures"))

C_BLUE, C_ORANGE, C_GREY = "#2166ac", "#d9822b", "#6b7280"
C_GREEN, C_RED = "#3f8f5b", "#b2182b"

DS_COL = {"KPMP_scRNA_v1.5": C_BLUE, "OneK1K": C_ORANGE}
DS_LAB = {"KPMP_scRNA_v1.5": "KPMP kidney, epithelial (73 donors)",
          "OneK1K": "OneK1K PBMC, T cells (975 donors)"}
RULE_MK = {"ruleA": "o", "ruleB": "s", "ruleC": "^", "ruleD": "D", "ruleE": "v"}
RULE_LT = {"ruleA": "A", "ruleB": "B", "ruleC": "C", "ruleD": "D", "ruleE": "E"}
SCOPES = [("KPMP_scRNA_v1.5", "KPMP\n(5 units)"), ("OneK1K", "OneK1K\n(5 units)"), ("ALL", "both\n(10 units)")]

plt.rcParams.update({
    "font.size": 5.0,
    "axes.unicode_minus": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 300,
})
# v27: canvas width 6.0 in; _S = 6.0 / old width.  Every point-measured
# quantity below follows the canvas, so the paper figure is identical to v26.
_S = 6.0 / 12.6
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


def read(name):
    with open(os.path.join(RES, name), encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def main():
    units = read("summary_lineage2_units.csv")
    dec = read("decision_lineage2_counts.csv")
    assert len(units) == 10, len(units)

    fig, axes = plt.subplots(1, 2, figsize=(6.0, 2.0),
                             gridspec_kw={"width_ratios": [1.0, 1.0]})
    fig.subplots_adjust(left=0.06, right=0.985, top=0.90, bottom=0.12, wspace=0.24)

    # ------------------------------------------------------------------ a
    ax = axes[0]
    ax.axhline(0.85, color=C_GREY, ls="--", lw=0.5238, zorder=0)
    ax.axvline(0.60, color=C_GREY, ls="--", lw=0.5238, zorder=0)
    ax.text(0.605, 1.035, "rho working line 0.85", color=C_GREY, fontsize=4.0619, va="bottom")
    ax.text(0.606, 0.07, "pooled-precision line 0.60", color=C_GREY, fontsize=4.0619,
            rotation=90, va="bottom")

    for u in units:
        ds, rule = u["dataset"], u["rule"]
        x = float(u["pooled_precision"])
        ye, yc = float(u["rho_endpoint"]), float(u["rho_comp"])
        col = DS_COL[ds]
        ax.plot([x, x], [yc, ye], color=col, lw=0.381, alpha=0.45, zorder=1)
        ax.plot(x, yc, marker=RULE_MK[rule], ms=3.0952, mfc="white", mec=col, mew=0.6667, zorder=3)
        ax.plot(x, ye, marker=RULE_MK[rule], ms=3.8095, mfc=col, mec=col, zorder=4)

    # 图例：数据集（颜色）、口径（实心/空心）、规则（形状）
    from matplotlib.lines import Line2D
    handles = [
        Line2D([], [], ls="", marker="o", ms=3.3333, mfc=C_BLUE, mec=C_BLUE,
               label="KPMP kidney (epithelial), endpoint rho"),
        Line2D([], [], ls="", marker="o", ms=3.3333, mfc=C_ORANGE, mec=C_ORANGE,
               label="OneK1K PBMC (T cells), endpoint rho"),
        Line2D([], [], ls="", marker="o", ms=3.0952, mfc="white", mec=C_GREY, mew=0.6667,
               label="open: compartment-share rho (same unit, same x)"),
    ]
    # 规则形状图例（左侧独立小图例）+ 数据集/口径图例（右下）
    rh = [Line2D([], [], ls="", marker=RULE_MK[r], ms=2.8571, mfc=C_GREY, mec=C_GREY, label=r[-1])
          for r in ("ruleA", "ruleB", "ruleC", "ruleD", "ruleE")]
    leg2 = ax.legend(handles=rh, loc="upper left", bbox_to_anchor=(0.012, 0.995), ncol=5,
                     fontsize=3.8095, frameon=False, handletextpad=0.25, columnspacing=0.9,
                     title="rule", title_fontsize=3.8095)
    leg2._legend_box.align = "left"
    ax.add_artist(leg2)
    ax.legend(handles=handles, loc="lower left", bbox_to_anchor=(0.012, 0.015), fontsize=3.5571,
              frameon=False, handletextpad=0.4)
    ax.set_xlim(0.72, 1.02)
    ax.set_ylim(0.05, 1.06)
    ax.set_xlabel("pooled precision (TP / called; author labels as reference)")
    ax.set_ylabel("Spearman rho across donors")
    ax.set_title("a  10 non-CAF units: endpoint rho vs compartment-share rho", loc="left",
                 fontsize=6.0)

    # ------------------------------------------------------------------ b
    ax = axes[1]
    width = 0.36
    xs = list(range(len(SCOPES)))
    any_pf = any(int(d["pass_fail_n"]) > 0 for d in dec)
    any_ff = any(int(d["fail_fail_n"]) > 0 for d in dec)
    assert not any_pf and not any_ff, "pass_fail / fail_fail 非零：图注与脚本需同步"

    for i, (scope, _lab) in enumerate(SCOPES):
        for j, (rdef, off, hatch) in enumerate((("endpoint", -width / 2.0, None), ("comp", width / 2.0, "//////"))):
            d = [x for x in dec if x["scope"] == scope and x["rho_def"] == rdef]
            assert len(d) == 1, (scope, rdef)
            d = d[0]
            pp, fp = int(d["pass_pass_n"]), int(d["fail_pass_n"])
            x = i + off
            ax.bar(x, pp, width=width * 0.92, color=C_GREEN, alpha=0.88,
                   edgecolor="white", label=None, zorder=2)
            ax.bar(x, fp, width=width * 0.92, bottom=pp, color=C_RED, alpha=0.88,
                   hatch=hatch, edgecolor="white", zorder=2)
            if pp:
                ax.text(x, pp / 2.0, str(pp), ha="center", va="center", color="white", fontsize=4.319)
            if fp:
                ax.text(x, pp + fp / 2.0, str(fp), ha="center", va="center", color="white", fontsize=4.319)

    ax.set_xticks(xs)
    ax.set_xticklabels([lab for _, lab in SCOPES])
    ax.set_ylim(0, 11.6)
    ax.set_ylabel("units")
    ax.set_title("b  rho x precision cells: rho line 0.85 x precision line 0.60", loc="left",
                 fontsize=6.0)
    bhandles = [
        plt.Rectangle((0, 0), 1, 1, fc=C_GREEN, alpha=0.88, ec="white", label="both lines met"),
        plt.Rectangle((0, 0), 1, 1, fc=C_RED, alpha=0.88, ec="white",
                      label="rho below line, precision at or above"),
        plt.Rectangle((0, 0), 1, 1, fc="white", ec=C_GREY, hatch="//////",
                      label="hatched: compartment-share rho"),
    ]
    ax.legend(handles=bhandles, loc="upper left", fontsize=3.6571, frameon=False)
    ax.text(0.02, 0.63, "no unit below the precision line in any bar",
            transform=ax.transAxes, fontsize=3.8095, color=C_GREY, va="top")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(FIG, "A7_second_lineage." + ext), dpi=300)
    print("wrote", os.path.join(FIG, "A7_second_lineage.png/.pdf"))


if __name__ == "__main__":
    main()
