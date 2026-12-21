#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Supplementary Figure S1 (Additional file 7): null cohorts (old Fig. 4e).

v45 (2026-12-21): the null-cohort panel was moved out of the main coupling figure
(now Fig. 5, panels a-d,e) into a standalone supplementary figure.  Reads only the
frozen table results/coupling/null_fpr.csv (no simulation is re-run).

Outputs:
  figures/S1_null_cohorts.png / .pdf
  supplementary/Additional_file_7.pdf  (figure + legend; [Fn] tags stripped)
"""
import io
import os
import re
import textwrap

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "coupling")
FIG = os.path.join(ROOT, "figures")
SUP = os.path.join(ROOT, "supplementary")

C_BLUE, C_GREEN, C_GREY = "#2f6db5", "#3f8f5b", "#8a8f98"

plt.rcParams.update({
    "font.size": 7.0, "pdf.fonttype": 42, "ps.fonttype": 42,
    "axes.unicode_minus": False, "lines.linewidth": 0.9,
    "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
})


def legend_text():
    p = os.path.join(FIG, "S1_caption.md")
    s = io.open(p, encoding="utf-8").read()
    m = re.search(r"^## 图注（English[^\n]*\n(.*?)(?=^## |\Z)", s, re.S | re.M)
    assert m, "S1_caption.md 缺英文图注"
    sec = m.group(1).strip()
    legend = sec.split("**Alt text:**")[0].strip()
    legend = re.sub(r"\s*\[F\d+\]", "", legend)
    return " ".join(legend.split())


def make_figure():
    df = pd.read_csv(os.path.join(RES, "null_fpr.csv"))
    n76 = df[df.cohort == "GSE176078"].reset_index(drop=True)
    n98 = df[df.cohort == "GSE198732"].reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(6.0, 3.0))
    fig.subplots_adjust(left=0.105, right=0.985, top=0.88, bottom=0.30)
    for cur, col, mk, nm in ((n76, C_BLUE, "o", "GSE176078"),
                             (n98, C_GREEN, "s", "GSE198732")):
        ax.plot(cur.beta, 100 * cur.rho_pass, "-", marker=mk, ms=4.0, lw=1.0, color=col,
                label="%s: rho >= 0.85" % nm)
    for cur, col, mk, nm in ((n76, C_BLUE, "o", "GSE176078"),
                             (n98, C_GREEN, "s", "GSE198732")):
        ax.plot(cur.beta, 100 * cur.fpr_ep, ":", marker=mk, ms=3.2, mfc="none", lw=0.9,
                color=col, label="%s: endpoint p < 0.05" % nm)
    ax.axhline(5.0, color=C_GREY, lw=0.7, ls="--")
    ax.text(1.03, 6.2, "nominal 5%", ha="right", va="bottom", fontsize=6.3, color=C_GREY)
    ax.text(1.03, 86.0, "share test: 0% at all beta", ha="right", va="bottom",
            fontsize=6.3, color="#555555")
    ax.set_xlabel("Coupling beta (true group difference = 0 by design)")
    ax.set_ylabel("Share of simulated cohorts (%)")
    ax.set_xlim(-1.05, 1.05)
    ax.set_ylim(0, 104)
    ax.set_title("Null cohorts: rho stays high, tests do not false-reject",
                 loc="left", fontsize=8.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=6.1,
              frameon=False, handlelength=2.0, columnspacing=1.4, labelspacing=0.3)
    ax.grid(alpha=0.16, lw=0.5)
    for ext in (".png", ".pdf"):
        fig.savefig(os.path.join(FIG, "S1_null_cohorts" + ext), dpi=300,
                    bbox_inches="tight")
    return fig


def make_pdf(fig):
    from matplotlib.backends.backend_pdf import PdfPages
    legend = legend_text()
    out = os.path.join(SUP, "Additional_file_7.pdf")
    os.makedirs(SUP, exist_ok=True)
    with PdfPages(out) as pdf:
        pdf.savefig(fig, bbox_inches="tight")
        pg = plt.figure(figsize=(8.27, 11.69))
        pg.text(0.10, 0.955, "Additional file 7", fontsize=13, fontweight="bold",
                va="top", ha="left")
        pg.text(0.10, 0.925, "Supplementary Figure S1 (Fig. S1)", fontsize=11,
                va="top", ha="left")
        wrapped = textwrap.fill(legend, width=95)
        pg.text(0.10, 0.892, wrapped, fontsize=8.6, va="top", ha="left",
                linespacing=1.5)
        pdf.savefig(pg)
        plt.close(pg)
    return out


def main():
    fig = make_figure()
    out = make_pdf(fig)
    plt.close(fig)
    print("[S1] wrote", os.path.join(FIG, "S1_null_cohorts.png/.pdf"))
    print("[S1] wrote", out, os.path.getsize(out), "bytes")


if __name__ == "__main__":
    main()
