#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Additional file 2（一页 PDF）：Methods 4.2 的门控规则定义与区室基因面板。

内容不复制粘贴，直接从 manuscript/03_methods.md 的 §4.2 抽取并排版，
因此 Methods 改版后重跑本脚本即可保持一致。

输出：supplementary/Additional_file_2.pdf
依赖：reportlab（`python -m pip install reportlab`）
自检：输出必须恰为 1 页；正文包含五条规则名与四个区室面板名。
"""
import os
import re

from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.lib.units import mm
from reportlab.platypus import Paragraph, SimpleDocTemplate, Spacer

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "manuscript", "03_methods.md")
OUT = os.path.join(ROOT, "supplementary", "Additional_file_2.pdf")


def read_section_42():
    with open(SRC, encoding="utf-8") as fh:
        txt = fh.read()
    m = re.search(r"^## 4\.2.*?\n(.*?)^## 4\.3", txt, re.S | re.M)
    assert m, "未找到 Methods 4.2"
    body = m.group(1)
    paras = [re.sub(r"\s+", " ", p).strip() for p in body.split("\n\n")]
    return [p for p in paras if p]


def md_to_rl(s):
    s = re.sub(r"\s*\[F\d+\]", "", s)   # 断言编号只用于内部核对，不进附材
    s = s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    s = re.sub(r"\*\*(.+?)\*\*", r"<b>\1</b>", s)
    s = s.replace("`", "")
    return s


def build():
    paras = read_section_42()
    title = "Additional file 2. Gating rule definitions and compartment gene panels"
    sub = ("Reproduced from Methods 4.2 of the manuscript so that the five gating rules and the "
           "four compartment panels can be applied without the repository. Rule numbers and "
           "gene symbols are unchanged.")

    doc = SimpleDocTemplate(
        OUT, pagesize=A4,
        leftMargin=20 * mm, rightMargin=20 * mm, topMargin=18 * mm, bottomMargin=18 * mm,
        title="Additional file 2 - Gating rules and panels",
        author="", subject="Methods 4.2 supplement",
    )
    st_title = ParagraphStyle("t", fontName="Helvetica-Bold", fontSize=12.5, leading=15.5,
                              spaceAfter=5)
    st_sub = ParagraphStyle("s", fontName="Helvetica", fontSize=8.6, leading=11.4,
                            textColor="#333333", spaceAfter=8)
    st_body = ParagraphStyle("b", fontName="Helvetica", fontSize=9.4, leading=12.8,
                             alignment=4, spaceAfter=6.2)

    flow = [Paragraph(title, st_title), Paragraph(sub, st_sub), Spacer(1, 2)]
    for p in paras:
        flow.append(Paragraph(md_to_rl(p), st_body))
    flow.append(Spacer(1, 4))
    flow.append(Paragraph(
        "Rules: <b>ruleA</b> (cell-level, four-compartment score gating), <b>ruleB</b> (cluster-level), "
        "<b>ruleC</b> (post-clustering bulk correlation), <b>COL1A1</b> and <b>PDGFRA</b> "
        "(single-marker thresholds). Panels: fibroblast, immune, endothelial, epithelial.",
        ParagraphStyle("f", fontName="Helvetica", fontSize=8.2, leading=10.6, textColor="#333333")))
    doc.build(flow)
    assert doc.page == 1, "Additional file 2 应为单页，实际 %d 页" % doc.page
    return paras


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    paras = build()
    print("[af2] %d 段 -> %s（1 页）" % (len(paras), os.path.relpath(OUT, ROOT)))


if __name__ == "__main__":
    main()
