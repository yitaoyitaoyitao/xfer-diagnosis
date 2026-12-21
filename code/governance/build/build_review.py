# -*- coding: utf-8 -*-
"""Assemble a single, review-ready manuscript HTML from the frozen submission texts.

Inputs (read-only):
  Manuscript.md          merged clean submission text (abstract .. declarations)
  legends_raw.json       English figure legends extracted from figures/A*_caption.md
  figures/A*.png         publication figures
Output:
  review_draft_v5.html   (or review_draft_<VER>.html, VER = optional argv[1], default v5)
No sentence of the frozen text is rewritten; only markup is added.
"""
import html
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REVDIR = os.path.join(ROOT, "manuscript_review")   # 交付物仍写在 manuscript_review/
VER = sys.argv[1] if len(sys.argv) > 1 else "v5"
MD = os.path.join(REVDIR, "Manuscript.md")
LEG = os.path.join(REVDIR, "legends_raw.json")
OUT = os.path.join(REVDIR, "review_draft_%s.html" % VER)

SERIF = "Times New Roman, SimSun"
SANS = "Arial, SimHei"
MONO = "Consolas, Courier New"

P_STYLE = ("font-family:'%s'; font-size:11.5pt; line-height:1.55; text-align:justify; "
           "margin:0 0 8pt 0; color:#111111;" % SERIF)
H1_STYLE = ("font-family:'%s'; font-size:15pt; font-weight:bold; color:#14335C; "
            "margin:18pt 0 8pt 0;" % SANS)
H2_STYLE = ("font-family:'%s'; font-size:12.5pt; font-weight:bold; color:#1F4E79; "
            "margin:13pt 0 6pt 0;" % SANS)
H3_STYLE = ("font-family:'%s'; font-size:11.5pt; font-weight:bold; color:#1F4E79; "
            "margin:10pt 0 5pt 0;" % SANS)
TH_STYLE = ("font-family:'%s'; font-size:9.5pt; font-weight:bold; text-align:left; "
            "padding:4pt 5pt; border:0.5pt solid #9EB0C4; background:#EAF0F7;" % SERIF)
TD_STYLE = ("font-family:'%s'; font-size:9.5pt; text-align:left; padding:4pt 5pt; "
            "border:0.5pt solid #9EB0C4;" % SERIF)
CODE_STYLE = ("font-family:'%s'; font-size:10pt; color:#1B3A5C;" % MONO)


def inline(text):
    """Escape and apply inline markdown: `code`, **bold**, *italic*."""
    # protect code spans first
    codes = []

    def keep_code(m):
        codes.append(m.group(1))
        return "\x00%d\x00" % (len(codes) - 1)

    text = re.sub(r"`([^`]+)`", keep_code, text)
    text = html.escape(text, quote=False)
    text = re.sub(r"\*\*(.+?)\*\*", r"<strong>\1</strong>", text)
    text = re.sub(r"(?<![\w*])\*(?![\s*])(.+?)(?<![\s*])\*(?![\w*])", r"<em>\1</em>", text)

    def put_code(m):
        c = html.escape(codes[int(m.group(1))], quote=False)
        return '<code style="%s">%s</code>' % (CODE_STYLE, c)

    text = re.sub(r"\x00(\d+)\x00", put_code, text)
    return text


def paragraph(raw, style=P_STYLE):
    return '<p style="%s">%s</p>' % (style, inline(raw))


def table(rows):
    head = [c.strip() for c in rows[0].strip().strip("|").split("|")]
    body = []
    for r in rows[2:]:
        body.append([c.strip() for c in r.strip().strip("|").split("|")])
    out = ['<table style="border-collapse:collapse; width:100%; margin:6pt 0 10pt 0;">']
    out.append("<tr>" + "".join('<th style="%s">%s</th>' % (TH_STYLE, inline(c)) for c in head) + "</tr>")
    for r in body:
        out.append("<tr>" + "".join('<td style="%s">%s</td>' % (TD_STYLE, inline(c)) for c in r) + "</tr>")
    out.append("</table>")
    return "\n".join(out)


def md_to_html(src, first_heading_level=1):
    lines = src.split("\n")
    out = []
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i].rstrip()
        if not ln.strip():
            i += 1
            continue
        if re.fullmatch(r"-{3,}\s*", ln):
            i += 1
            continue
        m = re.match(r"^(#{1,4})\s+(.*)$", ln)
        if m:
            lvl = len(m.group(1))
            txt = m.group(2).strip()
            style = {1: H1_STYLE, 2: H2_STYLE, 3: H3_STYLE, 4: H3_STYLE}[lvl]
            out.append('<h%d style="%s">%s</h%d>' % (lvl, style, inline(txt), lvl))
            i += 1
            continue
        if ln.startswith("|"):
            block = []
            while i < n and lines[i].strip().startswith("|"):
                block.append(lines[i].rstrip())
                i += 1
            out.append(table(block))
            continue
        # plain paragraph: gather until blank line / structural line
        buf = [ln]
        i += 1
        while i < n and lines[i].strip() and not re.match(r"^(#{1,4})\s", lines[i]) \
                and not lines[i].strip().startswith("|") and not re.fullmatch(r"-{3,}\s*", lines[i].strip()):
            buf.append(lines[i].strip())
            i += 1
        out.append(paragraph(" ".join(x.strip() for x in buf)))
    return "\n".join(out)


def clean_legend(t):
    t = t.replace("\u3000", " ")
    t = t.replace(":/nprecision falls over its full range to 0.513 ,",
                  ": precision falls to 0.513,")
    t = re.sub(r"\s+([,.;:)])", r"\1", t)
    t = re.sub(r"\(\s+", "(", t)
    t = re.sub(r"\s+\)", ")", t)
    t = re.sub(r"\s+", " ", t).strip()
    # single paragraph; convert *Fig. N* markers without italic, bold handled by inline()
    return t


def main():
    raw = open(MD, encoding="utf-8").read().replace("\u3000", " ")
    front, rest = raw.split("\n# References\n", 1)
    rest = "# References\n" + rest
    # The submission text now carries a plain-text Figure legends section at the end;
    # the review HTML renders legends next to the images instead, so drop it here.
    rest_main = re.split(r"\n---\n\n# Figure legends\n|\n# Figure legends\n", rest)[0]

    title_m = re.search(r"^#\s+(.*)$", front, re.M)
    title = title_m.group(1).strip()
    body_md = front[title_m.end():].lstrip("\n")

    legends = json.load(open(LEG, encoding="utf-8"))
    figfiles = {1: "A5_benchmark.png", 2: "A1_problem.png", 3: "A2_rho_precision.png",
                4: "A3_dilution.png", 5: "A4_coupling.png", 6: "A6_workflow.png",
                7: "A7_second_lineage.png"}
    legend_html = ['<h1 style="%s">Figure legends</h1>' % H1_STYLE]
    # 图件始终读仓库根的 figures/（不再读 manuscript_review/figures/ 旧副本——
    # 2026-12-19 发现 v9 docx 内嵌的 7 张图全来自那份旧副本，与当前图/图注冲突）。
    import hashlib
    for k in sorted(figfiles):
        txt = clean_legend(legends[str(k)])
        src = os.path.join(ROOT, "figures", figfiles[k])
        assert os.path.isfile(src), src
        img_md5 = hashlib.md5(open(src, "rb").read()).hexdigest()
        print("[review] fig %d %s md5=%s" % (k, figfiles[k], img_md5))
        img = src.replace("\\", "/")
        legend_html.append(
            '<p style="text-align:center; margin:12pt 0 4pt 0;">'
            '<img src="%s" width="580" style="width:15cm; max-width:100%%;" /></p>' % img)
        legend_html.append(paragraph(txt, P_STYLE))
    legend_html = "\n".join(legend_html)

    # ---------- title page ----------
    tp = []
    tp.append('<p style="font-family:\'%s\'; font-size:9.5pt; color:#6B7A8C; text-align:center; '
              'margin:0 0 18pt 0;">MANUSCRIPT DRAFT FOR REVIEW &nbsp;|&nbsp; 21 December 2026</p>' % SANS)
    tp.append('<h1 style="font-family:\'%s\'; font-size:18pt; font-weight:bold; color:#14335C; '
              'text-align:center; line-height:1.35; margin:0 0 14pt 0;">%s</h1>'
              % (SANS, inline(title)))
    tp.append('<p style="font-family:\'%s\'; font-size:12pt; text-align:center; margin:14pt 0 3pt 0;">'
              'Xiutao Lu<sup>1</sup></p>' % SERIF)
    tp.append('<p style="font-family:\'%s\'; font-size:10pt; font-style:italic; text-align:center; '
              'margin:0 0 16pt 0;">Department of Pharmacology and Pharmacy, LKS Faculty of Medicine, The University of Hong Kong, Hong Kong SAR, China</p>' % SERIF)
    tp.append('<p style="font-family:\'%s\'; font-size:10pt; color:#4A5568; text-align:center; '
              'margin:0 0 3pt 0;">Corresponding author: Xiutao Lu &nbsp;|&nbsp; u3009052@connect.hku.hk &nbsp;|&nbsp; ORCID: 0009-0001-0235-6057</p>' % SERIF)
    tp.append('<p style="font-family:\'%s\'; font-size:10pt; color:#4A5568; text-align:center; '
              'margin:0 0 18pt 0;">Code and archived tables: '
              'https://github.com/yitaoyitaoyitao/xfer-diagnosis &nbsp;|&nbsp; '
              'doi:10.5281/zenodo.25313950</p>' % SERIF)
    titlepage = "\n".join(tp)

    html_doc = """<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<meta name="docx-page-size" content="A4" />
<title>%s</title>
<style>
@page { margin: 2.4cm 2.2cm 2.4cm 2.2cm; }
</style>
</head>
<body>
%s
%s
%s
%s
</body>
</html>
""" % (html.escape(title), titlepage, md_to_html(body_md), legend_html, md_to_html(rest_main))
    with open(OUT, "w", encoding="utf-8") as f:
        f.write(html_doc)
    words = len(re.findall(r"\S+", re.sub(r"<[^>]+>", " ", titlepage + md_to_html(body_md) + legend_html + md_to_html(rest_main))))
    print("wrote", OUT, os.path.getsize(OUT), "bytes; approx words", words)


if __name__ == "__main__":
    main()
