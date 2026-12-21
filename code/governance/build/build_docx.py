# -*- coding: utf-8 -*-
"""Build Manuscript_review_draft_<VER>.docx (and .txt) from review_draft_<VER>.html.

Used after a manual edit of the manuscript sources has been re-rendered to HTML
by build_review.py.  Word COM is not required: python-docx reconstructs the
heading / paragraph / table / figure structure directly from the HTML.
"""
import html
import os
import re
import sys
from html.parser import HTMLParser

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REVDIR = os.path.join(ROOT, "manuscript_review")   # 交付物仍写在 manuscript_review/
VER = sys.argv[1] if len(sys.argv) > 1 else "v5"
SRC = os.path.join(REVDIR, "review_draft_%s.html" % VER)
OUT_DOCX = os.path.join(REVDIR, "Manuscript_review_draft_%s.docx" % VER)
OUT_TXT = os.path.join(REVDIR, "Manuscript_review_draft_%s.txt" % VER)

SERIF = "Times New Roman"


class Node:
    def __init__(self, tag, attrs=None):
        self.tag = tag
        self.attrs = dict(attrs or {})
        self.children = []

    def text(self):
        out = []
        for c in self.children:
            if isinstance(c, str):
                out.append(c)
            else:
                out.append(c.text())
        return "".join(out)


VOID = {"img", "br", "meta", "link", "hr"}


class TreeBuilder(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.root = Node("root")
        self.stack = [self.root]

    def handle_starttag(self, tag, attrs):
        n = Node(tag, attrs)
        self.stack[-1].children.append(n)
        if tag not in VOID:
            self.stack.append(n)

    def handle_endtag(self, tag):
        for i in range(len(self.stack) - 1, 0, -1):
            if self.stack[i].tag == tag:
                del self.stack[i:]
                break

    def handle_data(self, data):
        self.stack[-1].children.append(data)


def find(node, tag):
    out = []
    for c in node.children:
        if isinstance(c, Node):
            if c.tag == tag:
                out.append(c)
            out.extend(find(c, tag))
    return out


def col(s):
    return RGBColor(int(s[1:3], 16), int(s[3:5], 16), int(s[5:7], 16))


def set_run(run, size=None, bold=False, italic=False, color=None, font=SERIF, sup=False):
    run.font.name = font
    run._element.rPr.rFonts.set(qn("w:eastAsia"), font)
    run.font.size = Pt(size) if size else None
    run.bold = bold
    run.italic = italic
    if color:
        run.font.color.rgb = col(color)
    if sup:
        run.font.superscript = True


def add_inline(par, node, base_size=11.5, base_color="111111", bold=False, italic=False):
    for c in node.children:
        if isinstance(c, str):
            txt = re.sub(r"[\t\r\n]+", " ", c)
            if not txt:
                continue
            r = par.add_run(txt)
            set_run(r, base_size, bold, italic, base_color)
        elif c.tag == "br":
            par.add_run().add_break()
        elif c.tag == "img":
            continue
        elif c.tag == "strong":
            add_inline(par, c, base_size, base_color, True, italic)
        elif c.tag == "em":
            add_inline(par, c, base_size, base_color, bold, True)
        elif c.tag == "code":
            txt = c.text()
            r = par.add_run(txt)
            set_run(r, base_size - 1.5, bold, italic, "1B3A5C", "Consolas")
        elif c.tag == "sup":
            txt = c.text()
            r = par.add_run(txt)
            set_run(r, base_size, bold, italic, base_color, sup=True)
        elif c.tag in ("span", "a"):
            add_inline(par, c, base_size, base_color, bold, italic)
        else:
            add_inline(par, c, base_size, base_color, bold, italic)


HEAD_STYLE = {
    "h1": (15, "14335C", 16, 8),
    "h2": (12.5, "1F4E79", 12, 6),
    "h3": (11.5, "1F4E79", 10, 5),
    "h4": (11.5, "1F4E79", 10, 5),
}


def blocks_of(body):
    return [c for c in body.children if isinstance(c, Node)]


def main():
    raw = open(SRC, encoding="utf-8").read()
    tb = TreeBuilder()
    tb.feed(raw)
    bodies = find(tb.root, "body")
    body = bodies[0] if bodies else tb.root
    blocks = blocks_of(body)

    doc = Document()
    doc.core_properties.author = "Xiutao Lu"
    doc.core_properties.last_modified_by = "Xiutao Lu"
    doc.core_properties.title = ("High donor-level rank concordance can conceal annotation error "
                                 "and quantitative bias in single-cell compartments")
    doc.core_properties.comments = "Manuscript draft for review, with embedded figures."
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.top_margin = sec.bottom_margin = Cm(2.4)
    sec.left_margin = sec.right_margin = Cm(2.2)

    st = doc.styles["Normal"]
    st.font.name = SERIF
    st.font.size = Pt(11.5)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), SERIF)
    st.paragraph_format.line_spacing = 1.25
    st.paragraph_format.space_after = Pt(6)

    txt_lines = []
    title_done = False
    for b in blocks:
        tag = b.tag
        if tag in HEAD_STYLE:
            size, color, before, after = HEAD_STYLE[tag]
            text = b.text().strip()
            p = doc.add_paragraph()
            if tag == "h1" and not title_done:
                title_done = True
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                pf = p.paragraph_format
                pf.space_before = Pt(0)
                pf.space_after = Pt(12)
                r = p.add_run(text)
                set_run(r, 18, True, False, "14335C", "Arial")
                p.paragraph_format.line_spacing = 1.3
                txt_lines.append(text)
                continue
            pf = p.paragraph_format
            pf.space_before = Pt(before)
            pf.space_after = Pt(after)
            pf.keep_with_next = True
            r = p.add_run(text)
            set_run(r, size, True, False, color, "Arial")
            txt_lines.append(text)
            continue
        if tag == "p":
            imgs = find(b, "img")
            if imgs and not b.text().strip():
                for im in imgs:
                    p = doc.add_paragraph()
                    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
                    src = im.attrs.get("src", "")
                    if os.path.exists(src):
                        p.add_run().add_picture(src, width=Cm(15))
                continue
            style = b.attrs.get("style", "")
            centered = "text-align:center" in style or "text-align: center" in style
            p = doc.add_paragraph()
            if centered:
                p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            # title-page small grey paragraphs
            grey = "#6B7A8C" in style or "#4A5568" in style
            size = 9.5 if grey else 11.5
            color = "6B7A8C" if "#6B7A8C" in style else ("4A5568" if "#4A5568" in style else "111111")
            if "9.5pt" in style:
                size = 9.5
            add_inline(p, b, base_size=size, base_color=color)
            t = re.sub(r"\s+", " ", b.text()).strip()
            if t:
                txt_lines.append(t)
            continue
        if tag == "table":
            trs = [n for n in b.children if isinstance(n, Node) and n.tag == "tr"]
            if not trs:
                continue
            # rows may be nested in thead/tbody
            if not trs:
                trs = find(b, "tr")
            rows = []
            for tr in trs:
                cells = [c for c in tr.children if isinstance(c, Node) and c.tag in ("th", "td")]
                rows.append(cells)
            if not rows:
                continue
            ncol = max(len(r) for r in rows)
            table = doc.add_table(rows=len(rows), cols=ncol)
            table.style = "Table Grid"
            for i, row in enumerate(rows):
                for j in range(ncol):
                    cell = table.cell(i, j)
                    cell.text = ""
                    par = cell.paragraphs[0]
                    par.paragraph_format.space_after = Pt(0)
                    if j < len(row):
                        is_head = row[j].tag == "th"
                        add_inline(par, row[j], base_size=9.5, base_color="111111", bold=is_head)
                txt_lines.append(" | ".join(c.text().strip() for c in row))
            p = doc.add_paragraph()
            p.paragraph_format.space_after = Pt(4)
            continue

    doc.save(OUT_DOCX)

    # 自检：内嵌图件必须与仓库根 figures/ 的当前 PNG 逐字节一致（防再次嵌入旧副本）
    import hashlib
    import zipfile
    fig_names = ["A5_benchmark.png", "A1_problem.png", "A2_rho_precision.png",
                 "A3_dilution.png", "A4_coupling.png", "A6_workflow.png",
                 "A7_second_lineage.png"]
    want = {"image%d.png" % i: hashlib.md5(
        open(os.path.join(ROOT, "figures", name), "rb").read()).hexdigest()
        for i, name in enumerate(fig_names, 1)}
    with zipfile.ZipFile(OUT_DOCX) as z:
        media = sorted(n for n in z.namelist() if n.startswith("word/media/"))
        assert len(media) == 7, media
        for n in media:
            base = os.path.basename(n)
            got = hashlib.md5(z.read(n)).hexdigest()
            assert base in want and got == want[base], (base, got, want.get(base))
    print("[docx] embedded figures match figures/ md5 (7/7)")

    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(txt_lines) + "\n")
    print("wrote", OUT_DOCX, os.path.getsize(OUT_DOCX), "bytes;", OUT_TXT, len(txt_lines), "lines")


if __name__ == "__main__":
    main()
