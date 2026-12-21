# -*- coding: utf-8 -*-
"""Build the submission-format manuscript (no review header, continuous line numbers,
page numbers in the footer, no embedded figures) from the clean submission texts.

Inputs (read-only, produced by code/governance/build/40_clean_submission.py):
  manuscript/submission/05_title_page.md
  manuscript/submission/00_abstract.md
  manuscript/submission/01_main_body.md
  manuscript/submission/03_methods.md
  manuscript/submission/04_references.md
  manuscript/submission/06_declarations.md
  manuscript/submission/08_figure_legends.md   (legends + Alt text, extracted from figures/*_caption.md)
Outputs:
  Manuscript_submission_<VER>.docx / .txt   (VER = optional argv[1], default v5)
"""
import os
import re
import sys

from docx import Document
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor
from docx.table import Table
from docx.text.paragraph import Paragraph

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
REVDIR = os.path.join(ROOT, "manuscript_review")   # 交付物仍写在 manuscript_review/
SUB = os.path.join(ROOT, "manuscript", "submission")
VER = sys.argv[1] if len(sys.argv) > 1 else "v5"
OUT_DOCX = os.path.join(REVDIR, "Manuscript_submission_%s.docx" % VER)
OUT_TXT = os.path.join(REVDIR, "Manuscript_submission_%s.txt" % VER)

FONT = "Times New Roman"
BODY_PT = 12


def set_run(run, size=BODY_PT, bold=False, italic=False, font=FONT):
    run.font.name = font
    run._element.rPr.rFonts.set(qn("w:eastAsia"), font)
    run.font.size = Pt(size)
    run.bold = bold
    run.italic = italic


def add_inline(par, text, size=BODY_PT, base_bold=False, base_italic=False):
    """Render **bold**, *italic*, `code` in a paragraph."""
    tokens = re.split(r"(\*\*.+?\*\*|\*[^*\n]+?\*|`[^`\n]+?`)", text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            r = par.add_run(tok[2:-2])
            set_run(r, size, True, base_italic)
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            r = par.add_run(tok[1:-1])
            set_run(r, size, base_bold, True)
        elif tok.startswith("`") and tok.endswith("`") and len(tok) > 2:
            r = par.add_run(tok[1:-1])
            set_run(r, size - 1, base_bold, base_italic, "Courier New")
        else:
            r = par.add_run(tok)
            set_run(r, size, base_bold, base_italic)


def add_heading(doc, text, level):
    """Use Word's built-in Heading 1/2 styles (navigation pane + outline), restyled in Times New Roman."""
    p = doc.add_paragraph(style=f"Heading {level}")
    pf = p.paragraph_format
    pf.space_before = Pt(14 if level == 1 else 10)
    pf.space_after = Pt(6)
    pf.keep_with_next = True
    pf.line_spacing = 1.15
    size = 13 if level == 1 else 12
    add_inline(p, text, size=size, base_bold=True)
    for r in p.runs:
        r.font.color.rgb = RGBColor(0, 0, 0)
    return p


def add_para(doc, text, size=BODY_PT, align=None, italic=False, bold=False):
    p = doc.add_paragraph()
    pf = p.paragraph_format
    pf.line_spacing = 2.0
    pf.space_after = Pt(0)
    if align is not None:
        p.alignment = align
    add_inline(p, text, size=size, base_bold=bold, base_italic=italic)
    return p


def split_row(line):
    """Split one markdown pipe-table row into trimmed cells."""
    return [c.strip() for c in line.strip().strip("|").split("|")]


def is_md_table(lines):
    return (len(lines) >= 2
            and all(ln.lstrip().startswith("|") for ln in lines)
            and re.match(r"^\|[\s:\-|]+\|$", lines[1].strip()) is not None)


def add_table(doc, rows):
    """Render a pipe table as a real Word table (Table Grid, bold repeating header, 10 pt)."""
    ncol = max(len(r) for r in rows)
    tbl = doc.add_table(rows=len(rows), cols=ncol)
    tbl.style = "Table Grid"
    tbl.alignment = WD_TABLE_ALIGNMENT.CENTER
    tbl.autofit = True
    for i, cells in enumerate(rows):
        for j in range(ncol):
            txt = cells[j] if j < len(cells) else ""
            p = tbl.cell(i, j).paragraphs[0]
            pf = p.paragraph_format
            pf.line_spacing = 1.0
            pf.space_before = Pt(2)
            pf.space_after = Pt(2)
            add_inline(p, txt, size=10, base_bold=(i == 0))
    # repeat the header row across pages and keep rows unbroken
    trPr = tbl.rows[0]._tr.get_or_add_trPr()
    hdr = OxmlElement("w:tblHeader")
    hdr.set(qn("w:val"), "true")
    trPr.append(hdr)
    for row in tbl.rows:
        rp = row._tr.get_or_add_trPr()
        cant = OxmlElement("w:cantSplit")
        cant.set(qn("w:val"), "true")
        rp.append(cant)
    # small spacer after the table
    sp = doc.add_paragraph()
    sp.paragraph_format.space_before = Pt(0)
    sp.paragraph_format.space_after = Pt(0)
    sp.paragraph_format.line_spacing = Pt(8)
    return tbl


def render_md(doc, path):
    """Render a clean submission markdown file (headings, paragraphs, pipe tables)."""
    text = open(path, encoding="utf-8").read().replace("\r\n", "\n")
    blocks = [b.strip() for b in re.split(r"\n\s*\n", text) if b.strip()]
    for b in blocks:
        raw_lines = [ln.strip() for ln in b.split("\n") if ln.strip()]
        # drop horizontal-rule separators
        if len(raw_lines) == 1 and re.fullmatch(r"[-*_]{3,}", raw_lines[0]):
            continue
        if is_md_table(raw_lines):
            add_table(doc, [split_row(ln) for ln in raw_lines[:1] + raw_lines[2:]])
            continue
        b = " ".join(raw_lines)
        if b.startswith("### "):
            add_heading(doc, b[4:].strip(), 2)
        elif b.startswith("## "):
            add_heading(doc, b[3:].strip(), 2)
        elif b.startswith("# "):
            add_heading(doc, b[2:].strip(), 1)
        else:
            add_para(doc, b)


def parse_title_page(path):
    """Parse submission/05_title_page.md into labeled sections."""
    text = open(path, encoding="utf-8").read().replace("\r\n", "\n")
    text = re.sub(r"^#\s+Title page\s*\n", "", text)
    out = {}
    order = []
    cur = None
    for raw in text.split("\n"):
        ln = raw.rstrip()
        if not ln.strip():
            continue
        m = re.match(r"^\*\*(.+?)\*\*\s*(.*)$", ln)
        if m:
            key, rest = m.group(1).strip(), m.group(2).strip()
            cur = key
            out[cur] = [rest] if rest else []
            order.append(cur)
        elif cur:
            out[cur].append(ln.strip())
    return out, order


def add_title_page(doc):
    tp, order = parse_title_page(os.path.join(SUB, "05_title_page.md"))
    title = " ".join(tp["Title"]).strip()
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_after = Pt(18)
    p.paragraph_format.line_spacing = 1.3
    r = p.add_run(title)
    set_run(r, 15, True)

    def plain_block(key, size=12, align=WD_ALIGN_PARAGRAPH.CENTER, italic=False, label=None):
        lines = [x for x in tp.get(key, []) if x]
        if not lines:
            return
        first = (label + " " + " ".join(lines)) if label else " ".join(lines)
        add_para(doc, first, size=size, align=align, italic=italic)

    for i, key in enumerate(order):
        if key == "Title":
            continue
        if key.rstrip(":").strip() == "Keywords":
            continue  # keywords follow the abstract in the submission file
        if key == "Running title":
            plain_block(key, size=12, label="Running title:", italic=True)
            continue
        if key == "Authors":
            plain_block(key, size=12)
            doc.add_paragraph().paragraph_format.space_after = Pt(0)
            continue
        if key in ("Affiliations", "Corresponding author"):
            lines = [x for x in tp[key] if x]
            for ln in lines:
                add_para(doc, ln, size=11)
            doc.add_paragraph().paragraph_format.space_after = Pt(0)
            continue
        for ln in tp[key]:
            add_para(doc, ln, size=12)
    # page break after title page
    p = doc.add_paragraph()
    p.add_run().add_break(WD_BREAK.PAGE)
    return title


def add_line_numbers(doc):
    sect = doc.sections[0]._sectPr
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:start"), "1")
    ln.set(qn("w:restart"), "continuous")
    cols = sect.find(qn("w:cols"))
    if cols is not None:
        cols.addprevious(ln)
    else:
        sect.append(ln)


def add_footer_page_numbers(doc):
    footer = doc.sections[0].footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER

    def field(instr, placeholder="1"):
        fld = OxmlElement("w:fldSimple")
        fld.set(qn("w:instr"), instr)
        r = OxmlElement("w:r")
        t = OxmlElement("w:t")
        t.text = placeholder
        r.append(t)
        fld.append(r)
        p._p.append(fld)

    def txt(s):
        r = p.add_run(s)
        set_run(r, 10)

    txt("Page ")
    field(" PAGE ")
    txt(" of ")
    field(" NUMPAGES ")
    for r in p.runs:
        r.font.size = Pt(10)
        r.font.name = FONT


def main():
    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    sec.top_margin = sec.bottom_margin = Cm(2.54)
    sec.left_margin = sec.right_margin = Cm(2.54)

    st = doc.styles["Normal"]
    st.font.name = FONT
    st.font.size = Pt(BODY_PT)
    st.element.rPr.rFonts.set(qn("w:eastAsia"), FONT)
    st.paragraph_format.line_spacing = 2.0
    st.paragraph_format.space_after = Pt(0)

    # restyle the built-in heading styles (Times New Roman, black) while keeping outline levels
    for name, size in (("Heading 1", 13), ("Heading 2", 12)):
        hs = doc.styles[name]
        hs.font.name = FONT
        hs.font.size = Pt(size)
        hs.font.bold = True
        hs.font.color.rgb = RGBColor(0, 0, 0)
        rpr = hs.element.find(qn("w:rPr"))
        if rpr is None:
            rpr = OxmlElement("w:rPr")
            hs.element.append(rpr)
        rf = rpr.find(qn("w:rFonts"))
        if rf is None:
            rf = OxmlElement("w:rFonts")
            rpr.append(rf)
        for attr in ("w:asciiTheme", "w:hAnsiTheme", "w:eastAsiaTheme", "w:cstheme"):
            if rf.get(qn(attr)) is not None:
                del rf.attrib[qn(attr)]
        rf.set(qn("w:ascii"), FONT)
        rf.set(qn("w:hAnsi"), FONT)
        rf.set(qn("w:eastAsia"), FONT)
        col = rpr.find(qn("w:color"))
        if col is not None:
            for attr in ("w:themeColor", "w:themeShade", "w:themeTint"):
                if col.get(qn(attr)) is not None:
                    del col.attrib[qn(attr)]
            col.set(qn("w:val"), "000000")

    title = add_title_page(doc)
    order = ["00_abstract.md", "01_main_body.md", "03_methods.md",
             "04_references.md", "06_declarations.md", "08_figure_legends.md"]
    for fn in order:
        render_md(doc, os.path.join(SUB, fn))

    add_line_numbers(doc)
    add_footer_page_numbers(doc)

    cp = doc.core_properties
    cp.title = title
    cp.author = "Xiutao Lu"
    cp.subject = "Single-cell label transfer; rank correlation; annotation precision; reporting standard"
    cp.keywords = ("cell type annotation; label transfer; rank correlation; single-cell atlas; "
                   "annotation error; reporting standard")
    cp.comments = "Submission-format manuscript, continuous line numbers, page numbers."
    doc.save(OUT_DOCX)

    # plain-text twin (for grep/verification), in document order, tables as pipe rows
    lines = []
    for child in doc.element.body.iterchildren():
        if child.tag == qn("w:p"):
            t = Paragraph(child, doc).text.strip()
            if t:
                lines.append(t)
        elif child.tag == qn("w:tbl"):
            tbl = Table(child, doc)
            for row in tbl.rows:
                lines.append(" | ".join(c.text.strip() for c in row.cells))
    with open(OUT_TXT, "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("wrote", OUT_DOCX, os.path.getsize(OUT_DOCX), "bytes;",
          OUT_TXT, len(lines), "non-empty paragraphs/table rows")


if __name__ == "__main__":
    main()
