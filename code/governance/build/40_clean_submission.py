#!/usr/bin/env python
"""Build clean submission-ready texts from manuscript/*.md (read-only sources).

Outputs to manuscript/submission/:
  00_abstract.md, 01_main_body.md, 03_methods.md, 04_references.md,
  05_title_page.md, 06_declarations.md, 07_cover_letter.md, Manuscript.md

Stripping rules: remove internal [Fn] check tags, blockquote meta notes, Chinese
internal notes/sections (writing self-check, Chinese parallel text, audit tables),
and convert rho -> ρ, >= -> ≥, leading numeric minus -> −. R2 is NOT converted: it is
the R2 reporting item and part of gene symbols (FCER2, CR2), while R² is already written as such in sources.
Placeholders ⟨…⟩ that require the authors are kept verbatim.
"""
import pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parents[3]   # code/governance/build/40_clean_submission.py -> 仓库根
MAN = ROOT / "manuscript"
OUT = MAN / "submission"


def strip_f(s):
    return re.sub(r"[ \t]*\[F\d+\]", "", s)


def symbols(s):
    s = re.sub(r"\brho\b", "ρ", s)
    s = s.replace(">=", "≥")
    s = re.sub(r"(?<=[\s(])-(?=\d)", "−", s)
    return s


def clean_common(s):
    s = symbols(strip_f(s))
    s = re.sub(r"\s+([,.;:])", r"\1", s)
    return s


# Display order of the seven main figures (v45 renumbering: old Fig. 5 -> new Fig. 1,
# old Fig. 1-4 -> new Fig. 2-5; assets keep their A-prefixed filenames).
FIG_ORDER = [5, 1, 2, 3, 4, 6, 7]


def build_legends():
    """Extract English figure legends (+ alt text) from figures/A*_caption.md, in display order."""
    out = []
    for i in FIG_ORDER:
        p = ROOT / "figures" / f"A{i}_caption.md"
        t = p.read_text(encoding="utf-8").replace("\r\n", "\n")
        m = re.search(r"^## 图注（English，投稿用）\s*\n(.*?)(?=^## |\Z)", t, re.S | re.M)
        assert m, p
        sec = m.group(1).strip()
        am = re.search(r"\*\*Alt text:\*\*\s*(.*)", sec, re.S)
        if am:
            legend_part = sec[:am.start()].strip()
            alt = "**Alt text:** " + re.sub(r"\s+", " ", am.group(1)).strip()
        else:
            legend_part, alt = sec, None
        legend = re.sub(r"\s+", " ", clean_common(legend_part)).strip()
        assert legend and not cjk(legend), (i, legend[:60])
        out.append(legend)
        if alt:
            out.append(re.sub(r"\s+", " ", clean_common(alt)).strip())
    return "\n\n".join(out) + "\n"


def no_bq(s):
    out = [ln for ln in s.splitlines() if not ln.lstrip().startswith(">")]
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out)).strip() + "\n"


def cjk(s):
    return bool(re.search(r"[\u4e00-\u9fff]", s))


def build_abstract():
    s = (MAN / "00_abstract_v1.md").read_text(encoding="utf-8")
    m = re.search(r"## 英文稿\n\n(.*?)\n\*\*Keywords:\*\*(.*?)\n---", s, re.S)
    paras = [re.sub(r"\s+", " ", p).strip() for p in clean_common(m.group(1).strip()).split("\n\n")]
    body = "\n\n".join(p for p in paras if p)
    kw = re.sub(r"\s+", " ", m.group(2)).strip()
    return "# Abstract\n\n" + body + "\n\n**Keywords:** " + kw + "\n", body, kw


# ---- 01 main body
s01 = (MAN / "01_main_body.md").read_text(encoding="utf-8")
s01 = clean_common(no_bq(s01))

# ---- 03 methods (drop the two blockquote meta lines at top)
s03 = (MAN / "03_methods.md").read_text(encoding="utf-8")
s03 = clean_common(no_bq(s03))

# ---- 04 references: entries 1..37, merge sections, strip Chinese parentheticals
s04 = (MAN / "04_references.md").read_text(encoding="utf-8")
block = s04[s04.index("## 主要文献"): s04.index("\n---\n\n## 引用位置")]
block = re.sub(r"(?m)^## .*(?:\n|$)", "", block)
entries = re.split(r"(?m)^(\d{1,2})\.\s+", block)[1:]
pairs = list(zip(map(int, entries[0::2]), entries[1::2]))
assert [n for n, _ in pairs] == list(range(1, 42)), [n for n, _ in pairs]
ref_lines = []
for n, txt in pairs:
    t = re.sub(r"（[^）]*）", "", txt, flags=re.S)       # full-width Chinese annotations
    t = re.sub(r"\s+", " ", t).strip()
    assert not cjk(t), (n, t)
    ref_lines.append(f"{n}. {t}")
s04 = "# References\n\n" + "\n\n".join(ref_lines) + "\n"

# ---- 05 title page
abs_txt, _, kw = build_abstract()
s05 = f"""# Title page

**Title**

High donor-level rank concordance can conceal annotation error and quantitative bias in single-cell compartments

**Running title:** Rank concordance conceals annotation error

**Authors**

Xiutao Lu¹

**Affiliations**

¹ Department of Pharmacology and Pharmacy, LKS Faculty of Medicine, The University of Hong Kong, L02-44, 2/F, Laboratory Block, 21 Sassoon Road, Pokfulam, Hong Kong SAR, China

**Corresponding author**

Xiutao Lu
Department of Pharmacology and Pharmacy, LKS Faculty of Medicine
The University of Hong Kong
L02-44, 2/F, Laboratory Block
21 Sassoon Road, Pokfulam
Hong Kong SAR, China
Tel: +86 199 6267 5586
Email: u3009052@connect.hku.hk
ORCID: https://orcid.org/0009-0001-0235-6057

**Keywords:**{kw}
"""

# ---- 06 declarations (clean, meta blocks removed; placeholders kept)
s06 = """# Declarations

## Ethics approval and consent to participate

Not applicable. This study re-analyses publicly available, de-identified single-cell datasets. No new
human participants or animals were involved, and no new specimens were collected. The original studies'
ethics approvals and consent procedures are reported in the source publications cited in Methods 4.1 and 4.7
(refs [14]–[18], [40], [41]).

## Consent for publication

Not applicable. No individual-level identifying information is reported.

## Availability of data and materials

All datasets analysed are public and are cited in Methods 4.1 and 4.7 with their dataset identifiers
(CELLxGENE dataset identifiers `05a8c945` = `4a8b9568-965e-46b8-a427-baab6bf018e5`,
`01ff5cf0` = `229e74ee-9b3e-4ab2-bddb-9eccbac85b48`, `31f657dc` = `30747cff-bc75-41f1-8d64-e6144075ff5a`,
`CZI_TNBC101` = `af8c4fce-4c63-4671-b339-91a383cf36f6`; GEO series `GSE176078`, `GSE198732`;
second-lineage files pinned by CELLxGENE dataset versions `08648660-9898-4644-a9a1-ff3a159a0041`
and `1e44db10-b572-46cc-adae-dcc7acd44ca6`). No new data were generated.

Derived tables and supplementary figure supporting every number in the text are provided as Additional files 1–7 (Section 5.1).
The analysis code is plain Python and is openly available at
https://github.com/yitaoyitaoyitao/xfer-diagnosis (code commit ⟨to be inserted at submission⟩); the
earlier release v1.1.0 is archived at Zenodo (DOI: 10.5281/zenodo.25313950; concept DOI for all versions:
10.5281/zenodo.25238310), and the revision analysed here at doi:⟨Zenodo DOI for this revision⟩. Raw
input data (~43 GB) and intermediate `.h5ad`
files are not redistributed; download links and checksums are given in the repository README.

## Competing interests

The author declares that they have no competing interests.

## Funding

This work received no specific grant from any funding agency in the public, commercial, or
not-for-profit sectors.

## Authors' contributions

Xiutao Lu conceived and designed the study, curated the public datasets, performed the analyses,
developed the code, prepared the figures, interpreted the results, and wrote and revised the manuscript.
The author read and approved the final manuscript.

CRediT roles: Conceptualization, Data curation, Formal analysis, Investigation, Methodology, Software,
Validation, Visualization, Writing – original draft, Writing – review & editing.

## Acknowledgements

The author thanks the authors of the source cohorts and datasets for making their annotations and count
matrices publicly available, and the CELLxGENE and GEO teams for data curation.

## Use of large language models

WorkBuddy (an AI agent harness) and the DeepSeek model were used to assist with code development and
debugging and with language editing of the manuscript. All numerical results were produced by the
analysis scripts described in Methods 4.6 and verified against the recorded output tables; no numerical
value in the text was generated by a language model. The author reviewed all AI-assisted output and takes
full responsibility for the content.
"""

# ---- 07 cover letter
s07 = (MAN / "07_cover_letter.md").read_text(encoding="utf-8")
s07 = s07[:s07.index("---\n\n## 内部自查")].rstrip() + "\n"
s07 = no_bq(s07)
s07 = s07.replace("an\n**non-identifiability", "a\n**non-identifiability")
s07 = s07.replace("an **non-identifiability", "a **non-identifiability")
s07 = re.sub(r"`[^`]+`", "", s07)  # internal file references
s07 = re.sub(r"（据 [^）]*）", "", s07)
s07 = clean_common(s07)
assert "内部自查" not in s07 and not cjk(s07), "cover letter still has internal text"
s07 = s07.lstrip()
s07 = s07.replace("---\n\nDear Editors", "Dear Editors", 1)

# ---- combined manuscript
abstract_body = build_abstract()[0]
legend_text = "# Figure legends\n\n" + build_legends()
combined = (
    "# High donor-level rank concordance can conceal annotation error and quantitative bias in single-cell compartments\n\n"
    + abstract_body.replace("# Abstract\n\n", "## Abstract\n\n", 1)
    + "\n---\n\n" + s01 + "\n---\n\n" + s03 + "\n---\n\n" + s04 + "\n---\n\n" + s06
    + "\n---\n\n" + legend_text
)

OUT.mkdir(exist_ok=True)
files = {
    "00_abstract.md": abstract_body,
    "01_main_body.md": s01,
    "03_methods.md": s03,
    "04_references.md": s04,
    "05_title_page.md": s05,
    "06_declarations.md": s06,
    "07_cover_letter.md": s07,
    "08_figure_legends.md": legend_text,
    "Manuscript.md": combined,
}
for name, text in files.items():
    (OUT / name).write_text(text, encoding="utf-8")

# ---- self-checks
words = len(re.findall(r"\S+", re.sub(r"\*\*(Background|Results|Conclusions)\.\*\*", "", re.sub(r"^# Abstract\s*", "", abstract_body.split("**Keywords:**")[0]))))
assert words <= 250, f"abstract too long for Genome Biology Research (<=250): {words}"
words_labeled = len(re.findall(r"\S+", re.sub(r"^# Abstract\s*", "", abstract_body.split("**Keywords:**")[0])))
assert words_labeled <= 250, f"abstract with section labels too long (<=250): {words_labeled}"
for name, text in files.items():
    assert not re.search(r"\[F\d+\]", text), f"[Fn] left in {name}"
    assert not any(ln.lstrip().startswith(">") for ln in text.splitlines()), f"blockquote left in {name}"
    assert "写作自检" not in text, f"self-check section left in {name}"
    if name not in ("05_title_page.md", "06_declarations.md", "07_cover_letter.md"):
        assert not cjk(text), f"CJK left in {name}"
print(f"[clean] abstract words = {words} without labels / {words_labeled} with labels (<=250); references = {len(pairs)}")
for name in files:
    print(f"[clean] wrote manuscript/submission/{name} ({(OUT / name).stat().st_size} bytes)")
print("[clean] all assertions passed")
