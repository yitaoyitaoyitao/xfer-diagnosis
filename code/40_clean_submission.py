#!/usr/bin/env python
"""Build clean submission-ready texts from manuscript/*.md (read-only sources).

Outputs to manuscript/submission/:
  00_abstract.md, 01_main_body.md, 03_methods.md, 04_references.md,
  05_title_page.md, 06_declarations.md, 07_cover_letter.md, Manuscript.md

Stripping rules: remove internal [Fn] check tags, blockquote meta notes, Chinese
internal notes/sections (writing self-check, Chinese parallel text, audit tables),
and convert rho -> ρ, R2 -> R², >= -> ≥, leading numeric minus -> −.
Placeholders ⟨…⟩ that require the authors are kept verbatim.
"""
import pathlib, re, sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
MAN = ROOT / "manuscript"
OUT = MAN / "submission"


def strip_f(s):
    return re.sub(r"[ \t]*\[F\d+\]", "", s)


def symbols(s):
    s = re.sub(r"\brho\b", "ρ", s)
    s = s.replace("R2", "R²").replace(">=", "≥")
    s = re.sub(r"(?<=[\s(])-(?=\d)", "−", s)
    return s


def clean_common(s):
    s = symbols(strip_f(s))
    s = re.sub(r"\s+([,.;:])", r"\1", s)
    return s


def build_legends():
    """Extract English figure legends (+ alt text) from figures/A*_caption.md."""
    out = []
    for i in range(1, 7):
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

# ---- 04 references: entries 1..25, merge sections, strip Chinese parentheticals
s04 = (MAN / "04_references.md").read_text(encoding="utf-8")
block = s04[s04.index("## 主要文献"): s04.index("\n---\n\n## 引用位置")]
block = re.sub(r"(?m)^## .*(?:\n|$)", "", block)
entries = re.split(r"(?m)^(\d{1,2})\.\s+", block)[1:]
pairs = list(zip(map(int, entries[0::2]), entries[1::2]))
assert [n for n, _ in pairs] == list(range(1, 26)), [n for n, _ in pairs]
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

A rank correlation above threshold does not certify that an annotated compartment is fit for quantitative use

**Running title:** No cheap certificate for compartment transfer

**Authors**

Xiutao Lu¹, ⟨Author 2 given name family name⟩¹, ⟨Author 3 given name family name⟩², …

**Affiliations**

¹ ⟨Department⟩, The University of Hong Kong, Hong Kong, China
² ⟨Department, Institution, City, Country⟩

**Corresponding author**

⟨Name⟩
⟨Department, Institution⟩
⟨Street address, City, Postcode, Country⟩
Tel: ⟨+86 …⟩
Email: ⟨…⟩
ORCID: ⟨0000-0000-0000-0000⟩

**Keywords:**{kw}
"""

# ---- 06 declarations (clean, meta blocks removed; placeholders kept)
s06 = """# Declarations

## Ethics approval and consent to participate

Not applicable. This study re-analyses publicly available, de-identified single-cell datasets. No new
human participants or animals were involved, and no new specimens were collected. The original studies'
ethics approvals and consent procedures are reported in the source publications cited in Methods 4.1
(refs [14]–[18]).

## Consent for publication

Not applicable. No individual-level identifying information is reported.

## Availability of data and materials

All datasets analysed are public and are cited in Methods 4.1 with their accession identifiers
(CELLxGENE collection IDs `05a8c945`, `01ff5cf0`, `31f657dc`, `CZI_TNBC101`; GEO series `GSE176078`,
`GSE198732`). No new data were generated.

Derived tables supporting every number in the text are provided as Additional files 1–5 (Methods 5.1).
The analysis code is plain Python and is openly available at
https://github.com/yitaoyitaoyitao/xfer-diagnosis, archived at Zenodo (DOI: 10.5281/zenodo.25313950;
concept DOI for all versions: 10.5281/zenodo.25238310). Raw input data (~43 GB) and intermediate `.h5ad`
files are not redistributed; download links and checksums are given in the repository README.

## Competing interests

⟨To be completed by the authors: competing interests statement.⟩

## Funding

⟨To be completed by the authors: funding statement.⟩

## Authors' contributions

⟨To be completed by the authors: CRediT author contributions.⟩

## Acknowledgements

We thank the authors of the six source cohorts for making their annotations and count matrices publicly
available, and the CELLxGENE and GEO teams for data curation.

## Use of large language models

⟨To be completed by the authors: state whether generative AI tools were used for writing or code, and how
the numerical results were verified.⟩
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
    "# A rank correlation above threshold does not certify that an annotated compartment is fit for quantitative use\n\n"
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
for name, text in files.items():
    assert not re.search(r"\[F\d+\]", text), f"[Fn] left in {name}"
    assert not any(ln.lstrip().startswith(">") for ln in text.splitlines()), f"blockquote left in {name}"
    assert "写作自检" not in text, f"self-check section left in {name}"
    if name not in ("05_title_page.md", "06_declarations.md", "07_cover_letter.md"):
        assert not cjk(text), f"CJK left in {name}"
print(f"[clean] abstract words = {words} (<=250); references = {len(pairs)}")
for name in files:
    print(f"[clean] wrote manuscript/submission/{name} ({(OUT / name).stat().st_size} bytes)")
print("[clean] all assertions passed")
