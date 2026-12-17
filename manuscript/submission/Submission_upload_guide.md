# Submission upload guide (v4, 2026-12-17)

Target journal: **Genome Biology** (Research article).

## 1. Main manuscript file

| Item | File |
|---|---|
| Main manuscript (submission layout) | `manuscript_review/Manuscript_submission_v4.docx` |
| Plain-text twin (search/verify) | `manuscript_review/Manuscript_submission_v4.txt` |
| Cover letter (source text) | `manuscript/submission/07_cover_letter.md` |

`Manuscript_submission_v4.docx` contains, in order: title page → abstract + keywords → main text
(sections 1–6) → references → declarations → Figure legends (including `Alt text:` for all six
figures). It has **no review header, no embedded figures**, continuous line numbers and a
"Page X of Y" footer. Placeholders `⟨…⟩` for authors, affiliations, corresponding author and the
four declaration statements remain to be filled by the authors before upload.

Assembled from `manuscript/submission/00_abstract.md`, `01_main_body.md`, `03_methods.md`,
`04_references.md`, `06_declarations.md`, `08_figure_legends.md` and `05_title_page.md`
(regenerate with `python code/40_clean_submission.py && python manuscript_review/build_submission.py`).

## 2. Figures (upload separately as Figure 1–6)

PDF is the vector version (preferred); PNG is the 300–320 dpi preview. Both are byte-identical
copies of the frozen `figures/A*.{pdf,png}` files.

| Upload name | PDF | PNG | Source (frozen) |
|---|---|---|---|
| Figure 1 | `figures_upload/Figure_1.pdf` | `figures_upload/Figure_1.png` | `figures/A1_problem.*` — `A1_caption.md` |
| Figure 2 | `figures_upload/Figure_2.pdf` | `figures_upload/Figure_2.png` | `figures/A2_rho_precision.*` — `A2_caption.md` |
| Figure 3 | `figures_upload/Figure_3.pdf` | `figures_upload/Figure_3.png` | `figures/A3_dilution.*` — `A3_caption.md` |
| Figure 4 | `figures_upload/Figure_4.pdf` | `figures_upload/Figure_4.png` | `figures/A4_coupling.*` — `A4_caption.md` |
| Figure 5 | `figures_upload/Figure_5.pdf` | `figures_upload/Figure_5.png` | `figures/A5_benchmark.*` — `A5_caption.md` |
| Figure 6 | `figures_upload/Figure_6.pdf` | `figures_upload/Figure_6.png` | `figures/A6_workflow.*` — `A6_caption.md` |

Figure legends and `Alt text:` are already in the main manuscript (`Figure legends` section).

## 3. Additional files

| Upload | File | Content |
|---|---|---|
| Additional file 1 | `supplementary/Additional_file_1.xlsx` | Tables S1–S6 (sheets S1–S6; S6 = endpoint-sampling reference, 30 units) |
| Additional file 2 | `supplementary/Additional_file_2.pdf` | Rule-level definitions and panel gene lists (Methods 4.2) |
| Additional file 3 | `supplementary/Additional_file_3.csv` | Per-sample mixture-identity table (1,459 rows) |
| Additional file 4 | `supplementary/Additional_file_4.xlsx` | Table S7, operating points of the third bound |
| Additional file 5 | `supplementary/Additional_file_5.xlsx` | Table S8, cohort inclusion (709 screened → 390 retained, 319 excluded) |

## 4. Author-side items still open (not filled by the build)

1. `05_title_page.md` / title page in the docx: full author list, affiliations, corresponding
   author address/phone/e-mail/ORCID (7 placeholders).
2. `06_declarations.md` / declarations in the docx: competing interests, funding, CRediT author
   contributions, use of large language models (4 placeholders).
3. Cover letter: declaration sentence, 3–5 suggested reviewers, signature block (5 placeholders).
4. Confirm before upload that the GitHub repository is public, its README carries the raw-data
   links/checksums, and the Zenodo record matches the frozen v4 code/results.
