# xfer-diagnosis

Analysis code, frozen result tables and submission files for

> **A rank correlation above threshold does not certify that an annotated compartment is fit for
> quantitative use**

The paper asks whether a cross-donor Spearman correlation (`rho`) between a computed cell compartment
and the authors' annotation can stand in for quantitative fidelity. It reports six single-cell cohorts,
five gating rules, a per-donor identity that separates the two error directions, simulations that show
which failures a rank correlation cannot see, and an exclusion-based reporting standard.

The manuscript is in `manuscript/` (Markdown sources); the submission texts and figure upload files
are in `manuscript/submission/`; the submission tables are in `supplementary/`.

## Repository layout

| Path | Contents |
|---|---|
| `code/` | Analysis pipeline (Python). Entry point: `code/analysis_script.sh` (regions `manual_download`, `0b`–`6` run in order). `code/freeze.py` is the verification tool; `code/a8_decision_table.py` builds the 30-unit decision table. |
| `results/` | 163 frozen result files (CSV tables plus small JSON/Markdown run records) produced by the pipeline. Every number quoted in the text is read from here. |
| `figures/` | `A1`–`A6` (Fig. 1–6) as PNG and PDF, captions (`A*_caption.md`) and the figure index (`README.md`). |
| `manuscript/` | Abstract, main text (English and Chinese), Methods, references, title page, declarations, cover letter, and the submission texts (`manuscript/submission/`). |
| `supplementary/` | Additional files 1–5 (`Additional_file_1.xlsx` = Tables S1–S6, `_2.pdf`, `_3.csv`, `_4.xlsx` = S7, `_5.xlsx` = S8) and their CSV versions; see `supplementary/README.md`. |
| `FREEZE.md`, `freeze_manifest.json` | 248 assertions binding each number in the text and figures to a result table, plus md5 of all 247 registered files. |

## What is not in this repository

| Excluded | Size | How to obtain it |
|---|---|---|
| `raw/` | ~43 GB | Public downloads from GEO and CELLxGENE. Download URLs are in `code/analysis_script.sh` (region `manual_download`) and `code/Raw_data_download/`; checksums are listed below. |
| `*.h5ad` (26 files under `results/week3/gse176078/results/fib_h5ad/`) | ~714 MB | Per-sample fibroblast objects saved by `code/week3_upstream/02_process_samples.py --save-h5ad`; they are intermediates, not inputs to any table in `results/`. |
| Python caches, notebook artefacts | — | Ignored by `.gitignore`. |

No count in the paper depends on the excluded `.h5ad` files: all frozen tables are CSV, and
`python code/freeze.py --verify` passes on this repository as it stands.

## Checksums

Raw inputs (recorded in the `manual_download` region of `code/analysis_script.sh`):

| File | md5 |
|---|---|
| `01ff5cf0.h5ad` | `c87ff876073d46e9f0839b2b36908711` |
| `05a8c945.h5ad` | `2738c54c6328ea54d2275057a7f2ab5e` |
| `31f657dc.h5ad` | `6fed4b486749683c6fc93d183dc4ee06` |
| `CZI_TNBC101.h5ad` | `0a9dfadc36fb833a23170fcd63cd9e83` |
| `GSE198732/GSE198732_RM.metadata.rds.gz` | `e0691b9b0bdc9494d3f4ed2cb0500e7c` |
| `GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz` | `65f5fca2a325793896dbc5b53f0155f9` |

The 26 `GSE176078` tar files are downloaded by `code/Raw_data_download/09_fetch_gse176078.py`, which
records the sha256 of each tar in `raw/GSE176078/manifest.tsv`. md5 values for every registered
repository file (247 files) are in `freeze_manifest.json`.

## Data sources

All data are public; no new data were generated.

| Cohort | Organ | Source | Accession / dataset id |
|---|---|---|---|
| `05a8c945` | colon | CELLxGENE | `4a8b9568-965e-46b8-a427-baab6bf018e5` |
| `CZI_TNBC101` | breast | CELLxGENE | `af8c4fce-4c63-4671-b339-91a383cf36f6` |
| `01ff5cf0` | lung | CELLxGENE | `229e74ee-9b3e-4ab2-bddb-9eccbac85b48` |
| `31f657dc` | pancreas | CELLxGENE | `30747cff-bc75-41f1-8d64-e6144075ff5a` |
| `GSE176078` | breast | GEO | 26 samples, 23 retained donors |
| `GSE198732` | breast | GEO | 26 donor-level samples |
| `GSE161529` | breast | GEO | reference cohort only (40 samples), used by `11_crosscohort.py --ref-metrics`; not part of the six-cohort matrix |

Per-cohort screened/retained sample counts and exclusion reasons are in `supplementary/Table_S8_cohort_inclusion.md`.

## Environment and dependencies

- Main pipeline and figures: Python 3.12 with `numpy`, `pandas`, `scipy`, `matplotlib` (figures were
  rendered with matplotlib 3.10.9), `scikit-learn` (harmony/sklearn transformer option in `a5_gate.py`),
  `scanpy` / `anndata` for the reading helpers.
- Week-3 upstream tables (`code/week3_upstream/`): frozen under Python 3.10, `scanpy` 1.11.5; exact
  byte-level reproduction of those six tables requires that environment.
- Submission files: `openpyxl` (`code/a_suppl_pack.py`) and `reportlab` (`code/a_suppl_rules_pdf.py`).
- `aria2c` and `Rscript` are used only for downloading and splitting raw GEO files
  (`code/analysis_script.sh`, region `manual_download`).

## Reproducing

```bash
# 1. download raw inputs (see code/analysis_script.sh, region "manual_download")
# 2. run the pipeline from the repository root
bash code/analysis_script.sh            # regions 0 -> 5, paths relative to the repository root
# 3. verify every quoted number and file hash
python code/freeze.py --verify          # expect: 248 assertions pass, 247 files, change/add/missing = 0
```

`code/freeze.py --audit` regenerates `FREEZE.md` and `freeze_manifest.json` from disk; `--verify`
checks them and exits non-zero on any mismatch.

## Verification

- `python code/freeze.py --verify` -> **248/248 assertions pass**, 247 registered files, 0 changed,
  0 added, 0 missing.
- `manuscript/` still contains submission placeholders (`⟨…⟩`) for author list, affiliations, corresponding
  author, ORCID, funding, competing interests and CRediT roles; these are the only unfilled fields.

## Licence

Code and derived tables/figures: MIT (`LICENSE`). Derived data tables and figures are additionally
available under CC BY 4.0. Upstream single-cell data remain under the terms of GEO and CELLxGENE and are
not redistributed here.

## Citation

If you use this code or these tables, cite the article and the archived release:

- Article: *A rank correlation above threshold does not certify that an annotated compartment is fit
  for quantitative use* (2026), manuscript in `manuscript/`.
- Release: v1.1.0 (2026-12-17), matching manuscript v4 (248 assertions, 247 files).
- Archive: Zenodo release v1.1.0, DOI: [10.5281/zenodo.25313950](https://doi.org/10.5281/zenodo.25313950)
  (concept DOI for all versions: [10.5281/zenodo.25238310](https://doi.org/10.5281/zenodo.25238310); metadata in `CITATION.cff`).
  The previous release, v1.0.0, remains available at [10.5281/zenodo.25238311](https://doi.org/10.5281/zenodo.25238311).
- Code repository: https://github.com/yitaoyitaoyitao/xfer-diagnosis
