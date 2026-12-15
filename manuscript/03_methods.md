# 4　Methods

> 编号 `§6` 在 Results 中被引用（基线规则定义）。投稿排版时 Methods 通常排在 Results 之后，
> 故此处保留 §4 作为「方法」章编号，并把 §6.2 作为规则的永久锚点。

## 4.1　Cohorts

Six public single-cell cohorts were used, spanning four organs and both tumour and non-tumour tissue
(Table 1). Four come from CELLxGENE and two from GEO; no cohort was re-annotated, and the authors'
`cell_type` labels were used unchanged as the reference throughout. Sources are Wu et al. for GSE176078
[14], Murrow et al. for GSE198732 [15], the integrated Human Lung Cell Atlas for the lung cohort [16], the
colorectal cancer atlas for the colon cohort [17], and the ARTEMIS TNBC cohort for CZI_TNBC101 [18]. Donors were retained only if the
reference annotation contained at least 20 target-lineage cells (fibroblast, stellate, pericyte,
mesenchymal or stromal, matched case-insensitively, including the abbreviations `CAF`/`CAFs`/`iCAF`/
`myoCAF`); all other cells of that donor were retained, since the misassigned population is what the
analysis is about. This rule removes 3 donors from the lung cohort, 8 from the pancreas cohort [F124]
and 303 from the colon cohort [F125], leaving 390 donors in total across the six cohorts.

**Table 1　Cohorts.** Six public cohorts, the donors retained by the target-lineage rule of Methods 4.1
and the number of reference target cells per retained donor.

| Cohort | Organ | Condition | Source | Donors retained | Target cells per donor, median (range) |
|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 285 | 250 [F123] (20–8506) |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 222 [F168] (55–2741) |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 26 | 326 [F167] (48–3318) |
| `GSE176078` | breast | tumour | GEO | 23 | 185 [F169] (23–1292) |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 15 | 128 [F121] (33–547) |
| `31f657dc` | pancreas | fetal normal | CELLxGENE | 12 | 87 [F122] (21–811) |

Source papers: `05a8c945` [17], `CZI_TNBC101` [18], `GSE198732` [15], `GSE176078` [14], `01ff5cf0` [16],
`31f657dc` [16].

The target-cell count is reported per donor rather than per dataset because it, not the donor count,
sets the resolution of any rank correlation (§2.3). Two structural facts about this table belong with
it: breast contributes three cohorts, so four organs is not four independent tissue contrasts; and the
colon cohort aggregates 285 samples drawn from 29 studies, so its reference is 29 annotation sets rather
than a single ground truth.

## 4.2　Gating rules

Five rules were applied to every donor, all using the same reference labels and differing only in the
calling mechanism. All expression was normalised to counts per 10,000 and log-transformed (`log1p`)
before use, and a gene was called positive at a normalised value ≥ 1.

**`ruleA` (cell-level, four-compartment score gating).** Four compartment panels were scored per cell
with `score_genes` (control set size 50, seed 0) [19]: fibroblast `COL1A1, COL1A2, COL3A1, COL6A1, DCN, LUM,
PDGFRA, FN1, FBLN1`; immune `PTPRC, CD3D, CD3E, CD2, MS4A1, CD14, LYZ, NKG7, CD68`; endothelial
`PECAM1, CDH5, VWF, CLDN5, EGFL7`; epithelial `EPCAM, KRT8, KRT18, KRT19, KRT5, KRT14, MUC1`. A cell
was called if the fibroblast score exceeded every other compartment score by a fixed margin and was
above zero; the margin is the one used in the original implementation this rule reproduces.

**`ruleB` (cluster-level).** Cells were clustered with Leiden (resolution 0.6, seed 0) [20], each cluster was
scored by its mean compartment scores, and whole clusters whose fibroblast score was the argmax were
called. Clustering was run with single-threaded BLAS; unpinned thread counts changed the cluster
boundaries for 10 of 27 donors, and all `ruleB` and `ruleC` numbers reported here come from the pinned
runs.

**`ruleC` (post-clustering bulk correlation).** For each Leiden cluster a mean expression profile was
correlated (Pearson) with the author-annotated fibroblast pseudobulk, and clusters reaching r ≥ 0.8 were
called.

**`COL1A1` and `PDGFRA` (single-marker thresholds).** A cell was called if the marker's normalised value
was ≥ 1. These two rules exist because they are the form most often transferred between cohorts, and
because their failure modes differ from the score-based rules: they trade recall for the ability to run
without a panel.

## 4.3　Outcomes

For each donor we computed the contingency of the called set against the reference set, giving TP, FP, FN
and the counts `called` and `author`. Three summaries were used, and they are not interchangeable.
**Precision** and **recall** were computed both per donor (median over donors) and pooled (sum of TP over
sum of calls, or over sum of reference cells). Where the two disagree — as they do in the pancreas, where a
minority of donors contributes the majority of the cells — the pooled value is the one that describes the reported
quantity, and the median describes the typical donor; both are given where the distinction matters.
**Call ratio** is `called/author`, again pooled and as a median. **Endpoint** is the within-donor fraction
of target cells that are marker-positive, read inside the called domain and inside the reference domain;
its difference is the displacement `d_i`, with `p_i` the positive rate among correctly called cells, `q_i`
the rate among misassigned cells, `k_i = (called − TP)/author` the contamination share, and
`p̃_i = w_i p_{tp,i} + (1 − w_i) q_i` the identity linking them, where `w_i = TP/called`.

## 4.4　CellTypist cross-check

Three cohorts were re-annotated with CellTypist using the model matching each tissue
(`Human_Lung_Atlas`, `Human_Colorectal_Cancer`, `Fetal_Human_Pancreas`), and the resulting compartment was
compared with the reference and with `ruleA` on the same donors. Cells that shared no gene with the model
were dropped before comparison. `Immune_All_Low` was run as a second opinion on the composition of false
positives only; it was not intersected with the other labels, because it contains no fibroblast class and
would therefore return an empty intersection by construction. The paired comparison retains donors on a
different rule from the main matrix (≥ 300 cells and a matchable donor rather than ≥ 20 reference
fibroblasts), so the two analyses yield different donor counts and slightly different rho values for the
same cohort; the numbers are reported with their own counts and are not mixed.

## 4.5　Simulations

Three simulation families were run, each driven by parameters measured from the real cohorts rather than
assumed. **Dilution** holds the contamination share fixed across donors and varies it over the full range from
no contamination to near-complete over-calling; under that condition the endpoint is multiplied by a
common constant and the rank correlation is invariant, which the simulation reproduces analytically to
within the numerical tolerance of the reported correlation. **Coupling** lets the yield
factor track true abundance, μ_i = μ̄·exp(β(2g_i − 1)) with g_i the median split of true abundance, and
sweeps β over the measured range; it reproduces the identity `log2FC_obs − log2FC_true = 2β/ln2` exactly
and locates each cohort at its measured β̂. **Null** cohorts pair donors by true abundance and randomise
the group label within each pair, so that the true group difference is zero by construction, and are run
at the same β values; every rejection in that family is produced by annotation error alone. True-positive
counts in all three families are drawn as binomials rather than fixed, since otherwise the simulations
would report a sampling ceiling of exactly one that real data cannot reach.

Where many units were compared, p-values are reported with the Benjamini-Hochberg correction [21];
proportions carry Wilson intervals [22]; the resampling used in §2.3 follows the usual bootstrap
construction [23].

The **error-free reference** used in §2.3 is a fourth, simpler construction: for each cohort the observed
per-donor reference proportions are held fixed and the endpoint is resampled from the observed cell
counts with no misassignment, 2,000 times per cohort with seed 0. The resulting distribution is the one a
gate making no classification error would produce at that donor count and those cell counts. It is a
ceiling on rho, not a floor, and it is reported as a median with its central interval.

## 4.6　Software and reproducibility

All analyses are plain Python with `scanpy`, `scipy` and `numpy`. Every random operation is seeded (0 for
the gating, 11 and 12 for the two null-cohort families, 0 for the resampling), and clustering runs with
`OMP_NUM_THREADS=1`; two runs at different thread counts produce byte-identical output. Every number in
the text is bound to a value read from a results table by an executable check that fails if the two
disagree, and every results table has its md5 recorded, so that a figure changed without a corresponding
change in the text is detected rather than discussed. Rule-level definitions, panel gene lists and the
per-donor tables are provided as supplementary material.

---

# 5　Data and code availability

Per-donor tables (called, TP, FP, FN, `p`, `q`, `k`, endpoint and displacement, 704 donors), the
cohort-level summary tables, the simulated curves and the resampling outputs are provided as additional
files (Additional files 1–3). The analysis scripts are plain Python, are listed with their output tables
in the repository README, and regenerate every table from the raw cohort files with fixed seeds. Every
number quoted in the text is bound to a value in a results table by an executable check that fails if the
two disagree, and the md5 of every results table is recorded, so that a table changed without a
corresponding change in the text is detected rather than discussed. The repository is openly available
at https://github.com/yitaoyitaoyitao/xfer-diagnosis and archived at Zenodo (DOI: 10.5281/zenodo.25238311; concept DOI for all versions: 10.5281/zenodo.25238310).

## 5.1　Additional files

**Additional file 1** (`supplementary/Additional_file_1.xlsx`), six tables (sheets S1–S6; each also written
as a separate CSV, `supplementary/Table_S1…S6_*.csv`).

| Table | Content | Rows | Source script |
|---|---|---|---|
| S1 | Per-donor contingency and displacement: called, TP, FP, FN, `p`, `q`, `k`, endpoint and `d`, one row per donor | 704 | `a5_gate.py`, `a6_merge_units.py` |
| S2 | Cohort-level summary: donors retained and skipped, median and range of target cells per donor, cells per cohort | 6 | `a_text_support.py` |
| S3 | The 30 dataset-by-rule matrix: rho, pooled precision, recall and call ratio per unit | 30 | `a6_merge_units.py` |
| S4 | Coupling quantities: β̂, compression factor, contrast bias and endpoint bias per cohort | 2 | `a_coupling_fold.py` |
| S5 | Simulated curves: dilution, dilution with binomial true positives, a heterogeneity sweep at the fitted dispersion, coupling sweep and null cohorts, with the parameters each was run at | 142 | `30_dilution_sim.py`, `31_coupling_sim.py` |
| S6 | Zero-error-gate resampling per cohort: median, central interval and half-width | 15 | `a_rho_floor_obs.py` |

The per-donor by rule decomposition used for the identity check (1,459 donor-by-rule combinations,
`dataset`, `donor`, `rule`, `called`, `n_fp`, `ptil_obs`, `ptil_pred`, residual) is provided as Additional
file 3 (`.csv`, `supplementary/Additional_file_3.csv`).

**Additional file 2** (`supplementary/Additional_file_2.pdf`, generated by `a_suppl_rules_pdf.py`), the rule-level definitions and panel gene lists of Methods 4.2 reproduced
as a one-page supplement, so that the gating rules can be applied without the repository.

**Additional file 4** (`supplementary/Additional_file_4.xlsx`, Table S7), the operating points of the third bound (Fig. 6c): for each of
the three definitions of off-target purity and each of six candidate thresholds (18 rows), the fraction of adequate units discarded and the fraction of inadequate units
retained, computed on the donor-by-rule combinations of the calibration set (lung and pancreas donors).
These are a figure-annotation source only; no number from this table is quoted in the text.

**Additional file 5** (`supplementary/Additional_file_5.xlsx`, Table S8), samples screened, donors retained and exclusion reasons per
cohort (sheet S8; also `supplementary/Table_S8_cohort_inclusion.csv` and `.md`, generated by `a_suppl_inclusion.py`): the
inclusion rule applied per cohort, the number of screened and retained samples, the reason each excluded
sample failed, and for `GSE176078` the two conventions used in the text (23 retained donors; all 26
sequenced samples, open symbols in Figs. 1b and 2b).

The three workbooks are assembled from the frozen tables under `results/` by `a_suppl_pack.py`;
no value in them was typed by hand.

---

# 6　Note on the two numbers that recur

## 6.1　Why precision is always reported pooled and as a median

The pooled value is the one that answers "what fraction of the calls the pipeline made were right",
and it is the one that enters the bounds in §3.2, since those bounds are ratios of sums. The median
answers "what happened to a typical donor". They diverge only where the cell counts are concentrated,
and where they do diverge, quoting either one alone is a way of choosing the answer.

## 6.2　Permanent anchor for `ruleA`

This section exists so that the reference to "§6.2" in Results 2.1 does not break when the manuscript is
reordered for submission. It is the definition of the baseline rule: four compartment score panels,
`score_genes` with control set size 50 and seed 0, a cell called if the fibroblast score exceeds every
other compartment's by a fixed margin and is above zero (Methods 4.2). No result depends on this
section.
