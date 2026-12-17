# 4　Methods

> 编号 `§6` 在 Results 中被引用（基线规则定义）。投稿排版时 Methods 通常排在 Results 之后，
> 故此处保留 §4 作为「方法」章编号，并把 §6.2 作为规则的永久锚点。

## 4.1　Cohorts

Six public single-cell cohorts were used, spanning four organs and both tumour and non-tumour tissue
(Table 1). Four come from CELLxGENE and two from GEO; no cohort was re-annotated, and the authors'
`cell_type` labels were used unchanged as the reference throughout. Sources are Wu et al. for GSE176078
[14], Murrow et al. for GSE198732 [15], the integrated Human Lung Cell Atlas for the lung cohort [16], the colorectal cancer atlas for the colon
cohort [17], the pancreas integration of Xu et al. for `31f657dc` [10], and the ARTEMIS TNBC cohort for
CZI_TNBC101 [18]. Donors were retained only if the
reference annotation contained at least 20 target-lineage cells (fibroblast, stellate, pericyte,
mesenchymal or stromal, matched case-insensitively, including the abbreviations `CAF`/`CAFs`/`iCAF`/
`myoCAF`) and at least 100 other (non-target) cells, the `MIN_FIB` and `MIN_NONFIB` thresholds of
`a5_gate.py`; all other cells of that donor were retained, since the misassigned population is what the
analysis is about. This rule removes 3 donors from the lung cohort, 8 from the pancreas cohort [F124]
and 303 from the colon cohort [F125]; three donors from GSE176078 (CID3941, CID3948 and CID4513, with 8,
15 and 13 reference fibroblasts [F226] [F227] [F228]) and two samples from GSE198732 (RM172 and RM176,
with 110 and 171 cells after QC [F229] [F230]) were excluded at the same stage, leaving 390 [F219] donors
in total across the six cohorts (709 [F218] screened, 319 [F220] excluded: 3 [F221] + 8 [F222] + 303
[F223] + 3 [F224] + 2 [F225]). The per-donor contingency table (Additional file 1, Table S1) has 704
[F231] rows, the 390 retained donors plus 314 [F232] skipped rows from the three CELLxGENE cohorts; the
five GEO exclusions appear only in the sample flow. The per-donor-by-rule identity table has 1,459 [F233]
rows (312 [F234] retained donors of the three CELLxGENE cohorts × 5 rules − 101 [F235] missing pairs),
and the off-target calibration table has 132 [F236] rows (27 [F237] donors × 5 rules − 3 [F238] donors
without a cluster-level call). The CellTypist paired comparison uses its own inclusion rule (≥300 cells
and a matchable donor) and yields lung 18 donors and 18 pairs [F239] [F240], colon 535 and 371 [F241]
[F242], and pancreas 19 and 14 [F243] [F244], against 15, 285 and 12 in the main matrix.

**Table 1　Cohorts.** Six public cohorts, the donors retained by the target-lineage rule of Methods 4.1
and the number of reference target cells per retained donor.

| Cohort | Organ | Condition | Source | Donors retained | Target cells per donor, median (range) |
|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 285 | 250 [F123] (20–8506) |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 222 [F168] (55–2741) |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 26 | 326 [F167] (48–3318) |
| `GSE176078` | breast | tumour | GEO | 23 | 185 [F169] (23–1292) |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 15 | 128 [F121] (33–547) |
| `31f657dc` | pancreas | normal (adult) | CELLxGENE | 12 | 87 [F122] (21–811) |

Source papers: `05a8c945` [17], `CZI_TNBC101` [18], `GSE198732` [15], `GSE176078` [14], `01ff5cf0` [16],
`31f657dc` [10].

The target-cell count is reported per donor rather than per dataset because it, not the donor count,
sets the resolution of any rank correlation (§2.3). Two structural facts about this table belong with
it: breast contributes three cohorts, so four organs is not four independent tissue contrasts; and the
colon cohort aggregates 285 samples drawn from 29 studies, so its reference is 29 annotation sets rather than a single ground truth. `31f657dc` is the pancreas
integration of Xu et al. [10]: 20 donors aged 22–77 years with disease status normal [F181] [F182] [F183]
[F184], drawn from four primary studies (Fasolino 2022; Muraro 2016; Tosti 2021; Tritschler 2022) and
three assays (`10x 3' v2`, `10x 3' v3`, CEL-seq2) [F185] [F186]. The label "fetal normal" in earlier
versions of this table came from a CellTypist model name, not from the data; the cohort is adult normal
pancreas.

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
its difference is the displacement `d_i = p̃_i − p_i`, with `p_i` the positive rate among correctly
called cells (`p_{tp,i}` when all reference target cells are called), `q_i` the rate among misassigned
cells, `k_i = (called − TP)/author` the contamination share, and `p̃_i = w_i p_{tp,i} + (1 − w_i) q_i`
the mixture identity linking them, where `w_i = TP/called`. The mixture identity holds with any number of
missed cells; the reduced form `d_i = k_i (q_i − p_i)/(1 + k_i)` requires FN = 0.

Two rank correlations can be formed from these quantities, and the text keeps them apart. The
**endpoint correlation** is the Spearman rho across donors between the endpoint read in the called
domain and the endpoint read in the reference domain; it is the primary statistic, and unqualified
"rho" in the text means this correlation, because the displacement `d_i` and the state contrast
analysed here are endpoint quantities. The **compartment-share correlation** ranks instead the target
cells as a fraction of all cells in the donor (`called/N` in the called domain, `author/N` in the
reference domain). It is reported alongside the endpoint correlation for all six cohorts in
§2.3 and Table 2, and for every unit of the 30-unit matrix in Table S3; the two are not
interchangeable, because they rank different per-donor quantities.

**Lines and targets.** The conventional pass line used throughout is rho = 0.85 [F252]. The usable
precision line of 0.60 [F253] is applied to pooled precision in Figs. 2 and 5c and to per-sample
precision in Fig. 1b; the stricter reporting-standard target used in §3.3 to derive the two-sided
call-ratio sentinels (0.85 [F148] to 1.30 [F147]) is precision and recall ≥ 0.75 [F254], and the two
lines are not interchangeable. The joint tally of these two lines over the 30 dataset-by-rule units —
how many units each line passes, misses or wrongly excludes — is generated from the frozen endpoint and
precision tables by `code/a8_decision_table.py` (`results/a8/decision_table.csv`,
`results/a8/decision_metrics.csv`).

**Off-target purity levels.** The one-sided third bound uses the independent-panel definition
(`purity_outInd`, denoted `purInd` in the calibration tables), the fraction of called cells whose argmax
over a marker panel disjoint from the gating panel is a non-target lineage; the literal single-marker
definitions (`pur1`, `pur2` in Table S7) are reported for comparison only and are not used by the
decision flow. The two branches of Fig. 6a apply different rules. In the D2 branch (reference counts
available) a single calibrated cutoff is used: a reading above 0.15 [F250], the threshold in use,
disqualifies the transfer. In the D3 branch (expression matrix only) three levels are used: a reading at
or above 0.5 [F251] disqualifies the transfer; a reading between 0.15 [F250] and 0.5 [F251] is suspect
and needs local calibration; and a reading below 0.15 [F250] is not evidence of adequacy unless the panel
covers the locally dominant off-target lineage. In the calibration table (132 [F247] donor-by-rule
combinations), 18 [F248] combinations reached 0.5 on `purInd` and all 18 had precision below 0.5 [F249].

## 4.4　CellTypist cross-check

Three cohorts were re-annotated with CellTypist [9] in place of `ruleA` on the same donors
(`Human_Lung_Atlas` for lung, `Human_Colorectal_Cancer` for colon, and, for the pancreas, four adult
models that contain a stromal class: `Adult_Human_Pancreas`, `Adult_Pancreas_Fasolinoetal.2022`,
`Adult_Pancreas_Tostietal.2021` and `Adult_Pancreas_Muraroetal.2016`). The pancreas cohort is adult normal
pancreas (Table 1), so adult models are the appropriate reference; the fetal-pancreas model used in an
earlier round (`Fetal_Human_Pancreas`) is kept only as a sensitivity. Models without a stromal or
fibroblast label — including the endocrine-only `Adult_Human_PancreaticIslet` and
`Adult_Pancreas_Tritschleretal.2022` — cannot return a target compartment and were not used; a
cross-tissue proxy (`Cells_Adult_Breast`) was rejected for marginal overlap with the reference. Cells
that shared no gene with the model were dropped before comparison (none in these cohorts).
`Immune_All_Low` was run as a second opinion on the composition of false positives only; it was not
intersected with the other labels, because it contains no fibroblast class and would therefore return an
empty intersection by construction. The paired comparison retains donors on a different rule from the
main matrix (≥ 300 cells and a matchable donor rather than ≥ 20 reference fibroblasts), so the two
analyses yield different donor counts and slightly different rho values for the same cohort; the numbers
are reported with their own counts and are not mixed.

The adult models differ in provenance. A single-study model is trained on one primary cohort and is the
relevant test of transferring an annotator across cohorts; the combined `Adult_Human_Pancreas` model
shares its label set with the reference annotation, and per-cell agreement with the reference is 0.971 [F178],
0.984 [F179] and 0.974 [F180] in three donors checked, so its scores are reported as a same-source
ceiling rather than an independent estimate.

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

The **endpoint-sampling reference** used in §2.3 is a fourth, simpler construction: for each cohort
the observed per-donor reference proportions are held fixed and the endpoint is re-estimated from the
observed number of target cells, `p̂_i ~ Binom(n_i, p_i)/n_i`, 2,000 times per cohort with seed 0. It is
a reference distribution for reading an endpoint from a finite number of target cells with no
displacement in the mean, not the outcome of a gate with zero classification error (a gate whose called
domain coincided with the reference would return rho = 1). It is reported as a median with its central
interval for all six cohorts (Additional file 1, Table S6).

## 4.6　Software and reproducibility

All analyses are plain Python with `scanpy`, `scipy` and `numpy`. Every random operation is seeded (0 for
the gating, 11 and 12 for the two null-cohort families, 0 for the resampling), and clustering runs with
`OMP_NUM_THREADS=1`; repeated runs under the pinned thread count produce byte-identical output, whereas
unpinned thread counts changed cluster boundaries for 10 of 27 donors (Methods 4.2). Every number in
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
corresponding change in the text is detected rather than discussed. The repository URL will be given at
submission.

## 5.1　Additional files

**Additional file 1** (`supplementary/Additional_file_1.xlsx`), six tables (sheets S1–S6; each also written
as a separate CSV, `supplementary/Table_S1…S6_*.csv`).

| Table | Content | Rows | Source script |
|---|---|---|---|
| S1 | Per-donor contingency and displacement: called, TP, FP, FN, `p`, `q`, `k`, endpoint and `d`, one row per donor | 704 | `a5_gate.py`, `a6_merge_units.py` |
| S2 | Cohort-level summary: donors retained and skipped, median and range of target cells per donor, cells per cohort | 6 | `a_text_support.py` |
| S3 | The 30 dataset-by-rule matrix: rho (endpoint and compartment share), pooled precision, recall and call ratio per unit | 30 | `a6_merge_units.py`, `a6_rho_comp.py` |
| S4 | Coupling quantities: β̂, compression factor, contrast bias and endpoint bias per cohort | 2 | `a_coupling_fold.py` |
| S5 | Simulated curves: dilution, dilution with binomial true positives, a heterogeneity sweep at the fitted dispersion, coupling sweep and null cohorts, with the parameters each was run at | 142 | `30_dilution_sim.py`, `31_coupling_sim.py` |
| S6 | Endpoint-sampling reference per cohort: median, central interval and half-width | 30 | `a_rho_floor_obs.py` |

The per-donor by rule decomposition used for the mixture-identity check (1,459 donor-by-rule
combinations, `dataset`, `donor`, `rule`, `called`, `n_fp`, `ptil_obs`, `ptil_pred`, residual) is
provided as Additional file 3 (`.csv`, `supplementary/Additional_file_3.csv`).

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

## 6.2　Definition of the baseline rule `ruleA`

This section defines the baseline rule `ruleA` referred to in Results 2.1: four compartment score
panels, `score_genes` with control set size 50 and seed 0, a cell called if the fibroblast score exceeds
every other compartment's by a fixed margin and is above zero (Methods 4.2). No result depends on this
section.
