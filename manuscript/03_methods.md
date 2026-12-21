# 4　Methods

> 编号 `§4–§5` 为 Methods 章内编号。v37（2026-12-21）曾将原 §6.1/§6.2 合并为 §6 单节；
> v43（2026-12-21）将该节（合并与中位 precision 的说明）并入 4.3 并删除独立节，基线规则定义以 Methods 4.2 为准。

## 4.1　Cohorts

Six public single-cell cohorts were used, spanning four organs and both tumour and non-tumour tissue
(Table 1). Four come from CELLxGENE and two from GEO; no cohort was re-annotated, and the authors'
`cell_type` labels were used unchanged as the reference throughout. Sources are Wu et al. for GSE176078
[14], Murrow et al. for GSE198732 [15], the integrated Human Lung Cell Atlas for the lung cohort [16], the colorectal cancer atlas for the colon
cohort [17], the pancreas integration of Xu et al. for `31f657dc` [10], and the ARTEMIS TNBC cohort for
CZI_TNBC101 [18]. The four CELLxGENE inputs are identified by their dataset identifiers in the download
URLs: `01ff5cf0` = `229e74ee-9b3e-4ab2-bddb-9eccbac85b48`, `31f657dc` =
`30747cff-bc75-41f1-8d64-e6144075ff5a`, `05a8c945` = `4a8b9568-965e-46b8-a427-baab6bf018e5` and
`CZI_TNBC101` = `af8c4fce-4c63-4671-b339-91a383cf36f6`; the exact input files are additionally pinned by
the md5 checksums listed in the repository README. The three CELLxGENE cohorts processed through
`a5_gate.py` (lung, pancreas, colon) used the released matrices as distributed. For the three breast
cohorts, each sample was filtered as in the source pipelines — at least 200 genes per cell, genes
detected in at least 3 cells, mitochondrial counts below 20 percent and at least 300 cells per sample — and
GSE198732 was restricted to cells labelled `Live_singlet` in the released metadata. No additional
ambient-RNA correction or doublet removal was applied to any cohort; the target-lineage and non-target
cell-count rules below are the only further cell filters. Donors were retained only if the
reference annotation contained at least 20 target-lineage cells (fibroblast, stellate, pericyte,
mesenchymal or stromal, matched case-insensitively, including the abbreviations `CAF`/`CAFs`/`iCAF`/
`myoCAF`) and at least 100 other (non-target) cells, the `MIN_FIB` and `MIN_NONFIB` thresholds of
`a5_gate.py`; all other cells of that donor were retained, since the misassigned population is what the
analysis is about. These labels define an operational fibroblast/CAF-like stromal compartment rather
than a single cell type: the set includes stellate, pericyte, mesenchymal and stromal labels, and all
precision and recall values are relative to that set.

To document what the operational reference contains, author labels were tabulated for the retained donors
of every cohort, with cell counts, donor counts and the share of all cells and of the reference for each
label (Additional file 6, Tables S18–S19; `code/a23_ref_label_composition.py`). A narrower reference was
defined by retaining only author labels matching `fibroblast|fibro|myofibroblast|caf` (case-insensitive),
which excludes stellate, pericyte, mesenchymal and stromal labels; the five rules and the same donor
thresholds were then re-run in the three CELLxGENE cohorts with `a5_gate.py --truth-regex` and summarised
by `code/a24_v46_narrow_analysis.py` (Additional file 6, Tables S20–S23). Donors with fewer than 20
narrow-reference cells or fewer than 100 non-target cells were skipped; no pancreatic label
matches the narrower pattern, so the narrow-reference analysis yields units only for colon and lung,
whereas the tabulation of composition covers all six cohorts.

This rule removes 3 donors from the lung cohort, 8 from the pancreas cohort [F124]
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

The target-cell count is reported per donor rather than per dataset because the resolution of a rank correlation depends on both the number of donors and the number of target cells per donor (§2.4). Two structural features of the table matter here. Breast contributes three cohorts, so four organs are not four independent tissue contrasts. The colon cohort aggregates 285 samples from 29 studies, so its reference consists of 29 annotation sets rather than a single ground truth; each retained unit is one `donor_id` value of the CELLxGENE release, which lists one such identifier per patient, so the 285 [F294] retained identifiers are treated as 285 donors. `31f657dc` is the pancreas integration of Xu et al. [10]: 20 [F181] donors aged 22–77 years with normal [F184] disease status, drawn from four primary studies (Fasolino 2022; Muraro 2016; Tosti 2021; Tritschler 2022) and three assays (`10x 3' v2`, `10x 3' v3`, CEL-seq2 [F185] [F186]).

## 4.2　Gating rules

Five rules were applied to every donor. All were scored against the same reference labels and differed only in the calling rule; four are label-free in calling, whereas the reference-informed cluster rule (`ruleC`) builds its cluster profiles from the reference labels (below). Expression was normalised to counts per 10,000 and log-transformed (`log1p`) before use; a gene was called positive at a normalised value ≥ 1.

**Cell-level score rule (`ruleA`; four-compartment score gating).** Four compartment panels were scored per cell
with `score_genes` (control set size 50, seed 0) [19]: fibroblast `COL1A1, COL1A2, COL3A1, COL6A1, DCN, LUM,
PDGFRA, FN1, FBLN1`; immune `PTPRC, CD3D, CD3E, CD2, MS4A1, CD14, LYZ, NKG7, CD68`; endothelial
`PECAM1, CDH5, VWF, CLDN5, EGFL7`; epithelial `EPCAM, KRT8, KRT18, KRT19, KRT5, KRT14, MUC1`. A cell
was called if the fibroblast score exceeded every other compartment score by a fixed margin (margin = 0.05)
and was above zero.

**Cluster-level score rule (`ruleB`).** Cells were clustered with Leiden (resolution 0.6, seed 0) [20], each cluster was
scored by its mean compartment scores, and whole clusters whose fibroblast score was the argmax were
called. Clustering was run single-threaded (`OMP_NUM_THREADS=1`, BLAS thread count 1;
`blas_threads_rule_b=1` in `results/coupling/r2_calib/meta_lung_panc.json`), and all cluster-level and
reference-informed numbers (`ruleB`, `ruleC`) reported here come from the pinned runs. Clustering used the 2,000 [F546] most
variable genes of each donor; SFRP4, the endpoint gene (Methods 4.3), was among them in 290 [F544] of the 390 [F219]
donors (per-donor record in Additional file 6, Table S13). The cluster-level and reference-informed rules are therefore not
independent of the endpoint, whereas the cell-level score rule (`ruleA`) and the two single-marker rules do not contain the
endpoint gene.

**Reference-informed cluster rule (`ruleC`; post-clustering bulk correlation).** For each Leiden cluster a mean log-normalised expression
profile was correlated (Pearson) with the mean profile of the donor's author-annotated fibroblast cells,
both computed over the highly variable genes selected for clustering (up to 2,000 genes, Seurat flavour),
and every cell of a cluster reaching r ≥ 0.8 was called; donors with fewer than 10 reference fibroblast
cells were skipped. Because the reference profile is built from the same author-annotated cells used
as the scoring reference, the reference-informed cluster rule (`ruleC`) is label-using and is not an independent, label-free rule; the
sensitivity to excluding it is reported in Results 2.6.

**Single-marker rules (`COL1A1`, `PDGFRA`).** A cell was called if the marker's normalised value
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
The pooled value answers a question about the pipeline—what fraction of the calls it made were correct—and is the
value that enters the bounds in §2.3, because those bounds are ratios of sums. The median answers what happened to
a typical donor. The two can differ because donor weights are unequal or because the distribution of donor-level
precision is asymmetric, even when every donor contributes the same number of calls; quoting either alone amounts
to choosing an answer.
**Call ratio** is `called/author`, again pooled and as a median; the pooled ratio is the value read against the sentinels of §2.7, because the bounds are ratios of summed counts, and the donor median is reported alongside. **Endpoint** is the within-donor fraction
of cells in a domain that are positive for SFRP4, computed separately for the called domain (denominator:
called cells) and the reference domain (denominator: author-annotated target cells); a cell is positive
when the log1p(CP10K) normalised value of SFRP4 is ≥ 1, and the same gene
and threshold were used in all six cohorts. As a sensitivity endpoint the same quantities were
recomputed with SFRP4 replaced by COL4A1 at the same threshold and on the same donors; COL4A1 was
chosen by a rule fixed before any COL4A1 correlation was computed (absent from every gating panel,
present in all six cohorts, median positive fraction between one tenth and nine tenths in each cohort,
ties taken closest to one half; Additional file 6, Table S17). The rule screens candidates on the same
six cohorts' expression data and is therefore data-dependent; no correlation with SFRP4 or COL4A1
enters the selection. COL4A1 may itself enter the
highly variable genes (it did in 337 [F559] of the 390 [F219] donors), so the independence qualifications
of Methods 4.2 apply to it as well; the endpoint quantities recomputed under it are reported as
sensitivity (Additional file 6, Tables S14–S16). The endpoint's difference is the displacement `d_i = p̃_i − p_i`, with `p_i` the positive rate among the reference
(author-annotated) target cells, `p_{tp,i}` the positive rate among correctly called cells, `q_i` the rate among misassigned
cells, `k_i = (called − TP)/author` the contamination share (false positives per reference cell), and `p̃_i = w_i p_{tp,i} + (1 − w_i) q_i`
the decomposition linking them, where `w_i = TP/called`. The decomposition holds as an arithmetic identity with any number of
missed cells; the reduced form `d_i = k_i (q_i − p_i)/(1 + k_i)` requires FN = 0. Writing `r_i = TP_i/author_i`
for recall and `p_{fn,i}` for the positive rate among missed reference cells, the same identity gives
`d_i = [k_i(q_i − p_i) + (1 − r_i)(p_i − p_{fn,i})]/(r_i + k_i)`.

**State contrast.** In the abundance comparison of §2.5 the two groups are the donors above and below
the median of reference-defined abundance, `a_i/N_i` (author-annotated target cells as a fraction of
all cells). The state contrast is the log2 ratio of the pooled endpoint between the upper and the lower
group, `log2[(Σ pos_high/Σ n_high)/(Σ pos_low/Σ n_low)]`, where `pos` is the number of endpoint-positive
cells and `n` the number of cells in the domain read: `pos_obs`/`called` in the called domain (observed
contrast) or `pos_true`/`a` in the reference domain (reference contrast). It is a ratio of group-level
pooled fractions, not a mean of per-donor ratios; the per-cohort values are `ep_obs_lfc` and
`ep_true_lfc` in `results/coupling/empirical_coupling.csv`.

Two rank correlations can be formed from these quantities, and the text keeps them apart. The
**endpoint correlation** is the Spearman rho across donors between the endpoint read in the called
domain and the endpoint read in the reference domain; it is the primary statistic, and unqualified
"rho" in the text means this correlation, because the displacement `d_i` and the state contrast
analysed here are endpoint quantities. The **compartment-share correlation** ranks instead the target
cells as a fraction of all cells in the donor (`called/N` in the called domain, `author/N` in the
reference domain). It is reported alongside the endpoint correlation for all six cohorts in
§2.2 and Table 2, and for every unit of the 30-unit matrix in Table S3; the two are not
interchangeable, because they rank different per-donor quantities.

**Lines and targets.** The pass line used throughout is a working line at rho = 0.85 [F252]; §2.1 reports its sensitivity. The 0.60 [F253] pooled-precision line is also an internal working line, introduced here to tabulate how the two criteria behave jointly. It is not a published threshold; it constrains precision only and ignores recall. It is applied to pooled precision in Figs. 1c and 3 and to per-sample precision in Fig. 2b. The four-cell tally of §2.1 is a precision-only sensitivity analysis, not a usability classification. The stricter provisional target used in §2.7 to derive the two-sided call-ratio sentinels (0.85 [F148] to 1.30 [F147]) is precision and recall ≥ 0.75 [F254], and the two lines are not interchangeable. A pooled call ratio outside the sentinels is a warning signal for further checks, not a strict exclusion: the sentinels are rounded conservatively, and a pooled ratio just outside either one remains compatible with precision and recall reaching the 0.75 [F254] target. The joint tally of the two lines over the 30 dataset-by-rule units, meaning the number of units each line passes or fails in the four cells, is generated from the endpoint and precision tables by `code/a8_decision_table.py` (`results/a8/decision_table.csv`, `results/a8/decision_metrics.csv`). The same table is recomputed at working lines of 0.80 [F279] and 0.90 [F280] with the precision line held at 0.60 [F253] (`results/a8/threshold_sensitivity.csv`). Both working lines are internal conventions fixed for this analysis and applied throughout. The off-target fraction levels were calibrated on the 132 [F247] donor-by-rule lung and pancreas combinations described below and remain internal to that calibration set.

**Origin of the line.** The 0.85 [F252] line is an internal working line, not a published
community standard. Projection tools gate single-cell assignment on correlation thresholds:
scmap-cluster requires agreement of at least two of three similarity measures (cosine,
Pearson, Spearman) and a maximum above a default of 0.7 [F307], whereas its cell-level mode
uses cosine similarity only, requires the three nearest neighbours to share a label, and
defaults to 0.5 [F308] [38]; clustifyr reports that a minimum correlation cutoff of 0.4
[F309] to 0.5 [F310] is generally satisfactory, or a relative cutoff of 0.8 [F311] times the
highest correlation coefficient among clusters [39]. These thresholds apply to single-cell
similarity, not to a correlation between donor-level pseudobulk profiles. A targeted check of PubMed title–abstract
records and PMC open-access full texts (17 December 2026) did not identify a published pass line
at 0.85 [F252] for a cross-donor pseudobulk correlation; its extraction table is
`results/a11/literature_cutoffs.csv`. The check was a convenience sample ranked by relevance, was
not dual-screened, and is not a prevalence estimate.

**Off-target fraction levels.** The quantity called the off-target fraction in the text is the
independent-panel definition (`purity_outInd`, denoted `purInd` in the calibration tables): the fraction
of called cells whose argmax over a marker panel disjoint from the gating panel is a non-target lineage.
It is a diagnostic, not a bound, and its reading is one-sided as described in §2.7; the literal single-marker
definitions (`pur1`, `pur2` in Table S7) are reported for comparison only and are not used by the
decision flow. The two branches of Fig. 6a apply different provisional rules; these cutoffs are internal values shown as a checklist, not a validated standard. In the D2 branch (reference counts
available) a single provisional cutoff is used: a reading at or above 0.15 [F250], the threshold in use,
flags the transfer for further checks. In the D3 branch (expression matrix only) three levels are used: a reading at
or above 0.5 [F251] flags the transfer for further checks; a reading at or above 0.15 [F250] and below 0.5 [F251] is suspect
and needs local calibration; and a reading below 0.15 [F250] is not evidence of adequacy unless the panel
covers the locally dominant off-target lineage. The two branches use different numbers because they
answer different questions: in D2 the call-ratio sentinels already provide the primary flag, so the
off-target fraction is read against a single internally calibrated cut at 0.15 [F250], whereas in D3 it is the
only annotation-quality diagnostic available, so the same 0.15 [F250] is the lower level and 0.5 [F251] the level at which
the reading triggers a flag. In the calibration table (132 [F247] donor-by-rule
combinations), 18 [F248] combinations reached 0.5 [F251] on `purInd` and all 18 had precision below 0.5
[F249]. The two levels carry a two-way cost, tabulated with counts in Additional file 4 (Table S7) and
quoted in §2.7. Both levels come from this internal calibration set and have not been validated
externally; it defines provisional values used here, not that 0.15 [F250] is an optimum, and 0.15
[F250] is an internal compromise between the two costs rather than a fitted optimum.

## 4.4　CellTypist cross-check

Three cohorts were re-annotated with CellTypist [9] in place of the cell-level score rule (`ruleA`) in a paired donor set that differs from the main matrix
(`Human_Lung_Atlas` for lung, `Human_Colorectal_Cancer` for colon, and, for the pancreas, four adult
models that contain a stromal class: `Adult_Human_Pancreas`, `Adult_Pancreas_Fasolinoetal.2022`,
`Adult_Pancreas_Tostietal.2021` and `Adult_Pancreas_Muraroetal.2016`). The pancreas cohort is adult normal
pancreas (Table 1), so adult models are the appropriate reference; the fetal-pancreas model (`Fetal_Human_Pancreas`) is kept only as a sensitivity. Models without a stromal or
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

The adult models differ in provenance, and none is an independent adult test in pancreas. The
pancreatic cohort integrates four adult studies (Methods 4.1), and the three single-study models are
trained on three of those studies, so their training source overlaps the query cohort at the study
level and probably at the donor level; they are reported as a sensitivity analysis of model choice,
not as a test of transferring an annotator across cohorts. The combined `Adult_Human_Pancreas` model
shares its label set with the reference annotation (its public metadata do not document its training
set), and per-cell agreement with the reference is 0.971 [F178], 0.984 [F179] and 0.974 [F180] in three
donors checked, so its scores are reported as a label-matched, near-in-sample ceiling rather than an
independent estimate. The fetal model is the only pancreas model without this overlap and is
developmentally mismatched, so it is reported only as a sensitivity analysis. For every model, pooled
precision and pooled recall use all evaluated donors and rho uses the pairs with both endpoints
defined (Table 3). A sensitivity comparison restricted to the 12 donors with defined endpoints for every
pancreas model is reported in Results 2.6.

## 4.5　Simulations

Three simulation families were run, each driven by parameters measured from the real cohorts rather than
assumed. **Dilution** holds the contamination share `k` (false positives per reference cell, `k_i = (called − TP)/author`) fixed across
donors and varies it over the full range from no contamination to near-complete over-calling; under that
condition each sample's endpoint is drawn towards the off-target rate, `p̃_i = (p_i + k q_i)/(1 + k)`: the
coefficient on `p_i` is `1/(1 + k)` and the added term is `k q_i/(1 + k)`, so the transform compresses the
endpoint by exactly `1/(1 + k)` only when `q_i = 0` or `q_i` is constant across donors. The simulations
use the measured donor-specific `q_i`, and precision falls over the whole range while the rank correlation barely moves, which the simulation
reproduces to within the numerical tolerance of the reported correlation. **Coupling** lets the yield
factor track reference-defined abundance (the author-annotated counts used as reference in the empirical
cohorts), μ_i = μ̄·exp(β(2g_i − 1)) with g_i the median split of that abundance, and
sweeps β over the measured range; it reproduces the identity `log2FC_obs − log2FC_true = 2β/ln2` exactly
and locates each cohort at its measured β̂ (with a donor-level bootstrap 95% CI; the association
p-values in the main text test rank coupling rather than β). The measured coefficient is the half log
ratio of pooled yield factors between the two halves, β̂ = ½·ln(μ̂_high/μ̂_low), where μ̂_high =
Σcalled/Σauthor over donors with g_i = 1 and μ̂_low is the same ratio over donors with g_i = 0; counts are
summed before the ratio is taken, so donors with more called and reference cells carry more weight.
Per-sample medians or geometric means of the same split define different estimators and are recorded
alongside it in `results/coupling/empirical_coupling.csv`. **Null** 
cohorts pair donors by reference-defined abundance and randomise the group label within each pair, so
that the reference-defined group difference is zero in expectation, and are run at the same β values; the
coupling factor is applied to each donor's own abundance half rather than to the randomised label.
Between-group tests are two-sided Mann–Whitney tests on compartment share (`called/N`) and, secondarily, on
the endpoint. In this design endpoint rho still reaches the working line in most null cohorts (99.0% [F316]
at β = −0.35 under the GSE198732 structure, 85.0% [F317] under GSE176078), the compartment-share test rejects
in none of the 300 cohorts at any β, and endpoint rejection lies between 0.3% [F320] and 7.7% [F319] (4.7% [F318]
at β = −0.35), near the nominal level. The 95% confidence intervals quoted for these null-cohort proportions are Wilson intervals [22] computed over the 300 independent simulated cohorts at each β; they are not attached to the 30 observed units of §2.1, which share donors and are descriptive. True-positive
counts in all three families are drawn as binomials rather than fixed, since otherwise the simulations
would report a sampling ceiling of exactly one that real data cannot reach.

The β̂ interval reported in §2.5 is a donor-level nonparametric bootstrap (`code/a15_beta_bootstrap_ci.py`,
`results/coupling/beta_bootstrap_ci.csv`; Additional file 1, Table S4): within each cohort, 10,000
resamples of donors with replacement (seed 0) re-derive the median split of reference-defined abundance
and recompute the pooled yield ratio, and the 95% CI is the 2.5th–97.5th percentile interval of the
replicate distribution. A pairs bootstrap that holds each donor's observed group fixed is reported as a
sensitivity check.

The continuous-abundance and cut-point sensitivity in §2.5 is computed by
`code/a16_continuous_abundance_sensitivity.py` (`results/coupling/continuous_abundance_sensitivity.csv`;
Additional file 1, Table S4). Within each cohort, a donor-level ordinary-least-squares regression of
ln(called_i/a_i) on ln(comp_true_i) gives the abundance elasticity of the yield factor, and a
Theil–Sen slope over all donor pairs is reported as a robust check; both carry donor-level percentile
bootstrap 95% confidence intervals (10,000 resamples, seed 0). Cut-point sensitivity recomputes the pooled-yield β at
the 35th, 50th and 65th percentile of comp_true (type-7 interpolation); the 50th-percentile cut
reproduces the frozen β̂, and the 35th/65th cuts shift it only slightly. The implied high-versus-low
yield ratio is exp(γ·Δx), where γ is the OLS slope and Δx the difference in mean ln(comp_true)
between the median-split halves.

Where many units were compared, p-values are reported with the Benjamini–Hochberg correction [21]:
Table S3 gives each unit's two-sided p-value for the Spearman correlation (t approximation, average
ranks for ties, no continuity correction) and its Benjamini–Hochberg q value across the 30 units;
because the units share donors these are descriptive and no conclusion rests on a single-unit value.
The resampling used in §2.1 follows the usual bootstrap
construction [23]. Two sensitivity analyses were added for the unit-dependence and overdispersion
checks of §2.1 and §2.4: the 30-unit correlation is summarised by cohort, leave-one-cohort-out,
leave-one-rule-out and donor-count-weighted values, and by a cluster bootstrap that resamples whole
cohorts with replacement (20,000 draws, seed 0) beside naive unit resampling [26-29]
(`code/a9_unit_sensitivity.py`, `results/a9/`); the finite-cell endpoint-sampling reference is
recomputed under a beta-binomial draw with intraclass correlation 0.01 [F305], 0.05 [F304] and 0.10 [F306] (2,000 draws
per cohort, seed 0; `code/a10_overdispersion_sensitivity.py`,
`results/a10/overdispersion_sensitivity.csv`).

The **endpoint-sampling reference** used in §2.4 is a fourth, simpler construction: for each cohort
the observed per-donor reference proportions are held fixed and the endpoint is re-estimated from the
observed number of target cells, `p̂_i ~ Binom(n_i, p_i)/n_i`, 2,000 times per cohort with seed 0. It is
a reference distribution for reading an endpoint from a finite number of target cells with no
displacement in the mean, not the outcome of a gate with zero classification error (a gate whose called
domain coincided with the reference would return rho = 1). It is reported as a median with its central
(2.5th–97.5th percentile) interval for all six cohorts (Additional file 1, Table S6); the half-width
quoted in §2.4 is half the width of that interval, not the distance from the median to an edge. The
inclusion–exclusion lower bound of §2.3 uses the per-donor total cell count `N_i`,
`TP_i ≥ called_i + author_i − N_i`, summed over donors (`code/a17_inclusion_exclusion_bounds.py`,
`results/v37_review/inclusion_exclusion_bounds.csv`); the precision-line sensitivity and the sensitivity to excluding the
reference-informed cluster rule (`ruleC`) are computed by `code/a18_precision_line_sensitivity.py` and
`code/a19_rulec_exclusion_sensitivity.py`, the non-CAF yield–abundance check by
`code/a20_non_caf_yield_abundance.py`, and the SFRP4 version of the `ruleC`-exclusion sensitivity
together with the domain shares and over-parity donor counts of §2.3 by
`code/a21_review_v38_support.py` (all in `results/v37_review/`).

## 4.6　Software and reproducibility

All analyses use plain Python with `scanpy`, `scipy` and `numpy`. Gating and CellTypist runs used Python 3.10.22 with `scanpy` 1.10.4, `anndata` 0.11.4, `numpy` 2.0.2 and `CellTypist` 1.7.1; figures were rendered with `matplotlib` 3.10.9. The exact code state is identified by the repository commit ⟨commit hash, to be inserted at submission⟩ and the archive DOI in Data and code availability. Every random operation is seeded (0 for gating, 11 and 12 for the two null-cohort families, 0 for resampling), and clustering runs with `OMP_NUM_THREADS=1`; repeated runs under the pinned thread count produce byte-identical output. Every number in the text is linked to a value in a results table by an executable check that fails if the two disagree. The md5 of every results table and figure file is recorded in the freeze manifest, so a changed file is detected, and every number in the text is tied to its table by an assertion. Rule-level definitions, panel gene lists and per-donor tables are provided as supplementary material. In accordance with the journal's policy on generative-AI use and authorship [37], all numerical values quoted here were produced by the analysis scripts and checked against the recorded output tables; no numerical value was generated by a language model. Any AI-assisted language editing is declared under Use of large language models.

## 4.7　Second-lineage extension (kidney epithelium and PBMC T cells)

Two further public datasets were analysed with the same five rules and thresholds as an exploratory
extension beyond fibroblast/CAF-like stromal compartments: KPMP kidney scRNA v1.5 [40] (CELLxGENE dataset version
`08648660-9898-4644-a9a1-ff3a159a0041`, file md5 `f2325e948d5b870f083c5ffe2561a9ee`; 225,177 [F400]
cells, 30,635 [F401] genes, 77 [F402] donors; counts taken from the `.raw` slot of the released file) and
OneK1K PBMC [41] (CELLxGENE dataset version `1e44db10-b572-46cc-adae-dcc7acd44ca6`, file md5
`3a21c0752190ab5cb53aeef84c49d9f5`; 1,248,980 [F406] cells, 35,528 [F407] genes, 981 [F408] donors;
counts taken from `X`). In both, the reference was the ontology `cell_type` column and target cells were
matched by the regular expression `epithelial|podocyte|collecting duct|loop of henle|tubule|parietal|papillary`
(kidney; 165,057 [F403] cells) or `t cell|thymocyte` (PBMC; 884,454 [F409] cells). The kidney release
also carries an author-curated sub-label column (`author_cell_type`); it was not used as the reference,
so that the reference definition matches that of the four CELLxGENE cohorts of Methods 4.1.

The panels were fixed and frozen, with the thresholds above, before any formal gating run
(`configs/lineage2_panels_frozen.json`, md5 `447d0240f9d83e6774778413b6955db7`; `LINEAGE2_PANEL_FREEZE.md`).
For the kidney the four-compartment and audit panels were those of Methods 4.2 with the epithelial
compartment as the target and no gene change (target key `epi`; the two single-marker rules use EPCAM and KRT8; primary
endpoint LRP2, sensitivity endpoint VCAM1). For PBMC the four compartments (T, B, myeloid, NK) and the
disjoint audit sets were newly defined: T `CD3D, CD3E, CD3G, TRAC, TRBC2, CD6, CD28, ICOS`; B `MS4A1,
CD79A, CD79B, CD19, BANK1, CD22, TNFRSF13C, IGHM, IGKC, MZB1`; myeloid `CD14, LYZ, CD68, CSF1R, MS4A7,
S100A8, S100A9, VCAN, FCER1G, TYROBP, CST3, LST1, AIF1, C1QA, C1QB, IRF7, CLEC4C`; NK `KLRF1, NCAM1,
NCR1, KLRD1, IL2RB, XCL1, XCL2, KLRB1`; audit T `CD247, CD40LG, LCK, ZAP70, THEMIS, CD5, TRAT1, ITK,
SH2D1A`, B `PAX5, TCL1A, FCRL1, FCER2, CR2, BLK, POU2AF1, SPIB`, myeloid `ITGAM, CD33, CSF2RA, FPR1,
SERPINA1, LGALS3, CTSD, MS4A6A, CD36, MSR1`, NK `GNLY, NKG7, PRF1, GZMB, GZMA, CST7, FGFBP2, SPON2,
CX3CR1`; the two single-marker rules use CD3D and CD3E; primary endpoint IL7R, sensitivity endpoint GZMB. The T-cell panel
deliberately omits CD2, CD4, CD8A/B and IL7R (shared with NK cells or the endpoint), and the NK panel
omits the cytotoxic genes used as the sensitivity endpoint.

Donor thresholds, scoring, clustering, single-marker calls and the two endpoint definitions were exactly
those of Methods 4.2 and 4.3, with one implementation addition: the OneK1K file was processed with each
worker reading only its donor's slice of the array (backed mode), which was verified to reproduce the
in-memory per-donor output byte-for-byte on two donors. Pooled precision, recall and call ratio use all
donors passing the cell-count thresholds, including donors with no called cell (they contribute zero
true positives, zero calls and all reference cells). The endpoint correlation uses donors for whom both
endpoint fractions are defined, which excludes those donors; the compartment-share correlation uses all
retained donors, with a zero-call donor entering at a share of zero. The decision table is the same 2 × 2
classification as in Results 2.1–2.2. Scripts are `code/a12_probe_lineage2.py` (metadata probe),
`code/a13_gate_lineage2.py` (gating), `code/a14_lineage2_summary.py` (summary) and `code/36_figA7.py`
(Fig. 7).

---

# 5　Data and code availability

Per-donor tables (called, TP, FP, FN, `p`, `q`, `k`, endpoint, reference endpoint and displacement; 704 rows: 390 retained and 314 excluded donors), the
cohort-level summary tables, the simulated curves and the resampling outputs are provided as additional
files (Additional files 1–3 and 6). The second-lineage extension adds two per-donor gate tables (77 screened
kidney donors including 73 retained, and 981 screened PBMC donors including 975 retained; concatenated in Additional file 6, Table S10) and four summary tables under `results/lineage2/`
(dataset scale, unit summaries, overview, decision counts), together with the frozen panel definitions
in `LINEAGE2_PANEL_FREEZE.md` and `configs/lineage2_panels_frozen.json`; the two input files are pinned
by CELLxGENE dataset version and md5 in Methods 4.7. The analysis scripts are plain Python, are listed with their output tables
in the repository README, and regenerate every table from the raw cohort files with fixed seeds; every
number quoted in the text is checked against a results table by the executable check described in
Methods 4.6. The repository is public at https://github.com/yitaoyitaoyitao/xfer-diagnosis; the earlier
release v1.1.0 is archived at doi:10.5281/zenodo.25313950, and the revision analysed here is archived at
doi:⟨Zenodo DOI for this revision, to be inserted at submission⟩ with code commit ⟨commit hash⟩.

## 5.1　Additional files

**Additional file 1** (`supplementary/Additional_file_1.xlsx`), six tables (sheets S1–S6; each also written
as a separate CSV, `supplementary/Table_S1…S6_*.csv`).

| Table | Content | Rows | Source script |
|---|---|---|---|
| S1 | Per-donor contingency and displacement: called, TP, FP, FN, `p_tp`, `q`, `k`, endpoint, reference endpoint `p` and `d = endpoint − p`, one row per donor | 704 | `a5_gate.py`, `a6_merge_units.py` |
| S2 | Cohort-level summary: donors retained; donors skipped at the a5_gate stage and GEO samples excluded at the sample-QC stage (separate columns `n_donors_skipped_a5gate` and `n_geo_samples_excluded`); median and range of target cells per donor; cells per cohort | 6 | `a_text_support.py` |
| S3 | The 30 dataset-by-rule matrix: rho (endpoint and compartment share), donors in rho, pooled and median precision, recall and call ratio per unit, with the raw two-sided p-value and Benjamini–Hochberg q (30 units) | 30 | `a6_merge_units.py`, `a6_rho_comp.py` |
| S4 | Coupling quantities: β̂, compression factor, contrast bias and endpoint bias per cohort, with donor-level bootstrap 95% CI for β̂, the fixed-split sensitivity, and the continuous-abundance sensitivity (log–log and Theil–Sen slopes, 35th/65th-percentile cut-offs) | 2 | `a_coupling_fold.py`, `a15_beta_bootstrap_ci.py`, `a16_continuous_abundance_sensitivity.py` |
| S5 | Simulated curves: dilution, dilution with binomial true positives, a heterogeneity sweep at the fitted dispersion, coupling sweep and null cohorts, with the parameters each was run at | 142 | `30_dilution_sim.py`, `31_coupling_sim.py` |
| S6 | Endpoint-sampling reference per cohort: median, central interval and half-width | 30 | `a_rho_floor_obs.py` |

**Additional file 2** (`supplementary/Additional_file_2.pdf`, generated by `a_suppl_rules_pdf.py`), the rule-level definitions and panel gene lists of Methods 4.2 reproduced
as a one-page supplement, so that the gating rules can be applied without the repository.

The per-donor by rule decomposition used for the mixture-identity check (1,459 donor-by-rule
combinations, `dataset`, `donor`, `rule`, `called`, `n_fp`, `ptil_obs`, `ptil_pred`, residual) is
provided as Additional file 3 (`.csv`, `supplementary/Additional_file_3.csv`).

**Additional file 4** (`supplementary/Additional_file_4.xlsx`, Table S7), the operating points of the R2 off-target-fraction diagnostic (Fig. 6c): for each of
the three definitions of the off-target fraction and each of the eight candidate thresholds (24 rows, including the 0.15 [F250] and 0.50 [F251] levels used in the two branches), `n_pass`, `n_flag`, `pass_bad_n` (passed units with precision below 0.5), `flag_good_n` (flagged units with precision at or above 0.5) and the corresponding fractions, computed on the donor-by-rule combinations of the calibration set (lung and pancreas donors).
These are the source for Fig. 6c and for the two-way cost at 0.15 [F250] and 0.50 [F251] quoted in §2.7.

**Additional file 5** (`supplementary/Additional_file_5.xlsx`, Table S8), samples screened, donors retained and exclusion reasons per
cohort (sheet S8; also `supplementary/Table_S8_cohort_inclusion.csv` and `.md`, generated by `a_suppl_inclusion.py`): the
inclusion rule applied per cohort, the number of screened and retained samples, the reason each excluded
sample failed, and for `GSE176078` the two conventions used in the text (23 retained donors; all 26
sequenced samples, open symbols in Figs. 2b and 3b).

**Additional file 6** (`supplementary/Additional_file_6.xlsx`), fifteen tables that support the per-sample, second-lineage, calibration and
sensitivity statements: S9, per-sample precision for the 26 GSE176078 samples (sample, `cid`, called cells, author-annotated reference cells, true positives, precision, endpoint, reference endpoint and total cells; 26 rows); S10, the two second-lineage per-donor gate tables (KPMP 77 rows and OneK1K 981 rows, 1,058 rows in total; tissue-specific compartment columns are left blank for the other dataset); S11, the beta-binomial overdispersion sensitivity of the endpoint-sampling reference (24 rows); S12, the ten calibration units (2 datasets × 5 rules; 15 [F536] lung and 12 [F537] pancreas donors): median true off-target fraction, median precision, donors with precision below 0.5, and median, violation count, slack and Spearman rho of the `pur1`, `pur2` and `purInd` readings (10 rows); S13, a per-donor record of whether SFRP4
was among the highly variable genes entering the cluster-level (`ruleB`) and reference-informed (`ruleC`) clustering, with
the replayed and frozen call counts of both rules (390 [F219] rows); S14, the endpoint sensitivity summary with the SFRP4 and COL4A1 values of the 30-unit rho line, the four-cell tally, the rho–precision association, the count of flipped rho-line verdicts and the association by rule subgroup (pooled, the two clustering rules, the cell-level score rule, the three non-clustering rules) side by side; S15, the 30 units under both endpoint genes (rho, pass verdict, pooled precision, compartment-share rho); S16, the COL4A1 endpoint per donor (author-domain and gated-domain positive fractions for the five rules, high-variable-gene membership; 390 [F219] rows); S17, the candidates screened for the sensitivity endpoint (per-cohort median positive fractions, specificity and high-variable-gene membership, ranked by the pre-specified, data-dependent rule; 61 rows); S18, the per-label composition of the broad reference for all six cohorts (one row per dataset × author label: cell count, donors, share of all cells and of the reference, and flags for inclusion in the broad and narrow references; 107 rows); S19, the cohort-level reference composition summary (6 rows: reference and narrow-reference cell counts, share of all cells, reference labels and excluded labels); S20, the narrow-reference results for the five rules in the two cohorts that yielded units, colon and lung (10 rows: donor counts, pooled precision, recall and call ratio, endpoint and compartment-share rho, and pass decisions); S21, the same units under the broad and narrow references side by side for the three CELLxGENE cohorts (15 rows, including the pancreas rows with no narrow-reference unit); S22, narrow-reference donor screening and retention per cohort (3 rows); S23, narrow-reference 2×2 pass tallies per cohort and overall (4 rows).

**Additional file 7** (`supplementary/Additional_file_7.pdf`), Supplementary Figure S1 (Fig. S1): the null-cohort simulation described in Methods 4.5, shown as a figure. Donors are paired by reference-defined abundance and the group label is randomised within each pair; the figure gives, across 300 simulated cohorts at each beta, the percentage in which endpoint rho reaches the 0.85 [F252] working line and the percentage in which a two-sided Mann-Whitney test on the endpoint rejects at p < 0.05, with the compartment-share test rejecting in none. The PDF contains the figure and its full legend; source data are in Additional file 1, Table S5.

The four workbooks are assembled from the frozen tables under `results/` by `a_suppl_pack.py`;
no value in them was typed by hand.

