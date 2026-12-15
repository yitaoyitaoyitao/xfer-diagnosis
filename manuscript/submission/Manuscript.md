# A rank correlation above threshold does not certify that an annotated compartment is fit for quantitative use

## Abstract

**Background.** Single-cell atlases are sorted into cell compartments by marker gating or label transfer before comparison, and these compartments serve as denominators for abundance and cell-state analyses. The usual check is a cross-donor Spearman rank correlation between computed and author-annotated compartments, with ρ ≥ 0.85 treated as a pass. We asked whether a statistic that certifies an ordering can stand in for quantitative fidelity.

**Results.** We applied five gating rules to six datasets from four organs (390 donors; three tumour and three non-tumour samples) and scored every call against the authors' labels, taken as a reference rather than truth. For the baseline rule ρ ran from 0.468 to 0.983 while pooled precision ran from 0.270 to 0.928, and the rank association between them changed sign across rules (30 dataset-by-rule units; from −0.43 to +0.66). At the donor counts in common use the threshold has little resolution: a gate making no classification error, resampled from the observed counts, gave a median ρ of 0.804 in pancreas (12 donors) and 0.882 in lung (15 donors), so a correct gate would fail more often than it passes. ρ also follows the cross-donor dispersion, not the magnitude, of the endpoint displacement (a descriptive relation whose slope varies between organs). In lung, freezing the contamination share raised ρ from 0.468 to 0.929, whereas freezing the positive rate among misassigned cells left it at 0.486. The error reaches abundance contrasts: in one breast cohort a true contrast of 3.97-fold was reported as 2.90-fold. An automated annotator raised pancreatic precision from 0.262 to 0.909 while ρ moved from 0.885 to 0.938; that annotator was trained on author labels and is not an independent reference.

**Conclusions.** A rank correlation above the conventional threshold reports a surviving ordering, not a quantitatively usable compartment, and from counts alone only upper bounds on precision and recall can be obtained. We propose reporting donor counts, the call ratio per donor, off-target purity and, where reference counts exist, the endpoint displacement: disqualifiers that can exclude an unusable transfer but cannot certify a usable one.

**Keywords:** cell type annotation; label transfer; rank correlation; single-cell atlas; annotation error; reporting standard

---

# 1　Background

Atlas-scale single-cell references are almost always compared after each cell has been sorted into a
compartment, and the sorting is done either by hierarchical marker gating [1] or by label transfer from
a reference [2,3]. Once that step is accepted the compartment becomes a denominator: per-cell
transcript profiles, marker enrichment, abundance contrasts and compositional comparisons are all
computed inside it, and any cell the rule placed wrongly enters every one of those quantities. The
error is therefore not a nuisance term added at the end but a structured confound that travels with the
biology being studied, because the transcripts that drive a gating decision are the same transcripts
that respond to the condition being compared [4]. Ambient RNA is the clearest mechanistic case: its
composition changes with chemistry and with dissociation, and it has been shown both to create and to
mask cell types outright [11,12].

The field has solved two neighbouring problems without solving this one. Cell-level uncertainty is
largely solved: consensus schemes quantify how confident each label transfer is [2,3], and supervised
approaches learn a per-cell credibility score where labels are missing [5]. The annotation algorithms
themselves have been benchmarked extensively [7], and annotation workflows are now guided by published
protocols [8]. The choice of annotation
algorithm itself has been benchmarked extensively [7,8], and harmonisation schemes now map labels across
tissue and atlas [9,10], so the label vocabulary is no longer the obstacle. Dataset-level compatibility
has also been treated: a recent framework projects a query set into a reference subspace and measures
distributional agreement, so that a poorly matched query can be flagged before annotation [6]. Labels have also been harmonised
across tissues and atlases [9,10]. Neither answers the question a practitioner asks once annotation is
done: can this compartment be used quantitatively in this cohort.

The proxy that practice has settled on is a rank correlation. The per-sample fraction of target cells
called by the rule is compared with the same fraction read from a reference annotation, the two are
correlated across samples, and a Spearman ρ above a conventional line (the representative value is
the customary cutoff) is reported as evidence that the transfer succeeded. The proxy is attractive because it is
cheap, needs no labels beyond a reference count, and happens to be blind to the perturbation that is
hardest to notice: a rule that dilutes a compartment uniformly multiplies every sample's fraction by
the same constant, and a rank correlation cannot see that constant. Whether the constant is 1.0 or 0.6
is, however, the entire question, since it sets the magnitude of every downstream effect.

Our approach is to test the proxy where a reference annotation exists (Fig. 1), so that the quantity ρ
is meant to stand in for can actually be computed. We assembled six single-cell cohorts spanning four organs and
both tumour and non-tumour tissue, applied five gating rules to each, and scored every call against the
authors' own labels. We then asked three questions in sequence: what the relationship between ρ and
annotation precision actually is across cohorts; what an ρ threshold can resolve given the donor
counts and target-cell counts that are actually available; and what the annotation error does to the
quantities ρ is supposed to protect, namely abundance contrasts and endpoint shifts.

---

# 2　Results

## 2.1　Rank correlation and annotation precision dissociate

Six datasets times five rules give 30 dataset-by-rule units. For the baseline rule (four-compartment
score gating; §6.2) ρ runs from 0.468 in lung to 0.983 in colon, while pooled precision
over the same six units spans 0.270 to 0.928. The two are only weakly related: across all
30 units the Pearson correlation is 0.24 and the rank correlation 0.20; and split by
rule the rank association does not even keep its sign, one rule gives −0.43, another +0.66, and a third, cluster-level bulk correlation, +0.60
; the first and third belong to the same rule family, so even the sign is not a property of the
method (Fig. 5a). The observation is descriptive: within one rule family the sign inverts, so the hypothesis that
ρ and precision move together does not hold on these data and would need to be retested on data
where the signs do agree.

The dissociation is visible inside single organs as well. In the pancreas the baseline rule returns ρ
0.846 with pooled precision 0.270, while the cluster-level rule returns a higher ρ, 0.939
, at a lower precision, 0.135: under a fixed threshold the two point in opposite directions.
The reverse pairing occurs in colon, where the baseline rule reaches ρ 0.983 at precision 0.842
 and cluster-level bulk correlation reaches a slightly lower ρ at higher precision. Taken
together, the two pairings show that passing a threshold carries no consistent information about
precision, in either direction (Figs. 1a, 2a).

## 2.2　One threshold, one marker, three organs, three behaviours

The most reproducible demonstration uses one marker and one threshold: `COL1A1` at log-normalised
expression ≥ 1, the same convention used for calling a target cell positive. Applied unchanged to three
organs (Fig. 5a) it over-calls by a factor of 4.21 in lung, calls only 60% of the true compartment in fetal
pancreas, and is close to parity in colon. These are count ratios, not model outputs: the
lung figure comes from 11,640 calls against 2,765 reference cells, the pancreatic figure
from 1,322 calls against 2,191 reference cells. With the threshold and the marker held
fixed, the three behaviours can only reflect tissue-level differences in expression and ambient
contamination, not any choice made by the analyst.

The same numbers show why precision and recall must be reported together. In lung the error is almost
entirely false positive, so precision falls to 0.209 while recall stays at 0.881; in
pancreas the direction reverses and recall is the damaged side, 0.308, at a precision of 0.511
 (Fig. 5a). Reporting only one of the two describes the same failure as an over-call or as an under-call
depending on which was chosen. Direction, by contrast, can be read off the call ratio alone, without
any label beyond the reference count, which is what makes it a practical diagnostic (Figs. 1a, 2b).

## 2.3　What a threshold can resolve at realistic sample sizes

The threshold line is used as a property of the method. It is a property of the sample size. For each
cohort we computed the ρ that a gate making no classification error at all would obtain, resampling
the endpoint estimate from the observed cell counts (2,000 draws per cohort, seed 0). Such an
error-free gate returns a median ρ of only 0.804 in the pancreas, where 12 donors contribute a
median of 87 target cells each, and 0.882 in lung, where 15 donors contribute a median of
128. The interval around the pancreatic value has a half-width of 0.279.
At those sample sizes an error-free gate therefore fails the threshold more often than it passes, and
the line separates neither good gates from bad ones (Fig. 2a).

The ceiling closes only when the sample grows. In colon, where 285 donors contribute a median of 250
target cells, the same error-free gate reaches 0.968 with a half-width of 0.011,
and the threshold acquires upward resolution. Colon is also the only cohort in which an observed value
exceeds the error-free median, by 0.015, and the unit that does so, at 0.983, is not the
most accurate rule in that cohort. Resolution therefore does not return information: what sample size restores is the measurability of an
ordering, not the measurability of correctness (Fig. 5b).

This has a direct consequence for reading the threshold. The observed ρ of both breast cohorts and of
the colon cohort lies inside the interval that a completely error-free transfer would produce, and the
transfers concerned are known to be imperfect: GSE176078 over-calls by 1.72-fold at precision
0.582, and GSE198732 fails on the recall side, at 0.735. ρ reports neither. Retaining the
three GSE176078 samples that fall below the 20-cell donor floor (open symbols in Figs. 1b, 2b) gives ρ
0.867 and pooled precision 0.573; both verdicts are unchanged. The one value
outside its interval is the lung value of 0.468, far below the error-free median, yet that
cohort's precision is 0.753, not the worst in the study. ρ thus has downward resolution only,
and its downward signal says that an ordering was disturbed, not that the compartment was assigned
correctly.

## 2.4　Rank correlation does not track the process that generates the error

We next asked what ρ follows. Writing the observed endpoint as a contamination-weighted mixture gives
a per-sample shift of `d_i = k_i (q_i − p_i) / (1 + k_i)`, where `k_i` is the contamination share, `q_i`
the positive rate among misassigned cells and `p_i` the positive rate among correctly assigned cells.
Uniform dilution across donors multiplies every sample's fraction by one constant: simulated precision falls over the whole range while ρ does not move (Fig. 3b), which is the case the proxy cannot see. The identity reproduces the observed endpoints to within 9.4e-07 across 1,459 donor-by-rule
combinations. ρ depends on the cross-sample dispersion of `d` relative to the spread of `p`, not on its
magnitude: fitted over the 15 units of the three original organs, ρ falls with `sd(d)/sd(p)` at a slope
of −0.67 with R² = 0.81. Where an organ's dispersion and magnitude co-vary the fit breaks
down, which is what the per-organ slopes spanning −1.59 to −0.15 express.

Two consequences follow and both are testable. First, if dispersion rather than magnitude drives ρ,
freezing the contamination share should restore the ordering while freezing the misassigned cells'
positive rate should not: in lung, where ρ is 0.468, freezing `q` leaves ρ at 0.486
while freezing `k` restores it to 0.929. Second, if what protects the ordering is the alignment of
`q` with `p` rather than the amount of contamination, breaking that alignment should cost more than the
contamination: in colon, where `q` is genuinely over-dispersed (φ from 5.14 to 30.03) and
ρ still holds at 0.983, permuting the `q`–`p` pairing places the observed ρ above the 97.5th
percentile of the permuted distribution in five of five rules, by margins of +0.023 to +0.047.

Neither consequence supports a threshold reading, because dependence on dispersion is exactly why ρ is
insensitive to magnitude (Figs. 1c, d, 3a, d). It is also why the compression documented in §2.5 can coexist with
ρ values above 0.9 (Fig. 4b).

## 2.5　Annotation error reaches abundance contrasts, in a computable direction

Where the contamination share is coupled to true abundance, the error does not cancel in a between-group
comparison. With a yield factor μ that declines with abundance, β = ½·ln(μ_high/μ_low), the observed
log-fold-change in compartment abundance differs from the true one by exactly 2β/ln2; once β is measured
the relation carries no free parameter. In GSE176078 (n = 23) the measured β is −0.158, and the
observed abundance contrast of 2.90-fold stands against a true contrast of 3.97-fold: the
reported enrichment is 0.73 times the truth. The endpoint shift is compressed less, from 1.07-fold
 to 1.52-fold, so the ratio of the two contrasts falls from 3.71 to 1.91. The same
computation in GSE198732 (n = 26) gives a compression to 0.61 times and a contrast ratio falling
from 2.82 to 1.32 (Figs. 4a, c, d).

Two qualifications belong to the number rather than to a footnote. The GSE176078 estimate is
directionally consistent with the second cohort but not individually significant (p = 0.055);
only the GSE198732 coupling is significant on its own (p = 6.6e-10). And since both measured β are
negative, the reported abundance contrasts are lower bounds on the truth rather than overstatements. The
state contrast is a separate matter, because its bias depends on the failure mode rather than on the
coupling alone. Over-calling pulls the endpoint towards the positive rate outside the compartment, so the
same coupling that compresses the abundance term displaces the state term in the opposite direction.
Under-calling removes cells in proportion and leaves the endpoint ratio unchanged as long as every sample
stays below parity, which in GSE198732 holds for |β| up to ln(1/μ̄) = 0.36 at μ̄ = 0.70;
past that point samples switch to over-calling and the bias returns (Fig. 4d, f). A pipeline that reports
an enrichment and a state contrast from one compartment therefore puts them on different scales only when
the coupling moves the yield across parity; where it does not, only the abundance term is compressed. Over the 30 units the two thresholds disagree in both directions: 5 pass the
correlation threshold with precision below the usable line and 6 fail it while precision is at or
above that line (Fig. 5a, c).

## 2.6　An automated annotator raises precision without repairing the dissociation

If the low precision in some units were an artefact of our own gating, a published annotator should fix
it. We repeated the comparison in three datasets with CellTypist in place of the local rule, on the same
donors. Precision does improve: by 0.648 in the pancreas, and in lung and colon as well. In the pancreas, where the dissociation is most visible, CellTypist raises precision from 0.262
 to 0.909 while ρ moves only from 0.885 to 0.938. Both implementations pass
the threshold in that dataset, and the difference between them is invisible to it.

The comparison carries a limitation that must travel with it: CellTypist models are trained on author
labels, so agreement with the author domain is expected and the annotator is not an independent
reference. It shows that low precision is partly a property of the local rule; it does not show that
either implementation is correct. The two analyses also use different donor-inclusion rules — the main
matrix requires at least 20 author-annotated fibroblasts, the paired comparison only 300 cells and a
matchable donor — so one dataset yields two ρ values (lung 0.468 versus 0.600, pancreas
0.846 versus 0.885), and paired numbers should not be mixed with matrix numbers in a single
sentence.

---

# 3　Discussion

## 3.1　What the result does and does not say

The conclusion is not that rank correlation is uninformative in general. At the sample sizes studied it
retains downward resolution, and it detected the one cohort whose ordering was genuinely disturbed. The
conclusion is that a pass at a fixed threshold is not evidence of quantitative fidelity, for two reasons:
a zero-error gate attains less than the threshold at the donor counts in common use, so a pass carries
no upward information; and ρ follows the dispersion of the endpoint error rather than its magnitude,
so a pass carries no information about the size of the bias either. Both halves are needed — either one
alone can be answered by a counter-example from these data.

## 3.2　Why the certificate cannot exist

`precision = TP/called`, `recall = TP/author`, and `TP ≤ min(called, author)`. Hence `precision ≤
1/ratio` when the rule over-calls and `recall ≤ ratio` when it under-calls, with `ratio =
called/author`. Both bounds are computed from two counts and are exact. No corresponding lower bound
exists: without labels, nothing observable tells you how many of the called cells are correct, because
the question concerns the intersection of two sets of which only one is available. Any statistic that
appears to supply such a lower bound is computing an upper bound under another name or measuring
something else. The deliverable can therefore only be a set of cheap disqualifiers, never a cheap
certificate, and ρ's failure is structural rather than incidental. Which of the two bounds binds is
read off the sign of the call ratio (Fig. 6b).

## 3.3　A minimum reporting set

We propose that a transfer be reported with four quantities, each either free or requiring only a
reference count. **R0**, the number of donors and the median and range of target cells per donor, which
together set the width of the bounds and the resolution of any rank correlation. **R1**, the call ratio
per donor, as both pooled value and median, with a two-sided sentinel of 0.85 to 1.30 derived from the
bounds above. **R²**, the off-target purity computed from a marker panel disjoint from the gating panel,
reported together with the four quantities without which the reading cannot be interpreted: which
lineages the panel covers, which lineage dominates locally, the ambient level of that lineage's panel,
and the fraction of true target cells on which the target panel is silent. **R3**, where reference counts
exist, the displacement `d_i` and its decomposition into `k_i`, `q_i` and `p_i`, since the dispersion of
`d` is what the rank correlation actually measures.

Fig. 6 gives the corresponding decision flow; two properties of this set are easy to lose in reporting. First, none of the four is sufficient: falling
inside the sentinels means not excluded, not verified, and writing that a ratio inside the sentinel range is therefore usable
reproduces the error this work is about. Second, the third bound is one-sided, and how
one-sided depends on the tissue: where the panel does not represent the locally dominant off-target
lineage, contamination is under-reported two- to three-fold and low readings are not evidence of
anything, while where it does represent that lineage, readings above 0.5 were disqualifying in 18 of 18
evaluated combinations. Cheap disqualifiers and no cheap certificate: that asymmetry is what a transfer
diagnostic should target, and it is why we do not propose a better threshold.

## 3.4　Boundaries

Our β estimates take the author annotation as truth, so the compression factors are diagnostic upper
bounds on the effect rather than deployable estimates, and a cohort whose reference is itself displaced
would show less coupling. The groups used to estimate β are split at the median of true abundance, which
makes the contrast far larger than a biological effect, so compression is reported as a difference in
log-fold-change and is not extrapolated to an absolute effect size. The common upstream of μ and
abundance — sequencing depth, dissociation efficiency, compartment purity — is not decomposed here, so
the claim is that the bias is observable, directionally consistent and computable in magnitude, not that
its cause has been identified. The reported quantities are also compositional: relative abundance cannot
be read as absolute abundance across cohorts [13], which independently limits how far any contrast
reported here can be carried. No measurement supports |β| above 1, and the curves are drawn only to ±1. The reported quantities are also
compositional: relative abundance cannot be read as absolute abundance across cohorts [24], and the
general problem of comparing compartments across heterogeneous designs remains among the open challenges
of the field [25].
Finally, the cohort structure is uneven: breast contributes three datasets, two tumour and one
non-tumour, so four organs is not four independent tissue contrasts.

---

# 4　Methods

## 4.1　Cohorts

Six public single-cell cohorts were used, spanning four organs and both tumour and non-tumour tissue
(Table 1). Four come from CELLxGENE and two from GEO; no cohort was re-annotated, and the authors'
`cell_type` labels were used unchanged as the reference throughout. Sources are Wu et al. for GSE176078
[14], Murrow et al. for GSE198732 [15], the integrated Human Lung Cell Atlas for the lung cohort [16], the
colorectal cancer atlas for the colon cohort [17], and the ARTEMIS TNBC cohort for CZI_TNBC101 [18]. Donors were retained only if the
reference annotation contained at least 20 target-lineage cells (fibroblast, stellate, pericyte,
mesenchymal or stromal, matched case-insensitively, including the abbreviations `CAF`/`CAFs`/`iCAF`/
`myoCAF`); all other cells of that donor were retained, since the misassigned population is what the
analysis is about. This rule removes 3 donors from the lung cohort, 8 from the pancreas cohort
and 303 from the colon cohort, leaving 390 donors in total across the six cohorts.

**Table 1　Cohorts.** Six public cohorts, the donors retained by the target-lineage rule of Methods 4.1
and the number of reference target cells per retained donor.

| Cohort | Organ | Condition | Source | Donors retained | Target cells per donor, median (range) |
|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 285 | 250 (20–8506) |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 222 (55–2741) |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 26 | 326 (48–3318) |
| `GSE176078` | breast | tumour | GEO | 23 | 185 (23–1292) |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 15 | 128 (33–547) |
| `31f657dc` | pancreas | fetal normal | CELLxGENE | 12 | 87 (21–811) |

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
fibroblasts), so the two analyses yield different donor counts and slightly different ρ values for the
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
ceiling on ρ, not a floor, and it is reported as a median with its central interval.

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
| S3 | The 30 dataset-by-rule matrix: ρ, pooled precision, recall and call ratio per unit | 30 | `a6_merge_units.py` |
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

---

# References

1. Novella-Rausell C, Grimes HL, Guibentif C. scGate: marker-based purification of cell types from heterogeneous single-cell and spatial transcriptomics datasets. *Bioinformatics* 2022;38:2624–2630. doi:10.1093/bioinformatics/btac141.

2. Ergen C, Xing G, Xu C, Kim M, Jayasuriya M, McGeever E, Pisco AO, Streets A, Yosef N. Consensus prediction of cell type labels in single-cell data with popV. *Nat Genet* 2024;56:2876–2887. doi:10.1038/s41588-024-01993-3.

3. Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, Mahfouz A. A comparison of automatic cell identification methods for single-cell RNA sequencing data. *Genome Biol* 2019;20:194. doi:10.1186/s13059-019-1795-z.

4. Fu J. Scoring cell types by RNA content: a reusable audit framework and its application to single-cell lactylation claims. *Biol Methods Protoc* 2026. doi:10.1093/biomethods/bpag069.

5. Chang C-J, Hsu C-Y, Liu Q, Shyr Y. VICTOR: validation and inspection of cell type annotation through optimal regression. *Comput Struct Biotechnol J* 2024;23:3464–3472. doi:10.1016/j.csbj.2024.08.028.

6. Christidis A, Ghazi A, Chawla S, Turaga N, Gentleman R, Geistlinger L. scDiagnostics: systematic assessment of cell type annotation in single-cell transcriptomics data. *Brief Bioinform* 2026. doi:10.1093/bib/bbag496.

7. Pasquini G, Rojo Arias JE, Schäfer P, Busskamp V. Automated methods for cell type annotation on scRNA-seq data. *Comput Struct Biotechnol J* 2021;19:961–969. doi:10.1016/j.csbj.2021.01.015.

8. Clarke ZA, Andrews TS, Atif J, Pouyabahar D, Innes BT, MacParland SA, Bader GD. Tutorial: guidelines for annotating single-cell transcriptomic maps using automated and manual methods. *Nat Protoc* 2021;16:2749–2764. doi:10.1038/s41596-021-00534-0.

9. Domínguez Conde C, Xu C, Jarvis LB, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science* 2022;376(6594):eabl5197. doi:10.1126/science.abl5197.

10. Xu C, Prete M, Webb S, et al. Automatic cell-type harmonization and integration across Human Cell Atlas datasets. *Cell* 2023;186(26):5876–5891.e20. doi:10.1016/j.cell.2023.11.026.

11. Caglayan E, Liu Y, Konopka G. Neuronal ambient RNA contamination causes misinterpreted and masked cell types in brain single-nuclei datasets. *Neuron* 2022;110:4043–4056. doi:10.1016/j.neuron.2022.09.010.

12. Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience* 2020;9:giaa151. doi:10.1093/gigascience/giaa151.

13. Roche KE, Mukherjee S. The accuracy of absolute differential abundance analysis from relative count data. *PLoS Comput Biol* 2022;18:e1010284. doi:10.1371/journal.pcbi.1010284.

14. Wu SZ, Al-Eryani G, Roden DL, et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet* 2021;53:1334–1347. doi:10.1038/s41588-021-00911-1.

15. Murrow LM, Weber RJ, Caruso JA, McGinnis CS, Phong K, Gascard P, et al. Mapping hormone-regulated cell–cell interaction networks in the human breast at single-cell resolution. *Cell Syst* 2022;13:644–664.e8. doi:10.1016/j.cels.2022.06.005.

16. Sikkema L, Ramírez-Suástegui C, Strobl DC, et al. An integrated cell atlas of the lung in health and disease. *Nat Med* 2023;29:1563–1577. doi:10.1038/s41591-023-02327-2.

17. Marteau V, Nemati N, Handler K, et al. Single-cell integration and multi-modal profiling reveals phenotypes and spatial organization of neutrophils in colorectal cancer. *Cancer Cell* 2026;44(1):146–165.e14. doi:10.1016/j.ccell.2025.12.003.

18. Yan Y, Lin Y, Kumar T, Bai S, Thennavan A, Li J, et al. Ecotypes of triple-negative breast cancer in response to chemotherapy. *Nature* 2026;654:1088–1097. doi:10.1038/s41586-026-10469-9.

19. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol* 2018;19:15. doi:10.1186/s13059-017-1382-0.

20. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 2019;9:5233. doi:10.1038/s41598-019-41695-z.

21. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B* 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.

22. Wilson EB. Probable inference, the law of succession, and statistical inference. *J Am Stat Assoc* 1927;22:209–212. doi:10.1080/01621459.1927.10502953.

23. Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. New York: Chapman and Hall/CRC; 1994. doi:10.1201/9780429246593.

24. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. Microbiome datasets are compositional: and this is not optional. *Front Microbiol* 2017;8:2224. doi:10.3389/fmicb.2017.02224.

25. Lähnemann D, Köster J, Szczurek E, et al. Eleven grand challenges in single-cell data science. *Genome Biol* 2020;21:31. doi:10.1186/s13059-020-1926-6.

---

# Declarations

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
https://github.com/yitaoyitaoyitao/xfer-diagnosis, archived at Zenodo (DOI: 10.5281/zenodo.25238311;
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
