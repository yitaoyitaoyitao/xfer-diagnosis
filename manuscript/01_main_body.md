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

The proxy that practice has settled on is a rank correlation. Two per-sample fractions can be ranked
across samples: the share of all cells that fall in the target compartment, and the **endpoint**, the
marker-positive fraction of cells inside the compartment. For each, the fraction computed from the
cells the rule called is correlated with the same fraction read from a reference annotation, and a
Spearman rho above a conventional line (the representative value is the customary cutoff) is reported
as evidence that the transfer succeeded. Unqualified "rho" in this paper is the endpoint correlation,
the quantity the displacement and the state contrast analysed below are defined on; the
compartment-share correlation is reported alongside it (§2.3). The proxy is attractive because
it is cheap, needs no labels beyond a reference count, and happens to be blind to the perturbation
that is hardest to notice: a rule that dilutes a compartment uniformly multiplies every sample's
fraction by the same constant, and a rank correlation cannot see that constant. Whether the constant
is 1.0 or 0.6 is, however, the entire question, since it sets the magnitude of every downstream
effect.

Our approach is to test the proxy where a reference annotation exists (Fig. 1), so that the quantity rho
is meant to stand in for can actually be computed. We assembled six single-cell cohorts spanning four organs and
both tumour and non-tumour tissue, applied five gating rules to each, and scored every call against the
authors' own labels. We then asked three questions in sequence: what the relationship between rho and
annotation precision actually is across cohorts; what an rho threshold can resolve given the donor
counts and target-cell counts that are actually available; and what the annotation error does to the
quantities rho is supposed to protect, namely abundance contrasts and endpoint shifts.

---

# 2　Results

## 2.1　Rank correlation and annotation precision dissociate

Six datasets times five rules give 30 dataset-by-rule units. For the baseline rule (four-compartment
score gating; §6.2) rho runs from 0.468 [F41] in lung to 0.983 [F46] in colon, while pooled precision
over the same six units spans 0.270 [F99] to 0.928 [F49]. The two are only weakly related: across all
30 units the Pearson correlation is 0.24 [F103] and the rank correlation 0.20 [F114]; and split by
rule the rank association does not even keep its sign, one rule gives −0.43 [F115], another +0.66 [F118], and a third, cluster-level bulk correlation, +0.60
[F132]; the first and third belong to the same rule family, so even the sign is not a property of the
method (Fig. 5a). The observation is descriptive: within one rule family the sign inverts, so the hypothesis that
rho and precision move together does not hold on these data and would need to be retested on data
where the signs do agree.

The dissociation is visible inside single organs as well. In the pancreas the baseline rule returns rho
0.846 [F146] with pooled precision 0.270 [F99], while the cluster-level rule returns a higher rho, 0.939
[F43], at a lower precision, 0.135 [F42]: under a fixed threshold the two point in opposite directions.
The reverse pairing occurs in colon, where the baseline rule reaches rho 0.983 [F46] at precision 0.842
[F45] and cluster-level bulk correlation reaches a slightly lower rho at higher precision. Taken
together, the two pairings show that passing a threshold carries no consistent information about
precision, in either direction (Figs. 1a, 2a).

## 2.2　One threshold, one marker, three organs, three behaviours

The most reproducible demonstration uses one marker and one threshold: `COL1A1` at log-normalised
expression ≥ 1, the same convention used for calling a target cell positive. Applied unchanged to three
organs (Fig. 5a) it over-calls by a factor of 4.21 [F84] in lung, calls only 60% of the true compartment in pancreas [F85], and is close to parity in colon [F86]. These are count ratios, not model outputs: the
lung figure comes from 11,640 calls against 2,765 reference cells [F141] [F142], the pancreatic figure
from 1,322 calls against 2,191 reference cells [F139] [F140]. With the threshold and the marker held fixed, the three behaviours reflect tissue-level differences in
expression and ambient contamination, not any choice made by the analyst. In the pancreas, where the
cohort aggregates four adult studies with three assays (Methods 4.1), these differences are mixed with
study composition (Table 1; Additional file 5, Table S8).

The same numbers show why precision and recall must be reported together. In lung the error is almost
entirely false positive, so precision falls to 0.209 [F137] while recall stays at 0.881 [F138]; in
pancreas the direction reverses and recall is the damaged side, 0.308 [F136], at a precision of 0.511
[F135] (Fig. 5a). Reporting only one of the two describes the same failure as an over-call or as an under-call
depending on which was chosen. Direction, by contrast, can be read off the call ratio alone, without
any label beyond the reference count, which is what makes it a practical diagnostic (Figs. 1a, 2b).

## 2.3　What a threshold can resolve at realistic sample sizes

The threshold line is used as a property of the method. It is a property of the sample size. For each
cohort we formed a finite-cell endpoint-sampling reference: each donor's observed author proportion was
held fixed and the endpoint was re-estimated from its target cells, `p̂_i ~ Binom(n_i, p_i)/n_i`, over
2,000 draws per cohort (seed 0). This is not the outcome of an error-free gate — a gate whose called
domain coincided with the reference domain would return rho = 1 by construction — but the spread
produced by reading an endpoint from a finite number of target cells. Its median is 0.804 [F108] in the
pancreas, where 12 donors contribute a median of 87 target cells each [F122], and 0.882 [F110] in lung,
where 15 donors contribute a median of 128 [F121]; the interval around the pancreatic median has a
half-width of 0.279 [F101]. At these target-cell counts the sampling reference itself lies across the
conventional threshold, so the line cannot separate sampling fluctuation from a displaced endpoint
(Fig. 2a, 5b).

The reference narrows only when the sample grows. In colon, where 285 donors contribute a median of 250
target cells [F123], its median is 0.968 [F109] with a half-width of 0.011 [F102], and the threshold
acquires upward resolution. Colon ruleA is also the only baseline unit whose observed rho, 0.983 [F46],
lies above its sampling interval (upper edge 0.976 [F206]); it exceeds the median by 0.015 [F144] and is
not the most accurate rule in that cohort [F45]. Resolution therefore does not return information: what
sample size restores is the measurability of an ordering, not the measurability of correctness
(Fig. 5b).

Across the 30 dataset-by-rule units the observed endpoint rho lies below its sampling interval in 19
[F207], inside it in 9 [F208] and above it in 2 [F209]. For the baseline rule it lies below the lower
edge in three cohorts [F210] — lung at 0.468 [F41], CZI_TNBC101 at 0.929 [F52] (lower edge 0.975
[F205]) and GSE176078 at 0.935 [F01] (lower edge 0.949 [F200]) — inside the interval in two [F211]
(pancreas 0.846 [F146]; GSE198732 0.899 [F04]) and above it in colon only [F212]. Both GEO breast
cohorts are known to be imperfect: GSE176078 over-calls by 1.72-fold [F03] at precision 0.582 [F02],
and GSE198732 fails on the recall side, at 0.735 [F145]. Yet the sampling comparison places GSE176078
below the lower edge of its interval and GSE198732 inside it, and rho reports neither failure as a
positive. Retaining the three GSE176078 samples that fall below the 20-cell donor floor (open symbols in
Figs. 1b, 2b) gives rho 0.867 [F170] and pooled precision 0.573 [F171]; both verdicts are unchanged.
Lung has the lowest observed rho, 0.468 [F41], far below its lower edge, yet its precision is 0.753
[F40], not the worst in the study. rho thus has downward resolution when the observed ordering is worse
than finite-cell sampling would produce, and its downward signal says that an ordering was disturbed,
not that the compartment was assigned correctly.

Which fraction is ranked is itself a choice, and it changes the verdict at the threshold. Ranking the
compartment's share of all cells instead of the endpoint gives 0.925 [F190] in the lung cohort
(`01ff5cf0`), 0.967 [F191] in the colon cohort, 0.420 [F192] in the pancreas cohort, 0.956 [F193] in
`CZI_TNBC101`, 0.910 [F187] in GSE176078 and 0.748 [F188] in GSE198732, and 0.782 [F189] across all
26 sequenced samples of GSE176078 (Table 2). The endpoint definition is primary here because the
displacement of §2.4 and the state contrast of §2.5 are endpoint quantities. The pass above is
specific to that definition: GSE198732 passes on the endpoint correlation (0.899 [F04]) but falls
below the conventional line when compartment share is ranked, so a practitioner ranking compartment
size would have flagged it. The dissociation itself does not depend on the choice — GSE176078 passes
under either definition (0.935 [F01] and 0.910 [F187]) at precision 0.582 [F02] — but which cohorts
pass does (Table 2). Across all 30 dataset-by-rule units the two definitions also disagree in both
directions: 20 [F194] pass on the endpoint definition and 17 [F195] on compartment share, and 9
[F198] units change verdict (6 [F196] pass only on endpoint, 3 [F197] only on compartment share;
Table S3).

**Table 2　Each cohort under the two definitions of rho (ruleA).** Endpoint: marker-positive fraction
inside the compartment (primary; unqualified rho in the text). Compartment share: target cells as a
fraction of all cells in the sample.

| Cohort | Organ | n | rho, endpoint | rho, compartment share |
|---|---|---|---|---|
| `01ff5cf0` | lung | 15 | 0.468 [F41] | 0.925 [F190] |
| `05a8c945` | colon | 285 | 0.983 [F46] | 0.967 [F191] |
| `31f657dc` | pancreas | 12 | 0.846 [F146] | 0.420 [F192] |
| `CZI_TNBC101` | breast | 29 | 0.929 [F52] | 0.956 [F193] |
| `GSE176078` | breast | 23 | 0.935 [F01] | 0.910 [F187] |
| `GSE198732` | breast | 26 | 0.899 [F04] | 0.748 [F188] |
| `GSE176078`, all sequenced samples | breast | 26 | 0.867 [F170] | 0.782 [F189] |

## 2.4　Rank correlation does not track the process that generates the error

We next asked what rho follows. Writing the observed endpoint as a contamination-weighted mixture,
`p̃_i = w_i p_{tp,i} + (1 − w_i) q_i`, where `w_i = TP/called` is the correctly called share, `p_{tp,i}`
the positive rate among correctly called cells and `q_i` the positive rate among misassigned cells, gives
a per-sample displacement `d_i = p̃_i − p_i`. When every reference target cell is called (FN = 0) the
displacement reduces to `d_i = k_i (q_i − p_i)/(1 + k_i)` with `k_i = (called − TP)/author`; GSE198732
misses a substantial share of reference cells (pooled recall 0.645 [F245], FN 5,140 [F246]), so the
reduced form is not assumed there. Uniform dilution across donors multiplies every sample's fraction by
one constant: simulated precision falls over the whole range while rho does not move (Fig. 3b), which is
the case the proxy cannot see. The mixture identity reproduces the observed endpoints to within 9.4e-07
[F126] across 1,459 [F233] donor-by-rule combinations (312 [F234] retained donors of the three original
organs × 5 rules − 101 [F235] missing pairs). rho depends on the cross-sample dispersion of `d` relative to the spread of `p`, not on its
magnitude: fitted over the 15 units of the three original organs, rho falls with `sd(d)/sd(p)` at a slope
of −0.67 [F107] with R² = 0.81 [F104]. Where an organ's dispersion and magnitude co-vary the fit breaks
down, which is what the per-organ slopes spanning −1.59 [F105] to −0.15 [F106] express.

Two consequences follow and both are testable. First, if dispersion rather than magnitude drives rho,
freezing the contamination share should restore the ordering while freezing the misassigned cells'
positive rate should not: in lung, where rho is 0.468 [F41], freezing `q` leaves rho at 0.486 [F130]
while freezing `k` restores it to 0.929 [F131]. Second, if what protects the ordering is the alignment of
`q` with `p` rather than the amount of contamination, breaking that alignment should cost more than the
contamination: in colon, where `q` is genuinely over-dispersed (φ from 5.14 [F127] to 30.03 [F128]) and
rho still holds at 0.983 [F46], permuting the `q`–`p` pairing places the observed rho above the 97.5th
percentile of the permuted distribution in five of five rules, by margins of +0.023 [F129] to +0.047 [F149].

Neither consequence supports a threshold reading, because dependence on dispersion is exactly why rho is
insensitive to magnitude (Figs. 1c, d, 3a, d). It is also why the compression documented in §2.5 can coexist with
rho values above 0.9 (Fig. 4b).

## 2.5　Annotation error reaches abundance contrasts, in a computable direction

Where the contamination share is coupled to true abundance, the error does not cancel in a between-group
comparison. With a yield factor μ that declines with abundance, β = ½·ln(μ_high/μ_low), the observed
log-fold-change in compartment abundance differs from the true one by exactly 2β/ln2; once β is measured
the relation carries no free parameter. In GSE176078 (n = 23) the measured β is −0.158 [F20], and the
observed abundance contrast of 2.90-fold [F88] stands against a true contrast of 3.97-fold [F87]: the
reported enrichment is 0.73 times the truth [F95]. The state contrast moves the other way: it is amplified
from 1.07-fold [F89] to 1.52-fold [F90], so the ratio of the two contrasts falls from 3.71 [F93] to 1.91
[F94]. The same
computation in GSE198732 (n = 26) gives a compression to 0.61 times [F96] and a contrast ratio falling
from 2.82 [F97] to 1.32 [F98] (Figs. 4a, c, d).

Two qualifications belong to the number rather than to a footnote. The GSE176078 estimate is
directionally consistent with the second cohort but not individually significant (p = 0.055 [F24]);
only the GSE198732 coupling is significant on its own (p = 6.6e-10 [F25]). And since both measured β are
negative, the reported abundance contrasts are lower bounds on the truth rather than overstatements. The
state contrast is a separate matter, because its bias depends on the failure mode rather than on the
coupling alone. Over-calling pulls the endpoint towards the positive rate outside the compartment, so the
same coupling that compresses the abundance term displaces the state term in the opposite direction.
Under-calling removes cells in proportion and leaves the endpoint ratio unchanged while every sample
stays below parity. In the homogeneous parameterisation used for the curves this holds for |β| up to
ln(1/μ̄) = 0.36 [F165] at μ̄ = 0.70 [F166], and the simulated state bias stays within 0.008 [F215] inside
that range; past the bound samples switch to over-calling and the bias returns (Fig. 4d, f). The real
GSE198732 donors do not meet the condition: 5 of 26 baseline samples [F216] call more cells than the
reference, by up to 1.67-fold [F217], and the observed state contrast is biased upward by +0.39 [F213] log2. A pipeline that reports an enrichment and a state contrast from one compartment therefore puts
them on different scales only when the coupling moves the yield across parity; where it does not, only
the abundance term is compressed. Over the 30 units the two thresholds disagree in both directions: 2
pass the correlation threshold with precision below the usable line [F160] and 7 fail it while precision
is at or above that line [F161] (Fig. 5a, c).

Read as a decision rule, the endpoint threshold errs in both directions. Among the 25 [F258] units
whose pooled precision reaches the 0.60 [F253] usable line, 7 [F262] fall below the 0.85 threshold (a
false-exclusion rate of 0.280 [F265]); among the 5 [F259] units below that line, 2 [F261] pass the
correlation threshold (a missed-failure rate of 0.400 [F264]). The two criteria agree on 18 [F260] usable
and 3 [F263] unusable units, and disagree on 0.300 [F266] of the 30 [F255] units. Under the compartment-share
definition the same tally is 17 [F267] pass, 1 [F268] pass yet unusable, 9 [F269] fail yet usable and
4 [F270] fail, with rates 0.200 [F271], 0.360 [F272] and 0.333 [F273], so the loss is not an artefact of
the endpoint definition (per-unit and summary tables: `results/a8/decision_table.csv`,
`results/a8/decision_metrics.csv`).

## 2.6　An automated annotator raises precision without repairing the dissociation

If the low precision in some units were an artefact of our own gating, a published annotator should fix
it. We repeated the comparison in three datasets with CellTypist in place of the local rule, on the same
donors. Precision improves in all three. In the pancreas, where the dissociation is most visible, we ran
four adult models that contain a stromal class: three trained on single adult studies raise precision
from 0.262 [F119] to 0.734 [F172]–0.949 [F173], and a combined adult model whose labels match the
reference raises it to 0.998 [F174]. Over the same models rho runs from 0.866 [F175] to 0.982 [F176] in
the single-study models and reaches 1.000 [F177] in the combined one: every model passes the threshold
while precision spans 0.262 [F119] to 0.998 [F174], so under a fixed threshold the implementations are
indistinguishable.

The comparison carries a limitation that must travel with it: CellTypist models are trained on author
labels, so agreement with the author domain is expected and the annotator is not an independent
reference. In the pancreas the limitation is concrete: the combined model's label set matches the
reference annotation, and per-cell agreement with the reference is 0.971 [F178], 0.984 [F179] and 0.974 [F180] in the three
donors checked, so its 0.998 [F174] is a same-source ceiling rather than an independent
estimate; the three single-study models are the relevant range. An earlier run with a fetal-pancreas
model (precision 0.909 [F120], rho 0.938 [F117]) is reported as a sensitivity only, because the cohort is
adult normal pancreas (Table 1). It shows that low precision is partly a property of the local rule; it
does not show that either implementation is correct. The two analyses also use different donor-inclusion
rules — the main matrix requires at least 20 author-annotated fibroblasts, the paired comparison only
300 cells and a matchable donor — so one dataset yields two rho values (lung 0.468 [F41] versus 0.600
[F63], pancreas 0.846 [F146] versus 0.885 [F116]), and paired numbers should not be mixed with matrix
numbers in a single sentence.

---

# 3　Discussion

## 3.1　What the result does and does not say

The conclusion is not that rank correlation is uninformative in general. At the sample sizes studied it
retains downward resolution, and it detected the one cohort whose ordering was genuinely disturbed. The
conclusion is that a pass at a fixed threshold is not evidence of quantitative fidelity, for two reasons:
at the smallest donor and target-cell counts in common use the finite-cell sampling reference itself has
a median below the threshold (0.804 [F108] in the pancreas), so a pass carries no upward information;
and rho follows the dispersion of the endpoint error rather than its magnitude,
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
certificate, and rho's failure is structural rather than incidental. Which of the two bounds binds is
read off the sign of the call ratio (Fig. 6b).

## 3.3　A minimum reporting set

We propose that a transfer be reported with four quantities, each either free or requiring only a
reference count. **R0**, the number of donors and the median and range of target cells per donor, which
together set the width of the bounds and the resolution of any rank correlation. **R1**, the call ratio
per donor, as both pooled value and median, with a two-sided sentinel of 0.85 [F148] to 1.30 [F147] derived from the
bounds above. **R2**, the off-target purity computed from a marker panel disjoint from the gating panel,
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
anything, while where it does represent that lineage, readings above 0.5 on the independent-panel definition
(`purity_outInd`, `purInd` in the calibration table) were disqualifying in 18 of 18 evaluated
combinations [F249]. Cheap disqualifiers and no cheap certificate: that asymmetry is what a transfer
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
A last boundary is definitional: the correlations ranked here are endpoint correlations. Ranking
the compartment's share of all cells instead moves the six cohorts of Table 2 in both directions and
would place GSE198732 below the conventional line (0.748 [F188]; Table 2); across the 30 units,
20 [F194] pass on the endpoint definition against 17 [F195] on compartment share. Statements about
which transfer passes are therefore conditional on the endpoint definition declared in Methods 4.3.
Finally, the cohort structure is uneven: breast contributes three datasets, two tumour and one
non-tumour, so four organs is not four independent tissue contrasts.
