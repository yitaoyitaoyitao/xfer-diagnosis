# High donor-level rank concordance can conceal annotation error and quantitative bias in single-cell compartments

## Abstract

**Background.** Single-cell annotations define the compartments used for downstream comparisons of abundance and cell state. Strong agreement between donor-level summaries may nevertheless conceal errors in compartment membership. We investigated whether cross-donor rank concordance constrains annotation error or distortion of downstream quantitative comparisons.

**Results.** We evaluated five annotation rules across six single-cell cohorts of 390 donors from four organs, using original annotations as a reference, not truth. Across 30 cohort–rule combinations, Spearman correlations between reference and computed within-compartment SFRP4-positive fractions ranged from −0.231 to 0.998. Of 20 combinations with ρ at or above 0.85, 2 had pooled precision below 0.60, including one with ρ 0.939 and precision 0.135. Conversely, 7 of 10 below the threshold reached the 0.60 precision line. Replacing SFRP4 with COL4A1 changed the threshold classification in 14 of 30 combinations. In GSE198732, endpoint ρ was 0.899 and pooled precision 0.928, yet the reference-defined abundance contrast of 2.87-fold was reduced to 1.76-fold. In exploratory analyses of kidney epithelium and blood T cells, endpoint ρ reached the threshold in 7 units while compartment-share ρ did in 1. Count-based inequalities constrained precision and recall but generally identified neither quantity.

**Conclusions.** Strong donor-level rank concordance does not establish cell-level annotation accuracy or preservation of downstream quantitative contrasts. We propose reporting donor-level cell counts, call ratios, reference-relative precision and recall where available, and endpoint displacement. These quantities distinguish preservation of donor ordering from quantitative fidelity and identify limitations that rank correlation alone cannot resolve.

**Keywords:** cell type annotation; label transfer; rank correlation; single-cell atlas; annotation error; reporting checklist

---

# 1　Background

Single-cell atlases are usually compared after cells have been assigned to compartments, either by hierarchical marker gating [1] or by label transfer from a reference [2,3]. The compartment then becomes the denominator for per-cell profiles, marker enrichment, abundance contrasts and compositional comparisons, so a misassigned cell enters every downstream quantity. Such errors are a structured confound rather than a nuisance term, because the transcripts used for gating are often the same ones that respond to the condition being compared [4]; ambient RNA, whose composition varies with chemistry and dissociation, can both create and mask cell types [11,12].

Previous work addresses the confidence of label transfer [2,5], benchmarking and review of annotation methods [3,7], published protocols [8], harmonisation of label vocabularies across tissues and atlases [9,10], and dataset-level query matching [6]. What remains open is the question a practitioner faces after annotation: can this compartment be used quantitatively in this cohort?

An inexpensive check is a rank correlation across donors between two per-sample fractions: the **endpoint**, the SFRP4-positive fraction among cells inside the compartment (Methods 4.3), or the compartment's share of all cells, computed from the cells called by a rule and under a reference annotation. We use a working line at Spearman ρ 0.85 as the internal pass criterion and report its sensitivity. Projection tools use correlation thresholds only for single-cell assignment and at lower values: scmap leaves a cell unassigned unless at least two of three similarities agree and the largest exceeds 0.7, and its cell-level mode requires cosine similarity above 0.5 [38]; clustifyr treats minimum correlation cutoffs of 0.4 to 0.5 as generally satisfactory [39]. A targeted literature check found no published cross-donor pseudobulk line at 0.85 (Methods 4.3). The appeal of ρ is that it needs no external truth and is blind to a particularly inconspicuous error: a rule that misses a constant share of the target compartment multiplies every per-sample fraction by the same constant, which rank correlation cannot detect. Whether that constant is 1.0 or 0.6 nevertheless sets the magnitude of every downstream effect.

We therefore evaluate the proxy where author labels exist (Fig. 2) and ask three questions: how are ρ and annotation precision related across 30 dataset-by-rule units; what can an ρ threshold resolve at the donor and target-cell counts available in practice; and how does annotation error affect the abundance and state contrasts that ρ is meant to protect?

---

# 2　Results

## 2.1　Strong rank concordance can coexist with substantial annotation error

Six datasets and five rules yield 30 dataset-by-rule units. For the six baseline units (the cell-level score rule, `ruleA` in figures and tables; Methods 4.2), endpoint ρ ranges from 0.468 in lung to 0.983 in colon, and pooled precision over the same units from 0.270 to 0.928. Across all 30 units, ρ spans −0.231 to 0.998 and pooled precision 0.135 to 0.988. The two measures are at best moderately associated, and the strength of the association depends on the endpoint gene: with SFRP4 the Pearson correlation across the 30 units is 0.24 and the rank correlation 0.20. For SFRP4 the sign does not even persist across rules—one rule gives −0.43, another +0.66, and the reference-informed cluster rule (`ruleC`) +0.60 (Fig. 1c)—so these data do not support a general claim that ρ and precision move together.

Which precision enters the four-cell classification matters for the primary illustrative cohort, so we report both. Under pooled precision, the primary criterion because it describes the reported pipeline output (Methods 4.3), the high-ρ, low-precision cell contains 2 units, both non-baseline rules: pancreas cluster-level score rule (endpoint ρ 0.939, pooled precision 0.135) and GSE176078 `COL1A1` single-marker rule (ρ 0.907, pooled precision 0.539); no baseline unit is in that cell. GSE176078 cell-level score rule has pooled precision 0.628, above the 0.60 line, although its median donor precision is 0.582. A median-precision criterion instead puts 3 units in that cell and 17 meet both lines; the two classifications differ for 5 units. The median describes the typical donor, not the reported output, and we do not use it to reclassify a unit. Removing the cluster-level score rule, the `COL1A1` rule or both leaves 1, 1 or 0 high-ρ, low-precision units, so the discordance is carried by non-baseline rules; the data establish that passing the ρ threshold is not sufficient, not that ρ and precision generally dissociate.

The same insufficiency is visible within single organs. In pancreas, the baseline rule gives ρ 0.846 at pooled precision 0.270, whereas the cluster-level score rule gives a higher ρ of 0.939 at a lower pooled precision of 0.135; colon shows the reverse pairing (0.983 at 0.842 for the cell-level rule versus 0.958 at 0.951 for the reference-informed cluster rule; Fig. 1a, c); the same ordering appears with the single-marker `PDGFRA` rule (ρ 0.879 at pooled precision 0.911), so the comparison does not rest on the reference-informed rule alone. With one marker and one threshold (`COL1A1` at normalised expression ≥ 1; Methods 4.3), the rule over-calls 4.21-fold in lung, calls 60% of the reference-defined compartment in pancreas and is near parity in colon; with marker and threshold fixed, these three behaviours are consistent with tissue-level differences in expression and ambient contamination rather than changed analytical settings. Precision and recall must be reported together: in lung pooled precision falls to 0.209 while pooled recall remains 0.881, and in pancreas recall falls to 0.309 at pooled precision 0.511. The call ratio alone indicates the direction without extra labels (Figs. 2a, 3b).

Over the 30 units the two thresholds disagree in both directions: 2 units pass the correlation threshold with pooled precision below the 0.60 line, and 7 fail it while precision is at or above the line (Fig. 1a, c). Among the 25 precision-adequate units, 7 have endpoint ρ below the 0.85 line; among the 5 units below the line, 2 have ρ at or above it. The criteria agree on 18 units and disagree on 0.300 of the 30 units. This four-cell tally is a precision-only sensitivity analysis: the line ignores recall, and GSE198732 cell-level score rule meets both (ρ 0.899, pooled precision 0.928) while its pooled recall is 0.645. Moving the precision line to 0.50 or 0.70 changes the high-ρ, low-precision count from 2 to 1 or 5 and the both-line count from 18 to 19 or 15. Lowering the ρ line to 0.80 leaves 0.600 of the low-precision units at or above the line; raising it to 0.90 leaves 12 precision-adequate units below the line (0.480 of them; disagreement 0.467) and, under the compartment-share definition, places 10 precision-adequate units below the line. Under the compartment-share definition the same tally at the default lines is 16 meeting both lines, 1 ρ-line only, 9 precision only and 4 neither (rates 0.200, 0.360, 0.333), so the discordance is not an artefact of the endpoint definition.

The 30 units are not 30 independent observations: each cohort contributes five rules scored on the same donors. We report the association descriptively [26–29]: overall Pearson r is 0.237 and Spearman 0.200; by cohort r ranges from −0.453 in pancreas to 0.953 in lung; resampling whole cohorts widens the interval to −0.183 to 0.763; colon contributes 285 of 390 donors (73%). No claim rests on the sign or size of the association.

## 2.2　Concordance depends on the quantity being ranked

The choice of which fraction to rank also changes the verdict at the threshold. Ranking the compartment's share of all cells, rather than the endpoint, gives 0.925 in lung, 0.967 in colon, 0.420 in pancreas, 0.956 in CZI_TNBC101, 0.910 in GSE176078 and 0.748 in GSE198732, and 0.782 across all 26 sequenced samples of GSE176078 (Table 2). GSE198732 passes on endpoint correlation (0.899) but falls below the working line on compartment share, whereas GSE176078 passes under either definition (0.935 and 0.910) at median precision 0.582. Across all 30 units the definitions disagree in both directions: 20 pass on the endpoint definition and 17 on compartment share, and 9 units change verdict (6 endpoint only, 3 compartment share only; Table S3).

**Table 2　Each cohort under the two definitions of ρ (ruleA).** Endpoint: marker-positive fraction
inside the compartment (primary; unqualified ρ in the text). Compartment share: target cells as a
fraction of all cells in the sample.

| Cohort | Organ | n | ρ, endpoint | ρ, compartment share |
|---|---|---|---|---|
| `01ff5cf0` | lung | 15 | 0.468 | 0.925 |
| `05a8c945` | colon | 285 | 0.983 | 0.967 |
| `31f657dc` | pancreas | 12 | 0.846 | 0.420 |
| `CZI_TNBC101` | breast | 29 | 0.929 | 0.956 |
| `GSE176078` | breast | 23 | 0.935 | 0.910 |
| `GSE198732` | breast | 26 | 0.899 | 0.748 |
| `GSE176078`, all sequenced samples | breast | 26 | 0.867 | 0.782 |

**A second endpoint gene.** To test dependence on the endpoint gene, we repeated the endpoint quantities with COL4A1, chosen by the pre-specified expression rule of Methods 4.3 (Additional file 6, Tables S14–S17); this is a data-dependent sensitivity analysis, not an independent replication. The displacement identity was unchanged (maximum residual 9.7e-07). With COL4A1, 16 of 30 units had ρ ≥ 0.85; 11 passed with both genes and 5 failed with both, so 9 passed only with SFRP4, 5 only with COL4A1 and 14 verdicts flipped. Discordance with the precision line persisted in both directions (0.43 of units). The higher pooled ρ–precision association with COL4A1 (Pearson 0.54, Spearman 0.51) was carried by the clustering rules, whose 2,000-gene highly variable set contained the endpoint gene (COL4A1 in 337 of 390 donors, SFRP4 in 290): the Pearson correlation was 0.80 across the 12 units of the two clustering rules, 0.766 for the cluster-level score rule alone, 0.05 for the cell-level score rule and 0.52 (Spearman 0.30) across the 18 units of the three non-clustering rules. The stronger association is therefore specific to SFRP4, as is the upward state bias: with COL4A1 the GSE176078 state contrast moves from 1.03-fold to 0.99-fold, whereas with SFRP4 it rises from 1.07-fold to 1.52-fold. The two-directional discordance does not depend on the gene.

**Two non-CAF target lineages.** Every unit so far gates a fibroblast/CAF-like stromal compartment. As an exploratory extension added after the main matrix (Methods 4.7), the same five rule templates were applied to KPMP kidney scRNA (epithelial target; 225,177 cells, 77 donors, 73 retained) and OneK1K PBMC (T-cell target; 1,248,980 cells, 981 donors, 975 retained). The single-marker templates use lineage-specific genes (`ruleD` EPCAM in kidney and CD3D in PBMC; `ruleE` KRT8 in kidney and CD3E in PBMC), and the primary endpoints are LRP2 in kidney epithelium and IL7R in T cells, with VCAM1 and GZMB as sensitivity endpoints.

Pooled precision was at or above the 0.60 line in all ten units, from 0.749 (PBMC reference-informed cluster rule) to 0.997 (kidney cell-level score rule; Table 4, Fig. 7a), so the high-ρ, low-precision cell was empty in both datasets; these data neither show nor exclude that failure mode outside fibroblast/CAF-like stromal compartments. Endpoint ρ reached 0.85 in three of five kidney units and four of five T-cell units, seven of ten overall, ranging from 0.685 to 0.990. Compartment-share ρ reached it in none of the kidney units and in one T-cell unit (0.906), one of ten overall. Every disagreement in this extension was one-directional: units below the ρ line had pooled precision at or above 0.749. The reference-informed cluster rule had the lowest endpoint ρ in PBMC (0.781) and the second lowest in kidney (0.785, where the cluster-level score rule was lowest at 0.685); in kidney it called no cell in 13 of 73 donors, so its endpoint ρ uses the 60 donors with a defined endpoint while its compartment-share ρ uses all 73 donors with zero shares (0.230). In kidney, the collapse of the cell-level score rule's compartment-share ρ (0.428) despite pooled precision 0.997 is consistent with the yield–abundance association of §2.4–2.5: per-donor yield ranged from 0.334 to 0.993 and was negatively associated with reference-defined abundance (Spearman −0.305). This is an association, not a tested decomposition; the account would fail if per-donor yield were unrelated to abundance. By rule, the reference-informed cluster rule also over-called in PBMC (pooled call ratio 1.335, pooled precision 0.749), and kidney single-marker `KRT8` rule had pooled recall 0.373 and call ratio 0.378. The verdict also changes with the endpoint read: all five kidney rules clear 0.85 on VCAM1 (0.858 to 0.971), kidney reference-informed cluster rule fails on LRP2 (0.785) yet passes on VCAM1 (0.858), and in PBMC the sensitivity endpoint ranges from 0.798 to 0.990.

**Table 4　Two non-CAF target lineages under the five gating rules.** `n` is the number of donors in
the endpoint ρ; the compartment-share ρ uses all retained donors (73 kidney, 975 PBMC), with the
zero-call donors entering at a share of zero. Pooled precision, recall and call ratio also use all
retained donors. The last
column gives the cell of the endpoint-ρ × pooled-precision two-by-two table at lines 0.85
and 0.60, written as endpoint ρ (above/below the line) over pooled precision (above/below
the line). It is a precision-only classification, not a usability verdict.

| Dataset (target) | Rule | n | ρ, endpoint | ρ, compartment share | ρ, sensitivity endpoint | Pooled precision | Pooled recall | Call ratio | Endpoint-ρ cell |
|---|---|---|---|---|---|---|---|---|---|
| KPMP kidney (epithelial) | ruleA | 73 | 0.879 | 0.428 | 0.971 | 0.997 | 0.672 | 0.674 | above / above |
| KPMP kidney (epithelial) | ruleB | 73 | 0.685 | 0.512 | 0.878 | 0.993 | 0.868 | 0.874 | below / above |
| KPMP kidney (epithelial) | ruleC | 60 | 0.785 | 0.230 | 0.858 | 0.989 | 0.612 | 0.618 | below / above |
| KPMP kidney (epithelial) | ruleD (EPCAM) | 73 | 0.925 | 0.606 | 0.958 | 0.991 | 0.567 | 0.571 | above / above |
| KPMP kidney (epithelial) | ruleE (KRT8) | 73 | 0.929 | 0.160 | 0.970 | 0.986 | 0.373 | 0.378 | above / above |
| OneK1K PBMC (T cells) | ruleA | 975 | 0.990 | 0.906 | 0.990 | 0.990 | 0.918 | 0.927 | above / above |
| OneK1K PBMC (T cells) | ruleB | 974 | 0.941 | 0.841 | 0.885 | 0.975 | 0.957 | 0.981 | above / above |
| OneK1K PBMC (T cells) | ruleC | 975 | 0.781 | 0.513 | 0.798 | 0.749 | 0.999 | 1.335 | below / above |
| OneK1K PBMC (T cells) | ruleD (CD3D) | 975 | 0.969 | 0.756 | 0.979 | 0.948 | 0.800 | 0.844 | above / above |
| OneK1K PBMC (T cells) | ruleE (CD3E) | 975 | 0.902 | 0.540 | 0.907 | 0.914 | 0.742 | 0.812 | above / above |

Table 4 notes: kidney ruleC has 13 donors with no called cell (60 in the endpoint ρ;
all 73 in the compartment-share ρ); PBMC ruleB has one such donor (974 in the endpoint
ρ; all 975 in the compartment-share ρ). Sensitivity endpoints: kidney VCAM1, T cells GZMB.

## 2.3　Cell-count margins constrain annotation overlap but do not identify it

`precision = TP/called`, `recall = TP/author`, and `TP ≤ min(called, author)`. Hence precision ≤ 1/ratio when a rule over-calls and recall ≤ ratio when it under-calls, with `ratio = called/author`; both bounds are exact and need only two counts. A lower bound needs a third count: every donor has a total cell count `N_i`, and `TP_i ≥ called_i + author_i − N_i` by inclusion–exclusion, taken as zero when the right-hand side is negative (Methods 4.3). At the pooled level `called + author ≤ N` in all 30 fibroblast/CAF-like stromal units, so the pooled lower bound is zero; the sum of per-donor positive parts is positive in 11 units but never exceeds 0.235 as a precision bound, and is positive only where the called and reference counts within a donor sum past its total cell count. In kidney cell-level score rule, whose called and reference domains hold 50.5% and 75.0% of all cells, the bound is positive in 63 of 73 donors and gives TP ≥ 58,961 summed over donors (pooled precision ≥ 0.531, recall ≥ 0.358); for PBMC reference-informed cluster rule it gives TP ≥ 812,318 (precision ≥ 0.691, recall ≥ 0.923), with the two domains at 94.4% and 70.7% of all cells. It is positive in all 10 non-CAF units, with precision lower bound ≥ 0.291, but reaches at most 0.235 in the CAF cohorts: positivity tracks a target lineage occupying a large share of the sample, not better-validated annotation. Any tighter lower bound would rest on an assumption about marker specificity, ambient transcript level or an external gold standard, none measured here (Methods 4.3); the off-target fraction reading R2 is therefore an assumption-dependent diagnostic, not a bound. The data support inexpensive upper bounds, a count-based lower bound where called plus reference counts exceed the donor's total, and warning signals, not a certificate of usability. Whether the call ratio is above or below one determines which upper bound applies (Fig. 6b).

## 2.4　Why annotation errors can preserve donor ordering

We next asked what the rank correlation follows. Write the observed endpoint as a contamination-weighted mixture, `p̃_i = w_i p_{tp,i} + (1 − w_i) q_i`, where `w_i = TP/called` is the correctly called share, `p_{tp,i}` the positive rate among correctly called cells and `q_i` the rate among misassigned cells; the displacement is `d_i = p̃_i − p_i`. When every reference target cell is called, this reduces to `d_i = k_i(q_i − p_i)/(1 + k_i)` with `k_i = (called − TP)/author`; GSE198732 misses a substantial share of reference cells (pooled recall 0.645, 5,140 missed), so the reduced form is not assumed there. Uniform contamination at a fixed share k transforms the endpoint as `p̃_i = (p_i + k q_i)/(1 + k)`; the term in `p_i` is multiplied by 1/(1 + k), so the endpoint is compressed by exactly 1/(1 + k) only when `q_i = 0` or constant across donors. With donor-varying measured `q_i`, simulation shows precision falling over the whole range while ρ changes only from 1.00 at k = 0 to 0.995 at k = 0.95 (Fig. 4a). The decomposition reproduces observed endpoints within 9.4e-07 across 1,459 donor-by-rule combinations. Correlation depends on whether displacement changes donor ordering, which requires pairwise order reversals, `(p_i − p_j)(p̃_i − p̃_j) < 0`, not on the magnitude or dispersion of `d` alone: displacement proportional to p (for example `p̃_i = 0.5 p_i`) has `sd(d)/sd(p) = 0.5` yet leaves the ordering, and hence ρ, unchanged. Across the 15 units of the three original organs ρ is nevertheless associated with `sd(d)/sd(p)` (slope −0.67, R² = 0.81); this is an empirical association that requires alignment between displacement and p, and breaks down when dispersion and magnitude co-vary (per-organ slopes −1.59 to −0.15).

Two testable consequences follow. First, if donor-varying displacement rather than its average size drives the loss of ordering, holding the contamination share fixed across donors should restore ordering while holding `q` fixed should not: in lung, where ρ is 0.468, fixing `q` at its pooled value leaves ρ at 0.486, whereas fixing `k` restores it to 0.929. Second, if alignment between `q` and `p` protects the ordering, breaking it should cost more than contamination itself: in colon, where `q` is over-dispersed (φ 5.14 to 30.03) and ρ still holds at 0.983, permuting the `q`–`p` pairing places observed ρ above the 97.5th percentile of the permuted distribution in five of five rules, by +0.023 to +0.047. Insensitivity to aligned displacement is why ρ can remain high while precision and downstream contrasts degrade (Figs. 2c, d, 4a, d; Fig. 5b; §2.5).

The ρ threshold also depends on sample size. For each cohort we constructed a finite-cell endpoint-sampling reference: each donor's observed reference proportion was held fixed and the endpoint re-estimated as `p̂_i ~ Binom(n_i, p_i)/n_i` over 2,000 draws per cohort (seed 0). This independent-draw measurement-error model is a heuristic benchmark for an unbiased random-subset gate, not a null distribution for the observed comparison; a gate whose called domain coincided with the reference domain would return ρ = 1 by construction. The median reference ρ is 0.804 in pancreas (12 donors, median 87 target cells each) and 0.882 in lung (15 donors, median 128), with a pancreatic sampling half-width of 0.279; at these counts the reference itself straddles the threshold, so the line cannot separate sampling fluctuation from a displaced endpoint (Fig. 1b). A beta-binomial variant with intraclass correlation 0.05 lowers the medians to 0.574 in pancreas and 0.614 in lung; overdispersion weakens this small-sample reference rather than restoring power. In colon, where 285 donors contribute a median of 250 target cells, the reference median is 0.968 with half-width 0.011; colon cell-level score rule is the only baseline unit whose observed ρ, 0.983, lies above its interval (upper edge 0.976). Larger samples make an ordering more distinguishable from finite-cell sampling noise, not the assignment correct (Fig. 1b).

Across the 30 units, observed ρ lies below its sampling interval in 19, inside in 9 and above in 2. Both GEO breast cohorts show their errors directly: GSE176078 over-calls (median call ratio 1.72-fold, median precision 0.582, pooled precision 0.628) and GSE198732 fails on recall (median 0.735, pooled 0.645), yet the sampling comparison places GSE176078 below the lower edge of its interval and GSE198732 inside it. Retaining the three GSE176078 samples below the 20-cell donor floor (open symbols in Figs. 2b, 3b) changes ρ from 0.935 to 0.867, still above 0.85, while pooled precision moves from 0.628 to 0.573, crossing the 0.60 line. Lung has the lowest observed ρ (0.468), far below its lower edge, yet its pooled precision of 0.753 is not the worst. A low ρ relative to this reference therefore indicates an ordering more disturbed than finite-cell sampling alone, not correct assignment of the compartment.

## 2.5　Annotation discrepancies propagate into quantitative contrasts

When annotation error co-varies with reference-defined abundance, the error does not cancel in a between-group comparison. Let β = ½·ln(μ_high/μ_low), where μ are pooled yield factors (Σcalled/Σauthor) of the two median-split halves of reference-defined abundance (Methods 4.5). The observed log-fold change in compartment abundance then differs from the reference-defined log-fold change by exactly 2β/ln2, an algebraic identity once β is defined on the median split. In GSE176078 (n = 23), β = −0.158, the observed abundance contrast is 2.90-fold against a reference-defined 3.97-fold (0.73 times); the SFRP4 state contrast moves the other way, from 1.07-fold to 1.52-fold, so the ratio of the two contrasts falls from 3.71 to 1.91. In GSE198732 (n = 26), β = −0.246, the abundance contrast is 2.87-fold reported as 1.76-fold (0.61 times), and the contrast ratio falls from 2.82 to 1.32 (Fig. 5a, c, d). With the sensitivity endpoint COL4A1 the GSE176078 state contrast stays near parity (1.03-fold to 0.99-fold) and the GSE198732 contrast moves from 0.98-fold to 0.93-fold.

Two qualifications concern the estimate. The GSE176078 coupling is directionally consistent with the second cohort but not individually significant (p = 0.055); only GSE198732 is significant on its own (p = 6.6e-10). A donor-level bootstrap (10,000 resamples, seed 0) gives a 95% CI of −0.343 to 0.007 for GSE176078 and −0.372 to −0.125 for GSE198732; holding the median split fixed leaves both intervals materially unchanged (Methods 4.5; Additional file 1, Table S4), and moving the cut to the 35th or 65th percentile keeps β̂ negative and near its median-split value (GSE176078 −0.182 and −0.197; GSE198732 −0.233 and −0.228). A donor-level log–log slope of yield on reference-defined abundance is negative in both cohorts (OLS −0.230, 95% CI −0.378 to −0.044; and −0.376, −0.528 to −0.274), although in GSE176078 the Theil–Sen slope is −0.116 with an interval including zero (−0.316 to 0.012). Both continuous slopes are mathematically coupled to their predictor: with `X_i = ln(A_i/N_i)` and `Y_i = ln(C_i/N_i)`, `ln μ_i = Y_i − X_i`, so the OLS slope of `ln μ` on `X` equals the slope of `Y` on `X` minus one. They are descriptive elasticities, not evidence of a biological mechanism, and the algebraic identity and sign of the compression do not depend on this coupling.

The state contrast behaves differently, and its sign is not fixed by the failure mode alone. In the general decomposition (Methods 4.3), `d_i = [k_i(q_i − p_i) + (1 − r_i)(p_i − p_{fn,i})]/(r_i + k_i)`, so the direction of displacement is set by `q_i − p_i` and `p_i − p_{fn,i}`. In the homogeneous parameterisation used for the curves, over-calling pulls the endpoint towards the positive rate outside the compartment and displaces the state term opposite to the abundance term, while proportional under-calling leaves the endpoint ratio unchanged only while every sample stays below parity; a pooled state contrast can also change when donor weights in the called domain change. The near-zero state bias holds for |β| up to ln(1/μ̄) = 0.36 at μ̄ = 0.70, and the simulated bias stays within 0.008 inside that range; past the bound the bias returns (Fig. 5d, e). The real GSE198732 donors do not meet the condition: 5 of 26 baseline samples call more cells than the reference (up to 1.67-fold), and their observed SFRP4 state contrast is biased upward by +0.39 log2.

A pipeline that reports an enrichment and a state contrast from the same compartment therefore scales the abundance contrast by exp(2β) (compressed when β is negative, as in both measured cohorts, inflated when positive), while the state contrast depends on the failure mode and on positive rates among misassigned and missed cells.

## 2.6　Sensitivity to annotation method and reference dependence

The reference-informed cluster rule is not label-free: each cluster's mean profile is correlated with the donor's author-annotated fibroblast profile, the same labels against which every rule is scored (Methods 4.2). Excluding it leaves 24 units: 15 pass the ρ line, the high-ρ, low-precision cell still holds 2 units, and the SFRP4 ρ–precision association does not strengthen (Pearson 0.195, Spearman 0.061); with COL4A1 the Pearson correlation is 0.766 for the cluster-level score rule alone (6 units), 0.80 for the two clustering rules (12 units) and 0.491 across the 24 units without the reference-informed rule.

To ask whether low precision in some units reflects our own gating, we compared CellTypist with the local cell-level score rule in three cohorts, using a paired donor set with its own inclusion rule (≥300 cells and a matchable donor: 18 lung, 535 colon and 19 pancreas donors; Table 3) and scoring both against the author labels. Pooled precision was higher for CellTypist in all three cohorts: 0.878 against 0.744 in lung, 0.965 against 0.806 in colon, and in pancreas from 0.262 to 0.734–0.998 across five stromal models. Recall did not follow the same pattern: it was lower for CellTypist in lung (0.822 against 0.975) and colon (0.733 against 0.951), and ranged from 0.109 to 0.996 across pancreas models. The Muraro and Fasolino models buy precision with severe under-calling (Muraro 254 cells, precision 0.949, recall 0.109; Fasolino recall 0.374); the Tosti model is the only single-study model that raises both precision (0.736) and recall (0.931 against 0.774 for the local baseline), and the combined model raises both (0.998, 0.996). Across the three single-study adult models ρ ranged from 0.866 to 0.982 (Muraro 0.915) and the combined model gave 1.000; all four adult models pass the ρ line while pooled precision spans 0.734 to 0.998. This holds for the pancreas grid only: the lung model's ρ is 0.804, below 0.85, whereas lung cell-level score rule reaches 0.600 and colon CellTypist 0.973. The local precision of 0.262 is a baseline, not a CellTypist model.

**Table 3　CellTypist compared with the local `ruleA` in three cohorts.** Donors are the evaluated donors
(pooled precision and pooled recall use all of them); pairs are the donors with both endpoints defined
(ρ). Each row's ρ uses that row's pairs.

| Cohort | Annotator | Donors | Pairs | Pooled precision | Pooled recall | ρ |
|---|---|---|---|---|---|---|
| Lung | local `ruleA` | 18 | 18 | 0.744 | 0.975 | 0.600 |
| Lung | CellTypist `Human_Lung_Atlas` | 18 | 18 | 0.878 | 0.822 | 0.804 |
| Colon | local `ruleA` | 535 | 371 | 0.806 | 0.951 | 0.957 |
| Colon | CellTypist `Human_Colorectal_Cancer` | 535 | 371 | 0.965 | 0.733 | 0.973 |
| Pancreas | local `ruleA` | 19 | 14 | 0.262 | 0.774 | 0.885 |
| Pancreas | CellTypist `Adult_Human_Pancreas` (combined) | 19 | 15 | 0.998 | 0.996 | 1.000 |
| Pancreas | CellTypist `Adult_Pancreas_Fasolinoetal.2022` | 19 | 15 | 0.734 | 0.374 | 0.866 |
| Pancreas | CellTypist `Adult_Pancreas_Tostietal.2021` | 19 | 15 | 0.736 | 0.931 | 0.982 |
| Pancreas | CellTypist `Adult_Pancreas_Muraroetal.2016` | 19 | 12 | 0.949 | 0.109 | 0.915 |
| Pancreas | CellTypist `Fetal_Human_Pancreas` (sensitivity) | 19 | 14 | 0.910 | 0.743 | 0.938 |

The models differ in provenance. The pancreatic cohort combines four adult studies, including Fasolino 2022, Muraro 2016 and Tosti 2021 (Methods 4.1); the three single-study models are trained on those studies, so their training source overlaps the query cohort at the study level and probably at the donor level. The combined model's label set matches the reference annotation (per-cell agreement 0.971, 0.984 and 0.974 in three donors), so its 0.998 is a label-matched, near-in-sample ceiling. The fetal model is the only one without this overlap, but its developmental stage does not match the adult cohort (precision 0.910, ρ 0.938). No pancreas model is adult, contains a stromal class and is independent of the target cohort; the lung and colon comparisons are likewise implementation sensitivity analyses, not validations.

The paired comparison uses different donor-inclusion rules from the main matrix (at least 20 reference cells versus 300 cells and a matchable donor), so one dataset yields two sets of values (lung ρ 0.468 versus 0.600; pancreas precision 0.270 versus 0.262) that should not be mixed. On the 12 donors with defined endpoints for every pancreas model, the main differences persist but two ranks swap: the combined model and Tosti remain highest (endpoint ρ 1.000 and 0.986), Muraro's pooled recall is still 0.121 and Fasolino's 0.378, while Fasolino (0.937) overtakes Muraro (0.915) on endpoint ρ.

**Reference-label composition and a narrower reference.** The operational reference is a union of author labels (Additional file 6, Tables S18–S19). In colon, 173,762 reference cells comprise 129,725 annotated fibroblast (74.66%) and 44,037 pericyte cells; in lung, 2,723 fibroblast of lung (98.48%) coexist with 42 lung pericyte; in pancreas, 2,191 reference cells are pancreatic stellate cells. The three breast cohorts contain only fibroblast/CAF labels. Re-running the five rules after restricting the reference to labels matching `fibroblast|fibro|myofibroblast|caf` (case-insensitive) retained 271 of 588 colon donors, 15 of 18 lung donors and 0 of 20 pancreatic donors; donors with fewer than 20 narrow-reference cells or fewer than 100 non-target cells were skipped, and no pancreatic unit could be formed (Additional file 6, Tables S20–S23).

In colon, endpoint ρ remained at or above 0.85 in 5 narrow-reference units and 4 cleared the 0.60 precision line (4 met both), yet pooled precision fell for every rule relative to the broad reference. The cell-level score rule had endpoint ρ 0.967, compartment-share ρ 0.970 and pooled precision 0.649, against 0.842 under the broad reference. The cluster-level score rule had endpoint ρ 0.919, compartment-share ρ 0.721 and pooled precision 0.581, below the precision line, with recall 0.983 and no call in 3 donors; its compartment-share ρ was also below 0.85 under the broad reference (0.753, broad pooled precision 0.776). The reference-informed rule had endpoint ρ 0.945, compartment-share ρ 0.954 and precision 0.795; the single-marker rules had precision 0.602 for `COL1A1` and 0.839 for `PDGFRA` (endpoint ρ 0.904). Across the 10 narrow-reference units in colon and lung, 5 met both lines, 6 cleared the endpoint ρ line and 8 the precision line. In lung only the 42 pericyte cells were removed; the cell-level score rule had endpoint ρ 0.421 and precision 0.752, and the `PDGFRA` rule precision was 0.911 (Tables S20–S23). In pancreas all 2,191 reference cells are pancreatic stellate cells, which the narrower pattern excludes, so no narrow-reference unit exists. The comparison is between two declared label sets, not against external truth: a different label set could change absolute precision again, and both broad and narrow values are reported in Tables S18–S23.

## 2.7　A reporting framework for different levels of reference availability

We propose four items to report with a transfer: three that need only a reference count and one that needs per-cell reference labels (Fig. 6). These are quantities worth reporting, not a validated standard; the sentinels in R1 and the R2 cutoffs are provisional values from an internal calibration set. **R0** is the number of donors, the median and range of target cells per donor, and the per-donor total cell count `N_i` with the absolute called and reference counts that make the lower bound of §2.3 computable; `N_i` needs no per-cell label. **R1** is the call ratio per donor, reported pooled and as median, with provisional two-sided sentinels of 0.85 to 1.30 derived for a reporting target of precision and recall 0.75 (upper sentinel its reciprocal rounded conservatively, lower sentinel that target plus a 10-point margin). Because of that rounding and margin, a pooled ratio just outside either sentinel can still be compatible with precision and recall reaching 0.75. These are call-ratio bounds, not a correlation line; the pooled ratio is the value read against them (Methods 4.3), and a value outside them is a warning signal for further checks, not an exclusion. **R2** is the off-target fraction computed from a marker panel disjoint from the gating panel, reported with the lineages the panel covers, the locally dominant lineage, its ambient level and the fraction of true target cells on which the panel is silent. **R3**, available only where per-cell reference labels exist (branch D1 of Fig. 6), is the displacement `d_i`, its components (`k_i`, `q_i`, `p_{tp,i}`, `r_i`, `p_{fn,i}`) and its between-donor dispersion; from Methods 4.3, `d_i = [k_i(q_i − p_i) + (1 − r_i)(p_i − p_{fn,i})]/(r_i + k_i)`, reducing to `k_i(q_i − p_i)/(1 + k_i)` when nothing is missed. A reference count alone identifies neither `q_i` nor `p_i`, so R3 is unavailable in branch D2.

Two properties are easily lost in reporting. First, none of the four items is sufficient: falling inside the sentinels means only that a transfer is not flagged, not that it is usable. Second, the R2 reading is one-sided where the panel does not represent the locally dominant off-target lineage, and low readings cannot establish low contamination [35,36]. In two of ten calibration units, both in pancreas, the median independent-panel reading was 0.182 and 0.174 against median true off-target fractions of 0.525 and 0.507 (Additional file 6, Table S12); where the panel does represent the dominant lineage, readings at or above 0.5 flagged 18 of 18 evaluated combinations, all with precision below 0.5. The 0.15 level used in the D2 branch passed 76 combinations and flagged 56 of the 132 calibration combinations; 7 passed combinations still had precision below 0.5 and 5 flagged had precision at or above 0.5. At 0.5 the corresponding counts were 40 of 114 passed and 0 of 18 flagged (Additional file 4, Table S7). These levels apply to the 27 donors studied (15 lung and 12 pancreas, five rules) and are not externally validated [35,36]. The count-based inequalities of §2.3 are the only calibration-free statements here; any use on new cohorts requires local calibration. The aim is a screening system that raises warnings at low cost, not one that certifies usability.

---

# 3　Discussion

## 3.1　What the result does and does not say

The conclusion is not that rank correlation is uninformative: it measures association, not agreement [30–32]. At the sample sizes studied, observed ρ can lie below its finite-cell sampling interval (lung 0.468), and passing a fixed correlation threshold is not evidence of quantitative fidelity. Two observations support that limit. First, at small donor and target-cell counts the finite-cell sampling reference itself has a median below the threshold (0.804 in pancreas), so a pass cannot separate a displaced endpoint from sampling fluctuation. Second, the correlation depends on whether displacement changes donor ordering and on its alignment with `p`, not on the size of displacement, so a pass does not estimate bias size. Discordance with measured precision is explicit: of the 20 units at or above the ρ line, 2 fall below the 0.60 pooled-precision line while 18 meet both; both are non-baseline rules (pancreas cluster-level score rule and GSE176078 `COL1A1`), and under a median-precision criterion 3 units fall below and 17 meet both. What the data establish is a limit on sufficiency—a pass does not guarantee measured precision—not that ρ and precision generally dissociate.

The 0.85 line is an internal working line, not a published community standard: projection tools apply correlation thresholds only to single-cell assignment and at lower values [38,39], and our targeted check found no published cross-donor pseudobulk line at this value (Methods 4.3). Its status should not distract from the substantive point: strong donor-level rank concordance can coexist with substantial annotation error, missed reference cells and distorted downstream contrasts, which are the properties a user of an annotated compartment needs to know.

## 3.2　Boundaries

Our β estimates quantify discrepancies relative to the author-defined reference, not against an independent biological truth; errors in that reference could increase, decrease or reverse the estimated coupling and the contrast distortion, so compression factors are reference-relative diagnostic quantities, not bounds on biological effects. The groups used to estimate β are split at the median of reference-defined abundance, which makes the contrast far larger than a biological effect. The common upstream of yield and abundance is not decomposed here. The continuous log–log slopes of §2.5 are descriptive elasticities, conditional on reference-defined abundance and without adjustment for donor covariates; because `ln μ_i = ln(C_i/N_i) − ln(A_i/N_i)`, they share the reference count with their predictor, and no errors-in-variables model was fitted. The reported quantities are compositional: relative abundance cannot be read as absolute abundance across cohorts [13,24], and comparing compartments across heterogeneous designs remains an open challenge [25]. No measurement supports |β| above 1.

A further boundary is definitional. The correlations ranked here are endpoint correlations; ranking the compartment's share of all cells instead moves the six cohorts of Table 2 in both directions and would place GSE198732 below the working line (0.748), and across the 30 units 20 pass on the endpoint definition against 17 on compartment share. Statements about which transfer passes are therefore conditional on the endpoint definition (Methods 4.3), on the endpoint gene (the higher COL4A1 association, Pearson 0.54, is not uniform across rules) and on the rule.

The cohort structure is uneven: breast contributes three datasets, two tumour and one non-tumour, so four organs are not four independent tissue contrasts. All 30 fibroblast/CAF-like stromal units gate an operational reference whose label set includes stellate, pericyte, mesenchymal and stromal labels; precision and recall are defined relative to that broader set. Restricting the reference to fibroblast/CAF labels retained 271 of 588 colon donors and 15 of 18 lung donors, lowered colon pooled precision for every rule, and left no pancreatic unit; precision and recall therefore describe a declared label set, not an intrinsic property of the transfer (Tables S20–S23). The ten non-CAF units extend the empirical base to kidney epithelium and PBMC T cells, where the high-ρ, low-precision cell is empty because no unit had pooled precision below 0.60. The result is therefore limited to these five rule templates and three target lineages, not to annotated compartments in general. The T-cell panels were defined for this study and frozen before any gating run, and no independent annotator was run; the reference remains the authors' annotation. Three gaps remain: the off-target and call-ratio cutoffs and the 0.85 line are internal calibrations not validated externally; the reference is the authors' annotation, whose errors are not identifiable from these data; and the five-rule comparison is not a ranking of tools.

---

# 4　Methods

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

This rule removes 3 donors from the lung cohort, 8 from the pancreas cohort
and 303 from the colon cohort; three donors from GSE176078 (CID3941, CID3948 and CID4513, with 8,
15 and 13 reference fibroblasts) and two samples from GSE198732 (RM172 and RM176,
with 110 and 171 cells after QC) were excluded at the same stage, leaving 390 donors
in total across the six cohorts (709 screened, 319 excluded: 3 + 8 + 303
 + 3 + 2). The per-donor contingency table (Additional file 1, Table S1) has 704
 rows, the 390 retained donors plus 314 skipped rows from the three CELLxGENE cohorts; the
five GEO exclusions appear only in the sample flow. The per-donor-by-rule identity table has 1,459
rows (312 retained donors of the three CELLxGENE cohorts × 5 rules − 101 missing pairs),
and the off-target calibration table has 132 rows (27 donors × 5 rules − 3 donors
without a cluster-level call). The CellTypist paired comparison uses its own inclusion rule (≥300 cells
and a matchable donor) and yields lung 18 donors and 18 pairs, colon 535 and 371, and pancreas 19 and 14, against 15, 285 and 12 in the main matrix.

**Table 1　Cohorts.** Six public cohorts, the donors retained by the target-lineage rule of Methods 4.1
and the number of reference target cells per retained donor.

| Cohort | Organ | Condition | Source | Donors retained | Target cells per donor, median (range) |
|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 285 | 250 (20–8506) |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 222 (55–2741) |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 26 | 326 (48–3318) |
| `GSE176078` | breast | tumour | GEO | 23 | 185 (23–1292) |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 15 | 128 (33–547) |
| `31f657dc` | pancreas | normal (adult) | CELLxGENE | 12 | 87 (21–811) |

Source papers: `05a8c945` [17], `CZI_TNBC101` [18], `GSE198732` [15], `GSE176078` [14], `01ff5cf0` [16],
`31f657dc` [10].

The target-cell count is reported per donor rather than per dataset because the resolution of a rank correlation depends on both the number of donors and the number of target cells per donor (§2.4). Two structural features of the table matter here. Breast contributes three cohorts, so four organs are not four independent tissue contrasts. The colon cohort aggregates 285 samples from 29 studies, so its reference consists of 29 annotation sets rather than a single ground truth; each retained unit is one `donor_id` value of the CELLxGENE release, which lists one such identifier per patient, so the 285 retained identifiers are treated as 285 donors. `31f657dc` is the pancreas integration of Xu et al. [10]: 20 donors aged 22–77 years with normal disease status, drawn from four primary studies (Fasolino 2022; Muraro 2016; Tosti 2021; Tritschler 2022) and three assays (`10x 3' v2`, `10x 3' v3`, CEL-seq2).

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
reference-informed numbers (`ruleB`, `ruleC`) reported here come from the pinned runs. Clustering used the 2,000 most
variable genes of each donor; SFRP4, the endpoint gene (Methods 4.3), was among them in 290 of the 390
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
highly variable genes (it did in 337 of the 390 donors), so the independence qualifications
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
**endpoint correlation** is the Spearman ρ across donors between the endpoint read in the called
domain and the endpoint read in the reference domain; it is the primary statistic, and unqualified
"ρ" in the text means this correlation, because the displacement `d_i` and the state contrast
analysed here are endpoint quantities. The **compartment-share correlation** ranks instead the target
cells as a fraction of all cells in the donor (`called/N` in the called domain, `author/N` in the
reference domain). It is reported alongside the endpoint correlation for all six cohorts in
§2.2 and Table 2, and for every unit of the 30-unit matrix in Table S3; the two are not
interchangeable, because they rank different per-donor quantities.

**Lines and targets.** The pass line used throughout is a working line at ρ = 0.85; §2.1 reports its sensitivity. The 0.60 pooled-precision line is also an internal working line, introduced here to tabulate how the two criteria behave jointly. It is not a published threshold; it constrains precision only and ignores recall. It is applied to pooled precision in Figs. 1c and 3 and to per-sample precision in Fig. 2b. The four-cell tally of §2.1 is a precision-only sensitivity analysis, not a usability classification. The stricter provisional target used in §2.7 to derive the two-sided call-ratio sentinels (0.85 to 1.30) is precision and recall ≥ 0.75, and the two lines are not interchangeable. A pooled call ratio outside the sentinels is a warning signal for further checks, not a strict exclusion: the sentinels are rounded conservatively, and a pooled ratio just outside either one remains compatible with precision and recall reaching the 0.75 target. The joint tally of the two lines over the 30 dataset-by-rule units, meaning the number of units each line passes or fails in the four cells, is generated from the endpoint and precision tables by `code/a8_decision_table.py` (`results/a8/decision_table.csv`, `results/a8/decision_metrics.csv`). The same table is recomputed at working lines of 0.80 and 0.90 with the precision line held at 0.60 (`results/a8/threshold_sensitivity.csv`). Both working lines are internal conventions fixed for this analysis and applied throughout. The off-target fraction levels were calibrated on the 132 donor-by-rule lung and pancreas combinations described below and remain internal to that calibration set.

**Origin of the line.** The 0.85 line is an internal working line, not a published
community standard. Projection tools gate single-cell assignment on correlation thresholds:
scmap-cluster requires agreement of at least two of three similarity measures (cosine,
Pearson, Spearman) and a maximum above a default of 0.7, whereas its cell-level mode
uses cosine similarity only, requires the three nearest neighbours to share a label, and
defaults to 0.5 [38]; clustifyr reports that a minimum correlation cutoff of 0.4
 to 0.5 is generally satisfactory, or a relative cutoff of 0.8 times the
highest correlation coefficient among clusters [39]. These thresholds apply to single-cell
similarity, not to a correlation between donor-level pseudobulk profiles. A targeted check of PubMed title–abstract
records and PMC open-access full texts (17 December 2026) did not identify a published pass line
at 0.85 for a cross-donor pseudobulk correlation; its extraction table is
`results/a11/literature_cutoffs.csv`. The check was a convenience sample ranked by relevance, was
not dual-screened, and is not a prevalence estimate.

**Off-target fraction levels.** The quantity called the off-target fraction in the text is the
independent-panel definition (`purity_outInd`, denoted `purInd` in the calibration tables): the fraction
of called cells whose argmax over a marker panel disjoint from the gating panel is a non-target lineage.
It is a diagnostic, not a bound, and its reading is one-sided as described in §2.7; the literal single-marker
definitions (`pur1`, `pur2` in Table S7) are reported for comparison only and are not used by the
decision flow. The two branches of Fig. 6a apply different provisional rules; these cutoffs are internal values shown as a checklist, not a validated standard. In the D2 branch (reference counts
available) a single provisional cutoff is used: a reading at or above 0.15, the threshold in use,
flags the transfer for further checks. In the D3 branch (expression matrix only) three levels are used: a reading at
or above 0.5 flags the transfer for further checks; a reading at or above 0.15 and below 0.5 is suspect
and needs local calibration; and a reading below 0.15 is not evidence of adequacy unless the panel
covers the locally dominant off-target lineage. The two branches use different numbers because they
answer different questions: in D2 the call-ratio sentinels already provide the primary flag, so the
off-target fraction is read against a single internally calibrated cut at 0.15, whereas in D3 it is the
only annotation-quality diagnostic available, so the same 0.15 is the lower level and 0.5 the level at which
the reading triggers a flag. In the calibration table (132 donor-by-rule
combinations), 18 combinations reached 0.5 on `purInd` and all 18 had precision below 0.5. The two levels carry a two-way cost, tabulated with counts in Additional file 4 (Table S7) and
quoted in §2.7. Both levels come from this internal calibration set and have not been validated
externally; it defines provisional values used here, not that 0.15 is an optimum, and 0.15
 is an internal compromise between the two costs rather than a fitted optimum.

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
analyses yield different donor counts and slightly different ρ values for the same cohort; the numbers
are reported with their own counts and are not mixed.

The adult models differ in provenance, and none is an independent adult test in pancreas. The
pancreatic cohort integrates four adult studies (Methods 4.1), and the three single-study models are
trained on three of those studies, so their training source overlaps the query cohort at the study
level and probably at the donor level; they are reported as a sensitivity analysis of model choice,
not as a test of transferring an annotator across cohorts. The combined `Adult_Human_Pancreas` model
shares its label set with the reference annotation (its public metadata do not document its training
set), and per-cell agreement with the reference is 0.971, 0.984 and 0.974 in three
donors checked, so its scores are reported as a label-matched, near-in-sample ceiling rather than an
independent estimate. The fetal model is the only pancreas model without this overlap and is
developmentally mismatched, so it is reported only as a sensitivity analysis. For every model, pooled
precision and pooled recall use all evaluated donors and ρ uses the pairs with both endpoints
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
the endpoint. In this design endpoint ρ still reaches the working line in most null cohorts (99.0%
at β = −0.35 under the GSE198732 structure, 85.0% under GSE176078), the compartment-share test rejects
in none of the 300 cohorts at any β, and endpoint rejection lies between 0.3% and 7.7% (4.7%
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
recomputed under a beta-binomial draw with intraclass correlation 0.01, 0.05 and 0.10 (2,000 draws
per cohort, seed 0; `code/a10_overdispersion_sensitivity.py`,
`results/a10/overdispersion_sensitivity.csv`).

The **endpoint-sampling reference** used in §2.4 is a fourth, simpler construction: for each cohort
the observed per-donor reference proportions are held fixed and the endpoint is re-estimated from the
observed number of target cells, `p̂_i ~ Binom(n_i, p_i)/n_i`, 2,000 times per cohort with seed 0. It is
a reference distribution for reading an endpoint from a finite number of target cells with no
displacement in the mean, not the outcome of a gate with zero classification error (a gate whose called
domain coincided with the reference would return ρ = 1). It is reported as a median with its central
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
`08648660-9898-4644-a9a1-ff3a159a0041`, file md5 `f2325e948d5b870f083c5ffe2561a9ee`; 225,177
cells, 30,635 genes, 77 donors; counts taken from the `.raw` slot of the released file) and
OneK1K PBMC [41] (CELLxGENE dataset version `1e44db10-b572-46cc-adae-dcc7acd44ca6`, file md5
`3a21c0752190ab5cb53aeef84c49d9f5`; 1,248,980 cells, 35,528 genes, 981 donors;
counts taken from `X`). In both, the reference was the ontology `cell_type` column and target cells were
matched by the regular expression `epithelial|podocyte|collecting duct|loop of henle|tubule|parietal|papillary`
(kidney; 165,057 cells) or `t cell|thymocyte` (PBMC; 884,454 cells). The kidney release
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
| S3 | The 30 dataset-by-rule matrix: ρ (endpoint and compartment share), donors in ρ, pooled and median precision, recall and call ratio per unit, with the raw two-sided p-value and Benjamini–Hochberg q (30 units) | 30 | `a6_merge_units.py`, `a6_rho_comp.py` |
| S4 | Coupling quantities: β̂, compression factor, contrast bias and endpoint bias per cohort, with donor-level bootstrap 95% CI for β̂, the fixed-split sensitivity, and the continuous-abundance sensitivity (log–log and Theil–Sen slopes, 35th/65th-percentile cut-offs) | 2 | `a_coupling_fold.py`, `a15_beta_bootstrap_ci.py`, `a16_continuous_abundance_sensitivity.py` |
| S5 | Simulated curves: dilution, dilution with binomial true positives, a heterogeneity sweep at the fitted dispersion, coupling sweep and null cohorts, with the parameters each was run at | 142 | `30_dilution_sim.py`, `31_coupling_sim.py` |
| S6 | Endpoint-sampling reference per cohort: median, central interval and half-width | 30 | `a_rho_floor_obs.py` |

**Additional file 2** (`supplementary/Additional_file_2.pdf`, generated by `a_suppl_rules_pdf.py`), the rule-level definitions and panel gene lists of Methods 4.2 reproduced
as a one-page supplement, so that the gating rules can be applied without the repository.

The per-donor by rule decomposition used for the mixture-identity check (1,459 donor-by-rule
combinations, `dataset`, `donor`, `rule`, `called`, `n_fp`, `ptil_obs`, `ptil_pred`, residual) is
provided as Additional file 3 (`.csv`, `supplementary/Additional_file_3.csv`).

**Additional file 4** (`supplementary/Additional_file_4.xlsx`, Table S7), the operating points of the R2 off-target-fraction diagnostic (Fig. 6c): for each of
the three definitions of the off-target fraction and each of the eight candidate thresholds (24 rows, including the 0.15 and 0.50 levels used in the two branches), `n_pass`, `n_flag`, `pass_bad_n` (passed units with precision below 0.5), `flag_good_n` (flagged units with precision at or above 0.5) and the corresponding fractions, computed on the donor-by-rule combinations of the calibration set (lung and pancreas donors).
These are the source for Fig. 6c and for the two-way cost at 0.15 and 0.50 quoted in §2.7.

**Additional file 5** (`supplementary/Additional_file_5.xlsx`, Table S8), samples screened, donors retained and exclusion reasons per
cohort (sheet S8; also `supplementary/Table_S8_cohort_inclusion.csv` and `.md`, generated by `a_suppl_inclusion.py`): the
inclusion rule applied per cohort, the number of screened and retained samples, the reason each excluded
sample failed, and for `GSE176078` the two conventions used in the text (23 retained donors; all 26
sequenced samples, open symbols in Figs. 2b and 3b).

**Additional file 6** (`supplementary/Additional_file_6.xlsx`), fifteen tables that support the per-sample, second-lineage, calibration and
sensitivity statements: S9, per-sample precision for the 26 GSE176078 samples (sample, `cid`, called cells, author-annotated reference cells, true positives, precision, endpoint, reference endpoint and total cells; 26 rows); S10, the two second-lineage per-donor gate tables (KPMP 77 rows and OneK1K 981 rows, 1,058 rows in total; tissue-specific compartment columns are left blank for the other dataset); S11, the beta-binomial overdispersion sensitivity of the endpoint-sampling reference (24 rows); S12, the ten calibration units (2 datasets × 5 rules; 15 lung and 12 pancreas donors): median true off-target fraction, median precision, donors with precision below 0.5, and median, violation count, slack and Spearman ρ of the `pur1`, `pur2` and `purInd` readings (10 rows); S13, a per-donor record of whether SFRP4
was among the highly variable genes entering the cluster-level (`ruleB`) and reference-informed (`ruleC`) clustering, with
the replayed and frozen call counts of both rules (390 rows); S14, the endpoint sensitivity summary with the SFRP4 and COL4A1 values of the 30-unit ρ line, the four-cell tally, the ρ–precision association, the count of flipped ρ-line verdicts and the association by rule subgroup (pooled, the two clustering rules, the cell-level score rule, the three non-clustering rules) side by side; S15, the 30 units under both endpoint genes (ρ, pass verdict, pooled precision, compartment-share ρ); S16, the COL4A1 endpoint per donor (author-domain and gated-domain positive fractions for the five rules, high-variable-gene membership; 390 rows); S17, the candidates screened for the sensitivity endpoint (per-cohort median positive fractions, specificity and high-variable-gene membership, ranked by the pre-specified, data-dependent rule; 61 rows); S18, the per-label composition of the broad reference for all six cohorts (one row per dataset × author label: cell count, donors, share of all cells and of the reference, and flags for inclusion in the broad and narrow references; 107 rows); S19, the cohort-level reference composition summary (6 rows: reference and narrow-reference cell counts, share of all cells, reference labels and excluded labels); S20, the narrow-reference results for the five rules in the two cohorts that yielded units, colon and lung (10 rows: donor counts, pooled precision, recall and call ratio, endpoint and compartment-share ρ, and pass decisions); S21, the same units under the broad and narrow references side by side for the three CELLxGENE cohorts (15 rows, including the pancreas rows with no narrow-reference unit); S22, narrow-reference donor screening and retention per cohort (3 rows); S23, narrow-reference 2×2 pass tallies per cohort and overall (4 rows).

**Additional file 7** (`supplementary/Additional_file_7.pdf`), Supplementary Figure S1 (Fig. S1): the null-cohort simulation described in Methods 4.5, shown as a figure. Donors are paired by reference-defined abundance and the group label is randomised within each pair; the figure gives, across 300 simulated cohorts at each beta, the percentage in which endpoint ρ reaches the 0.85 working line and the percentage in which a two-sided Mann-Whitney test on the endpoint rejects at p < 0.05, with the compartment-share test rejecting in none. The PDF contains the figure and its full legend; source data are in Additional file 1, Table S5.

The four workbooks are assembled from the frozen tables under `results/` by `a_suppl_pack.py`;
no value in them was typed by hand.

---

# References

1. Andreatta M, Berenstein AJ, Carmona SJ. scGate: marker-based purification of cell types from heterogeneous single-cell RNA-seq datasets. *Bioinformatics*. 2022;38(9):2642–4. doi:10.1093/bioinformatics/btac141.

2. Ergen C, Xing G, Xu C, Kim M, Jayasuriya M, McGeever E, et al. Consensus prediction of cell type labels in single-cell data with popV. *Nat Genet*. 2024;56(12):2731–8. doi:10.1038/s41588-024-01993-3.

3. Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, et al. A comparison of automatic cell identification methods for single-cell RNA sequencing data. *Genome Biol*. 2019;20:194. doi:10.1186/s13059-019-1795-z.

4. Fu J. Scoring cell types by RNA content: a reusable audit framework and its application to single-cell lactylation claims. *Biol Methods Protoc*. 2026;11(1):bpag069. doi:10.1093/biomethods/bpag069.

5. Chang C-J, Hsu C-Y, Liu Q, Shyr Y. VICTOR: validation and inspection of cell type annotation through optimal regression. *Comput Struct Biotechnol J*. 2024;23:3270–80. doi:10.1016/j.csbj.2024.08.028.

6. Christidis A, Ghazi A, Chawla S, Turaga N, Gentleman R, Geistlinger L. scDiagnostics: systematic assessment of cell type annotation in single-cell transcriptomics data. *Brief Bioinform*. 2026;27(5):bbag496. doi:10.1093/bib/bbag496.

7. Pasquini G, Rojo Arias JE, Schäfer P, Busskamp V. Automated methods for cell type annotation on scRNA-seq data. *Comput Struct Biotechnol J*. 2021;19:961–9. doi:10.1016/j.csbj.2021.01.015.

8. Clarke ZA, Andrews TS, Atif J, Pouyabahar D, Innes BT, MacParland SA, Bader GD. Tutorial: guidelines for annotating single-cell transcriptomic maps using automated and manual methods. *Nat Protoc*. 2021;16:2749–64. doi:10.1038/s41596-021-00534-0.

9. Domínguez Conde C, Xu C, Jarvis LB, Rainbow DB, Wells SB, Gomes T, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. *Science*. 2022;376(6594):eabl5197. doi:10.1126/science.abl5197.

10. Xu C, Prete M, Webb S, Jardine L, Stewart BJ, Hoo R, et al. Automatic cell-type harmonization and integration across Human Cell Atlas datasets. *Cell*. 2023;186(26):5876–91.e20. doi:10.1016/j.cell.2023.11.026.

11. Caglayan E, Liu Y, Konopka G. Neuronal ambient RNA contamination causes misinterpreted and masked cell types in brain single-nuclei datasets. *Neuron*. 2022;110(24):4043–4056.e5. doi:10.1016/j.neuron.2022.09.010.

12. Young MD, Behjati S. SoupX removes ambient RNA contamination from droplet-based single-cell RNA sequencing data. *GigaScience*. 2020;9:giaa151. doi:10.1093/gigascience/giaa151.

13. Roche KE, Mukherjee S. The accuracy of absolute differential abundance analysis from relative count data. *PLoS Comput Biol*. 2022;18:e1010284. doi:10.1371/journal.pcbi.1010284.

14. Wu SZ, Al-Eryani G, Roden DL, Junankar S, Harvey K, Andersson A, et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet*. 2021;53:1334–47. doi:10.1038/s41588-021-00911-1.

15. Murrow LM, Weber RJ, Caruso JA, McGinnis CS, Phong K, Gascard P, et al. Mapping hormone-regulated cell–cell interaction networks in the human breast at single-cell resolution. *Cell Syst*. 2022;13:644–64.e8. doi:10.1016/j.cels.2022.06.005.

16. Sikkema L, Ramírez-Suástegui C, Strobl DC, Gillett TE, Zappia L, Madissoon E, et al. An integrated cell atlas of the lung in health and disease. *Nat Med*. 2023;29:1563–77. doi:10.1038/s41591-023-02327-2.

17. Marteau V, Nemati N, Handler K, Raju D, Kirchmair A, Rieder D, et al. Single-cell integration and multi-modal profiling reveals phenotypes and spatial organization of neutrophils in colorectal cancer. *Cancer Cell*. 2026;44(1):146–65.e14. doi:10.1016/j.ccell.2025.12.003.

18. Yan Y, Lin Y, Kumar T, Bai S, Thennavan A, Li J, et al. Ecotypes of triple-negative breast cancer in response to chemotherapy. *Nature*. 2026;654:1088–97. doi:10.1038/s41586-026-10469-9.

19. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. doi:10.1186/s13059-017-1382-0.

20. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep*. 2019;9:5233. doi:10.1038/s41598-019-41695-z.

21. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B*. 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.

22. Wilson EB. Probable inference, the law of succession, and statistical inference. *J Am Stat Assoc*. 1927;22:209–12. doi:10.1080/01621459.1927.10502953.

23. Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. New York: Chapman and Hall/CRC; 1994. doi:10.1201/9780429246593.

24. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. Microbiome datasets are compositional: and this is not optional. *Front Microbiol*. 2017;8:2224. doi:10.3389/fmicb.2017.02224.

25. Lähnemann D, Köster J, Szczurek E, McCarthy DJ, Hicks SC, Robinson MD, et al. Eleven grand challenges in single-cell data science. *Genome Biol*. 2020;21:31. doi:10.1186/s13059-020-1926-6.

26. Hurlbert SH. Pseudoreplication and the design of ecological field experiments. *Ecol Monogr*. 1984;54(2):187–211. doi:10.2307/1942661.

27. Cameron AC, Gelbach JB, Miller DL. Bootstrap-based improvements for inference with clustered errors. *Rev Econ Stat*. 2008;90(3):414–27. doi:10.1162/rest.90.3.414.

28. Bolker BM, Brooks ME, Clark CJ, Geange SW, Poulsen JR, Stevens MHH, et al. Generalized linear mixed models: a practical guide for ecology and evolution. *Trends Ecol Evol*. 2009;24(3):127–35. doi:10.1016/j.tree.2008.10.008.

29. Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. *Nat Commun*. 2021;12:738. doi:10.1038/s41467-021-21038-1.

30. Bland JM, Altman DG. Statistical methods for assessing agreement between two methods of clinical measurement. *Lancet*. 1986;327(8476):307–10. doi:10.1016/S0140-6736(86)90837-8.

31. Lin LI-K. A concordance correlation coefficient to evaluate reproducibility. *Biometrics*. 1989;45(1):255–68. doi:10.2307/2532051.

32. Schober P, Boer C, Schwarte LA. Correlation coefficients: appropriate use and interpretation. *Anesth Analg*. 2018;126(5):1763–8. doi:10.1213/ANE.0000000000002864.

33. Kim T, Lo K, Geddes TA, Kim HJ, Yang JYH, Yang P. scReClassify: post hoc cell type classification of single-cell RNA-seq data. *BMC Genomics*. 2019;20(Suppl 9):913. doi:10.1186/s12864-019-6305-x.

34. Li B, Zhang W, Guo C, Xu H, Li L, Fang M, et al. Benchmarking spatial and single-cell transcriptomics integration methods for transcript distribution prediction and cell type deconvolution. *Nat Methods*. 2022;19(6):662–70. doi:10.1038/s41592-022-01480-9.

35. Wolff RF, Moons KGM, Riley RD, Whiting PF, Westwood M, Collins GS, et al. PROBAST: a tool to assess the risk of bias and applicability of prediction model studies. *Ann Intern Med*. 2019;170(1):51–8. doi:10.7326/M18-1376.

36. Collins GS, Moons KGM, Dhiman P, Riley RD, Beam AL, Van Calster B, et al. TRIPOD+AI statement: updated guidance for reporting clinical prediction models that use regression or machine learning methods. *BMJ*. 2024;385:e078378. doi:10.1136/bmj-2023-078378.

37. Nature [Editorial]. Tools such as ChatGPT threaten transparent science; here are our ground rules for their use. *Nature*. 2023;613(7945):612. doi:10.1038/d41586-023-00191-1.

38. Kiselev VY, Yiu A, Hemberg M. scmap: projection of single-cell RNA-seq data across data sets. *Nat Methods*. 2018;15(5):359–62. doi:10.1038/nmeth.4644.

39. Fu R, Gillen AE, Sheridan RM, Tian C, Daya M, Hao Y, et al. clustifyr: an R package for automated single-cell RNA sequencing cluster classification. *F1000Res*. 2020;9:223. doi:10.12688/f1000research.22969.2.

40. Lake BB, Menon R, Winfree S, et al. An atlas of healthy and injured cell states and niches in the human kidney. *Nature*. 2023;619(7970):585–94. doi:10.1038/s41586-023-05769-3.

41. Yazar S, Alquicira-Hernandez J, Wing K, et al. Single-cell eQTL mapping identifies cell type–specific genetic control of autoimmune disease. *Science*. 2022;376(6589):eabf3041. doi:10.1126/science.abf3041.

---

# Declarations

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

---

# Figure legends

**Fig. 1 Rank correlation and annotation precision across 30 dataset-by-rule units.** (**a**) Spearman ρ (left) and pooled precision (right) for six datasets (rows) and five gating rules (columns; `ruleA`–`ruleE`, Methods 4.2); both halves share one colour scale. Boxed cells mark pancreas cluster-level score rule (ρ 0.939, precision 0.135), lung `COL1A1` rule (ρ 0.039, precision 0.209) and pancreas `PDGFRA` rule (ρ −0.231, precision 0.749). (**b**) Observed endpoint ρ against median target cells per donor, with the finite-cell endpoint-sampling reference at the same donor and cell counts (vertical bars, 2.5th–97.5th percentile; horizontal bar, median; 2,000 draws per cohort). The reference is a sampling distribution, not an error-free gate. (**c**) ρ against pooled precision, coloured by rule; dashed lines mark ρ 0.85 and pooled precision 0.60. The rank association does not keep its sign across rules (−0.43 for the cluster-level score rule against +0.66 for the `PDGFRA` rule).

**Alt text:** Three-panel figure. (a) Paired heatmaps of ρ and pooled precision for six datasets by five gating rules. (b) Observed ρ against median target cells per donor with finite-cell endpoint-sampling intervals. (c) Rho against pooled precision coloured by rule, with lines at 0.85 and 0.60.

**Fig. 2 A rank-correlation threshold passes two breast cohorts whose donor-median precision or recall fails in opposite directions.** (**a**) GSE198732 (n = 26, normal; ρ 0.899) and GSE176078 (n = 23, tumour; ρ 0.935) both clear the 0.85 working line, but their median per-donor call ratios are 0.78 (missed cells, 88% of errors) and 1.72 (false positives, 99% of errors). GSE198732 fails on recall; GSE176078 fails the 0.60 precision line at the donor median (0.582) but not on pooled precision (0.628). (**b**) Per-sample precision in GSE176078, 26 sequenced samples (one per donor); median 0.568. Open symbols mark the three samples below the 20-cell donor floor (Methods 4.1). (**c**) Simulating uniform over-calling with the contamination share held fixed across donors: precision follows 1/(1+k) to 0.512, while ρ with binomial true positives stays at 0.980. (**d**) The same simulation in the ρ–precision plane; all points lie above the ρ threshold.

**Alt text:** Four-panel figure. (a) Two breast cohorts that both clear the 0.85 line despite opposite error modes, separated by median call ratio. (b) Per-sample precision in GSE176078 with median and donor floor. (c) Uniform-dilution simulation in which precision falls while ρ remains high. (d) The same points in the ρ–precision plane above the threshold.

**Fig. 3 Rank concordance stays high in three breast cohorts whose annotation precision differs.** (**a**) Cohort-level Spearman ρ (SFRP4 endpoint; Methods 4.3) against precision for GSE176078, GSE198732 and CZI_TNBC101 (filled symbols, donor medians; hollow, pooled values). For GSE176078 the median (0.582) lies below the 0.60 precision line and the pooled value (0.628) above it. Lines show simulations of uniform over-calling and under-calling (Methods 4.5); both stay above the 0.85 ρ line. (**b**) Per-sample precision against the call ratio (called/author, log scale); the dotted curve is the count-based upper bound precision = 1/ratio. GSE176078 lies above parity (99% of errors false positives); GSE198732 lies below parity (recall 0.735; 88% of errors missed cells). Open symbols mark samples below the 20-cell donor floor.

**Alt text:** Two-panel figure. (a) Cohort-level ρ against precision for three breast cohorts (filled symbols, donor medians; hollow, pooled values) with simulated uniform over-calling and under-calling curves, both above the 0.85 ρ line; the 0.60 precision line separates GSE176078 (median 0.582, pooled 0.628) from the others. (b) Per-sample precision against the call ratio (called/author, log scale) with the count-based upper bound precision = 1/ratio; GSE176078 (all 26 sequenced samples are drawn, those below the 20-cell donor floor as open symbols) lies above parity with 99% of errors false positives, GSE198732 lies below parity (88% of errors missed cells), and CZI_TNBC101 is shown for reference.

**Fig. 4 Uniform dilution keeps the endpoint ranking and lowers annotation precision.** (**a**) Cross-sample Spearman ρ (SFRP4 endpoint; Methods 4.3) under uniform over-calling in the GSE176078 structure; the contamination share is constant across samples. Solid line: analytic envelope, 1.00 without contamination to 0.995 at the highest level. Dashed line: the same total error spread unevenly. Dotted line: with cell-level sampling of true positives, ρ is 0.980 at the start and declines slightly. Star: observed GSE176078 (ρ 0.935). (**b**) Simulated median per-sample precision over the same dilution, falling to 0.668 at half range and 0.512 at the highest level, near 1/(1+k). Star: observed GSE176078 precision (0.582). (**c**) Precision–recall plane: over-calling keeps recall and lowers precision; under-calling keeps precision and lowers recall. Stars: observed GSE176078; diamond: GSE198732 (precision 0.950, recall 0.735). (**d**) Cross-sample ρ as the dispersion of contamination across samples increases; ρ stays near the observed 0.935 and above 0.85.

**Alt text:** Four-panel dilution simulation in the GSE176078 structure. (a) Cross-sample ρ stays high, from 1.00 to 0.995 at the highest contamination level. (b) Simulated per-sample precision falls to 0.512, near the bound 1/(1+k). (c) Precision–recall plane with over- and under-calling arms. (d) Rho remains near the observed 0.935 as contamination dispersion increases.

**Fig. 5 Abundance-coupled annotation error scales abundance contrasts by exp(2β), while the state-contrast bias depends on the error mode.** (**a**) Per-sample yield factor (called/author) against reference-defined compartment fraction, log–log axes, for GSE176078 and GSE198732; dashed line, parity. Beta is half the log ratio of pooled yield between the upper and lower halves of reference-defined abundance (Methods 4.5); measured values are −0.158 in GSE176078 and −0.246 in GSE198732. (**b**) Cross-sample endpoint ρ against beta for the two cohort structures with sampling of true positives; bands give the range across simulated cohorts and the vertical band marks the measured couplings. (**c**) Abundance-contrast bias (observed minus reference-defined log2 fold change) against beta; the line is 2β/ln2 and markers are the two cohorts. (**d**) State-endpoint bias against beta for the same homogeneous structures; stars are the observed cohorts. GSE176078 lies on the over-calling branch; GSE198732 is in a mixed regime. (**e**) Sign and size of abundance and state biases for each homogeneous error mode and each sign of beta, evaluated at beta = 0.35 and beta = −0.35; the dot marks GSE176078 only, and GSE198732 is not placed in a cell.

**Alt text:** Five-panel figure. (a) Per-sample yield factor against reference-defined compartment fraction for two cohorts, with measured coupling beta. (b) Endpoint ρ against beta, flat over the measured couplings. (c) Abundance-contrast bias against beta following 2β/ln2. (d) State-endpoint bias against beta; GSE176078 lies on the over-calling branch and GSE198732 in a mixed regime. (e) Sign table of abundance and state biases for homogeneous error modes at beta = 0.35 and beta = −0.35; the dot marks GSE176078 only.

**Fig. 6 Reporting checklist for an annotated compartment with provisional cutoffs.** (**a**) Four branches determined by available data. D1 (per-cell reference labels): report precision, recall and displacement directly. D2 (reference counts only): report R0 (donor count, target cells, total cells N_i, called and reference counts), R1 (call ratio) and, with a disjoint marker panel, R2 (off-target fraction); ratios outside the two-sided sentinel or R2 at or above 0.15 flag for further checks, and N_i gives the inclusion–exclusion lower bound TP_i ≥ max(0, called_i + author_i − N_i). D3 (expression matrix only): only R2 is available; readings at or above 0.5 flag, between 0.15 and 0.5 require local calibration, and below 0.15 are not evidence unless the panel covers the locally dominant off-target lineage. D4 (none): not identifiable. All cutoffs are provisional (Methods 4.3). (**b**) Binding count-based bound: precision ≤ 1/ratio above parity, recall ≤ ratio below parity; points are GSE176078 and GSE198732. (**c**) Two-way cost of R2 over eight thresholds in 132 donor-by-rule calibration combinations; solid, passing units with precision below 0.5; dashed, flagged units with precision at or above 0.5; vertical lines at 0.15 and 0.5.

**Alt text:** Three-panel figure. (a) Four-branch checklist (D1–D4) with provisional cutoffs: D1 has per-cell labels; D2 reports R0, R1 and R2 with an inclusion-exclusion lower bound using total cells N_i; D3 has only R2 at three levels; D4 is not identifiable. (b) Count-based precision or recall bound depending on call ratio, with GSE176078 and GSE198732. (c) Cost curves of the R2 diagnostic over the calibration set.

**Fig. 7 Two non-CAF target lineages: endpoint and compartment-share ρ in kidney epithelium and PBMC T cells.** (**a**) Ten dataset-by-rule units (two datasets × five rules); filled symbols, endpoint ρ (kidney LRP2, T-cell IL7R); open symbols of the same shape, compartment-share ρ of the same unit at the same pooled precision. Blue: KPMP kidney epithelial target (73 retained donors); orange: OneK1K PBMC T-cell target (975 retained donors). Shapes give rules A–E (Methods 4.2; single-marker D is EPCAM or CD3D, E is KRT8 or CD3E). Dashed lines mark ρ 0.85 and pooled precision 0.60. Endpoint ρ reaches the line in 7 units and compartment-share ρ in 1. (**b**) Decision table at these lines: green, both met; red, below the ρ line with precision at or above the line; left bar, endpoint ρ; right hatched bar, compartment-share ρ. In kidney ruleC, 13 of 73 donors had no called cell and enter the compartment-share ρ at zero; in PBMC ruleB, 1 of 975 donors is in the same position. No unit has pooled precision below the line.

**Alt text:** Two-panel figure. (a) Endpoint ρ (filled) and compartment-share ρ (open) for ten units in kidney epithelium and PBMC T cells, with lines at ρ 0.85 and precision 0.60. (b) Stacked bars of decisions under both ρ definitions; no unit lies below the precision line.
