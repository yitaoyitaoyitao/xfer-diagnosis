# Cover letter

> 目标期刊：**Genome Biology**，Research 类型
> 定位（据 `A_SUBMISSION_ASSESSMENT.md` §0）：本文形态是「**不可识别性结果 + 一份排除式报告标准**」，
> 不是 benchmark、不是工具。cover letter 必须把这一点立在第一段，否则会被按 benchmark 审。
> 2026-12-21：按作者确认改为单作者版，署名与通讯信息已填；无推荐审稿人。

---

Dear Editors of *Genome Biology*,

I submit for your consideration a manuscript entitled **"High donor-level rank concordance can conceal
annotation error and quantitative bias in single-cell compartments"**.

**The problem.** Every atlas-scale comparison is preceded by sorting cells into compartments, and the
sorted compartments then serve as denominators for abundance and cell-state analyses. Practitioners
often judge whether a compartment is usable by correlating a per-sample summary against an
author-annotated reference and reading a rank correlation at or above a working threshold of 0.85 [F252]
as a pass. I show, on six public fibroblast/CAF-like stromal cohorts spanning four organs and 390 donors,
with an exploratory extension to kidney epithelium and PBMC T cells, that strong donor-level rank
concordance can coexist with substantial annotation error, missed reference cells and distortion of
downstream quantitative contrasts.

**What is new.** The result is not a benchmark ranking of annotation tools. It is a statement about what
rank concordance can and cannot establish, with a proposed reporting checklist:

1. Across 30 dataset-by-rule units, rank correlation does not establish annotation precision or
   quantitative fidelity: 2 [F261] of the 20 [F256] units at or above the rho line had pooled precision
   below 0.60 [F253] (including one with rho 0.939 [F43] and precision 0.135 [F42]), while 7 [F262] of
   the 10 [F257] units below the line reached the precision line. A sensitivity endpoint chosen by a
   fixed rule (COL4A1) flipped 14 [F575] of 30 verdicts and left the two-directional discordance intact.
   The divergence is not confined to rank statistics: in GSE198732, endpoint rho was 0.899 [F04] and
   pooled precision 0.928 [F49], yet the reference-defined abundance contrast was compressed from
   2.87-fold [F569] to 1.76-fold [F570].
2. The reference itself is an operational union of author labels, so I tabulate its per-label composition
   (Additional file 6, Tables S18–S19). With a narrower fibroblast/CAF-only reference, colon pooled
   precision fell for all five rules (cell-level score rule 0.842 [F45] to 0.649 [F819]; cluster-level
   score rule 0.776 [F820] to 0.581 [F823], below the 0.60 [F253] line) while endpoint rho stayed at or
   above 0.85 [F252] in all 5 [F831] colon units; 271 [F813] of 588 [F814] colon donors and 15 [F811] of
   18 [F812] lung donors were retained, and the pancreatic reference labels are stellate cells, so no
   pancreatic unit remained (Tables S20–S23).
3. At donor counts in common use (12–15), a finite-cell endpoint-sampling reference has a median rank
   correlation of 0.804 [F108] in pancreas (12 donors) and 0.882 [F110] in lung (15 donors), with a
   pancreatic half-width of 0.279 [F101], so a fixed threshold has little resolving power at these
   sample sizes. Precision and recall have exact *upper* bounds computable from two counts; the
   inclusion–exclusion lower bound needs a donor's total cell count and is zero at the pooled level in
   all 30 [F601] fibroblast/CAF-like stromal units. It is positive in the non-CAF datasets, but its
   positivity tracks a target lineage occupying a large share of the sample, not better-validated
   annotation. I turn this into a four-item reporting set (donor counts, call ratio, off-target fraction,
   endpoint displacement) that flags a transfer for further checks but cannot certify a usable one.

Two extensions bound and stress-test this result. In the two non-CAF datasets — kidney epithelium and
PBMC T cells, ten units — pooled precision stayed at or above the precision line in every unit, leaving
the high-rho, low-precision cell empty, while endpoint and compartment-share correlations still diverged.
In the fibroblast/CAF-like stromal cohorts, a donor-level bootstrap of the abundance-coupling coefficient
and continuous log–log slopes (OLS and Theil–Sen, with alternate cut-offs) keep the coupling negative;
the continuous estimators disagree on nominal significance in the smaller breast cohort, and I report
that cohort as weak rather than upgrading it.

**Why *Genome Biology*.** Three benchmark-style negative results with a similar shape have appeared in
this journal and its peers recently — zero-shot single-cell foundation models assessed against simple
baselines, and spatial-domain algorithms assessed against curated niches. Each argues that a widely used
evaluation statistic does not measure what its users take it to measure. This manuscript makes the same
kind of argument for the annotation step, which precedes all of those analyses, and it does so with a
result that is independent of any particular dataset: the bounds are exact, the identity linking
abundance bias to the coupling coefficient carries no free parameter, and the sample-size limit is
reproduced by resampling the observed counts. I believe this fits the journal's interest in community
standards and in reproducibility, and that its readership — the users of atlas resources — is the
audience that needs the reporting set.

**Why the claims are checkable.** Every number quoted in the text is bound to a value in a results table
by an executable assertion that fails if the two disagree, and the md5 of every results table is
recorded. The analysis scripts regenerate every table from the raw cohort files with fixed seeds. This is
reported in Methods 4.6 and is, in my view, part of the contribution rather than a footnote.

**Prior work and boundaries.** I do not claim that rank correlation is uninformative in general: at the
sample sizes studied it measures association rather than agreement, and observed rho can lie below its
finite-cell sampling interval, most visibly in lung (0.468 [F41]). I do not claim generality beyond the
cohorts analysed: all 30 units come from one platform family, three of the six cohorts share an organ,
and the colon cohort's reference is 29 annotation sets rather than a single ground truth. The reference
labels are the authors' annotations, not an independent truth. These boundaries are stated in the
Discussion rather than left for reviewers to find.

**Declarations.** The manuscript is not published or under consideration elsewhere. The author has
approved the submission and declares no competing interests. Full declarations are in the
manuscript.

Yours sincerely,

Xiutao Lu
Department of Pharmacology and Pharmacy, LKS Faculty of Medicine
The University of Hong Kong
L02-44, 2/F, Laboratory Block
21 Sassoon Road, Pokfulam
Hong Kong SAR, China
Email: u3009052@connect.hku.hk
ORCID: https://orcid.org/0009-0001-0235-6057

---

## 内部自查（不投，投稿前删除）

- [ ] 首段必须让编辑看出「这不是工具论文」——原评估把「定错形态」列为最大单点风险
- [ ] 不要在 cover letter 里出现「we present a new tool/benchmark」
- [ ] 三条贡献点与正文 §2.1 / §2.4 / §2.3 一一对应，改正文时要回改这里
- [ ] 若目标刊转 GigaScience，需把「reproducibility」那一段提前，并补代码仓库链接
- [ ] 作者列表与利益冲突声明须与 `06_declarations.md` 一致
