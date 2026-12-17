# Cover letter

> 目标期刊：**Genome Biology**，Research 类型
> 定位（据 `A_SUBMISSION_ASSESSMENT.md` §0）：本文形态是「**不可识别性结果 + 一份排除式报告标准**」，
> 不是 benchmark、不是工具。cover letter 必须把这一点立在第一段，否则会被按 benchmark 审。
> `⟨…⟩` 为待填。

---

Dear Editors of *Genome Biology*,

We submit for your consideration a manuscript entitled **"A rank correlation above threshold does not
certify that an annotated compartment is fit for quantitative use"**.

**The problem.** Every atlas-scale comparison is preceded by sorting cells into compartments, and the
sorted compartments then serve as denominators for abundance and cell-state analyses. Practitioners judge
whether a compartment is usable by correlating its per-sample size against an author-annotated reference
and reading a rank correlation at or above the conventional threshold as a pass. We show, on six public cohorts spanning four
organs and 390 donors, that this check can pass transfers that are wrong in either direction, and we give
a reason why no cheap replacement exists.

**What is new.** The result is not a benchmark ranking of annotation tools. It is an
**non-identifiability statement plus a reporting standard**:

1. Across 30 dataset-by-rule units, rank correlation and annotation precision dissociate, and the rank
   association between them does not even keep its sign across rules.
2. At the donor counts in common use (12–15), a finite-cell endpoint-sampling reference — which holds
   each donor's observed author proportion fixed and re-estimates the endpoint from its target cells —
   has a median rank correlation of 0.804 [F108] in the pancreas (12 donors) and 0.882 [F110] in lung
   (15 donors), with a pancreatic half-width of 0.279 [F101], so the conventional threshold has little
   resolution at these sample sizes. The threshold is a property of the sample size, not of the method.
3. Precision and recall have exact *upper* bounds computable from two counts, and no lower bound exists
   without labels. A certificate is therefore structurally impossible; only disqualifiers are available.
   We turn this into a four-item reporting set (donor counts, call ratio, off-target purity, endpoint
   displacement) that can exclude an unusable transfer but cannot certify a usable one.

**Why *Genome Biology*.** Three benchmark-style negative results with a similar shape have appeared in
this journal and its peers recently — zero-shot single-cell foundation models assessed against simple
baselines, and spatial-domain algorithms assessed against curated niches. Each argues that a widely used
evaluation statistic does not measure what its users take it to measure. Our manuscript makes the same
kind of argument for the annotation step, which precedes all of those analyses, and it does so with a
result that is independent of any particular dataset: the bounds are exact, the identity linking
abundance bias to the coupling coefficient carries no free parameter, and the sample-size ceiling is
reproduced by resampling the observed counts. We believe this fits the journal's interest in
community standards and in reproducibility, and that its readership — the users of atlas resources — is
the audience that needs the reporting set.

**Why the claims are checkable.** Every number quoted in the text is bound to a value in a results table
by an executable assertion that fails if the two disagree, and the md5 of every results table is
recorded. The analysis scripts regenerate every table from the raw cohort files with fixed seeds. This is
reported in Methods 4.6 and is, in our view, part of the contribution rather than a footnote.

**Prior work and boundaries.** We do not claim that rank correlation is uninformative in general: at the
sample sizes studied it retains downward resolution, and it detected the one cohort whose ordering was
genuinely disturbed. We do not claim generality beyond the cohorts analysed: all 30 units come from one
platform family, three of the six cohorts share an organ, and the colon cohort's reference is 29
annotation sets rather than a single ground truth. These boundaries are stated in the Discussion rather
than left for reviewers to find.

**Declarations.** ⟨The manuscript is not published or under consideration elsewhere. All authors have
approved the submission. The authors declare no competing interests.⟩ Full declarations are in the
manuscript.

We would be glad to suggest reviewers with expertise in single-cell annotation benchmarking and in
measurement-error statistics. ⟨Optional: list 3–5 names with affiliations, excluding recent collaborators.⟩

Yours sincerely,

⟨Corresponding author name⟩
⟨Affiliation⟩
⟨Email⟩
on behalf of all authors

---

## 内部自查（不投，投稿前删除）

- [ ] 首段必须让编辑看出「这不是工具论文」——原评估把「定错形态」列为最大单点风险
- [ ] 不要在 cover letter 里出现「we present a new tool/benchmark」
- [ ] 三条贡献点与正文 §2.1 / §2.3 / §3.2 一一对应，改正文时要回改这里
- [ ] 若目标刊转 GigaScience，需把「reproducibility」那一段提前，并补代码仓库链接
- [ ] 作者列表与利益冲突声明须与 `06_declarations.md` 一致
