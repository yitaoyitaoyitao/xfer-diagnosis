# Supplementary Table S8. Samples screened, donors retained and exclusions per cohort

| Cohort | Organ | Condition | Source | Screened samples | Retained donors | Excluded | Exclusion reason | Target cells per retained donor, median (range) | Frozen refs |
|---|---|---|---|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 588 | 285 | 303 | author-annotated target-lineage cells < 20, or other cells < 100 (Methods 4.1; a5_gate.py MIN_FIB / MIN_NONFIB) | 250 (20–8506) | F123, F125 |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 29 | 0 | - | 222 (55–2741) | F168 |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 28 | 26 | 2 | after QC < 300 cells (RM172 110, RM176 171); skipped in a5_gate.py | 325.5 (48–3318) | F167, F225, F229, F230 |
| `GSE176078` | breast | tumour | GEO | 26 | 23 | 3 | author-annotated fibroblasts < 20 (8, 15 and 13); drawn as open symbols in Figs. 1b, 2b | 185 (23–1292) | F169, F170, F171, F224 |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 18 | 15 | 3 | author-annotated target-lineage cells < 20, or other cells < 100 (Methods 4.1; a5_gate.py MIN_FIB / MIN_NONFIB) | 128 (33–547) | F121 |
| `31f657dc` | pancreas | normal (adult) | CELLxGENE | 20 | 12 | 8 | author-annotated target-lineage cells < 20, or other cells < 100 (Methods 4.1; a5_gate.py MIN_FIB / MIN_NONFIB) | 87 (21–811) | F122, F124 |
| **Total** | | | | **709** | **390** | **319** | | | |

**Notes.**

1. Inclusion rule (Methods 4.1): a donor is retained when the authors' annotation contains at least 20 target-lineage cells (fibroblast, stellate, pericyte, mesenchymal or stromal) and at least 100 other cells; the other cells are kept because the misassigned population is the subject of the analysis.
2. One sample per donor in all six cohorts; for the two GEO cohorts (`GSE176078`, `GSE198732`) a sample is one GSM sample.
3. `GSE176078`: 26 sequenced samples from 26 donors, 23 retained. The 3 excluded samples have 8, 15 and 13 author-annotated fibroblasts and are drawn as open symbols in Figs. 1b and 2b. Cohort-level statistics use the 23 retained donors (rho 0.935 [F01], pooled precision 0.628 [F47]); using all 26 sequenced samples gives rho 0.867 [F170] and pooled precision 0.573 [F171].
4. The per-donor table (Additional file 1, Table S1; 704 rows) contains the 314 screened but excluded donors of the three CELLxGENE cohorts plus the 390 retained donors; the 3 excluded `GSE176078` samples and the 2 excluded `GSE198732` samples never enter it, hence 704 = 709 − 5.
4b. `GSE198732`: 28 samples screened, 26 retained; the 2 excluded samples (RM172 with 110 cells and RM176 with 171 after QC) fall below the 300-cell QC floor and are skipped in the gating table.
5. `GSE161529` (40 samples: 13 normal, 8 TNBC, 19 ER+) is not part of the six-cohort matrix. It is a week-3 reference cohort used only for cross-cohort checks and is listed here for completeness; it is not included in the totals above.
6. `31f657dc`: pancreas integration of Xu et al. [10]; 20 donors aged 22–77 years, all disease status normal, 12 retained. Pools four primary studies (Fasolino 2022; Muraro 2016; Tosti 2021; Tritschler 2022) and three assays (`10x 3' v2`, `10x 3' v3`, CEL-seq2). The earlier label "fetal normal" came from a CellTypist model name, not from the data (v2 correction).

---

## 中文对照（内部核对）

| 队列 | 器官 | 条件 | 来源 | 测序样本数 | 纳入供者数 | 剔除数 | 剔除理由 | 保留供者目标细胞中位（范围） |
|---|---|---|---|---|---|---|---|---|
| `05a8c945` | colon | tumour | CELLxGENE | 588 | 285 | 303 | 作者注释目标谱系细胞 <20 或其余细胞 <100（Methods 4.1） | 250（20–8506） |
| `CZI_TNBC101` | breast | tumour (TNBC) | CELLxGENE | 29 | 29 | 0 | - | 222（55–2741） |
| `GSE198732` | breast | normal (reduction mammoplasty) | GEO | 28 | 26 | 2 | QC 后 <300 细胞（RM172 110、RM176 171）；a5_gate.py 跳过 | 325.5（48–3318） |
| `GSE176078` | breast | tumour | GEO | 26 | 23 | 3 | 作者注释成纤维细胞 <20（8、15、13）；图 1b、2b 空心点 | 185（23–1292） |
| `01ff5cf0` | lung | tumour-adjacent normal | CELLxGENE | 18 | 15 | 3 | 作者注释目标谱系细胞 <20 或其余细胞 <100（Methods 4.1） | 128（33–547） |
| `31f657dc` | pancreas | normal (adult) | CELLxGENE | 20 | 12 | 8 | 作者注释目标谱系细胞 <20 或其余细胞 <100（Methods 4.1） | 87（21–811） |
| **合计** | | | | **709** | **390** | **319** | | |

注：`GSE161529`（40 例：13 正常、8 TNBC、19 ER+）是 week-3 参照队列，只用于跨队列核对，不并入六队列主矩阵，也不计入合计。
注 6：`31f657dc` 是 Xu et al.[10] 的胰腺整合队列，20 位供者 22–77 岁、疾病状态全为 normal，保留 12 位；汇总四项原始研究（Fasolino 2022、Muraro 2016、Tosti 2021、Tritschler 2022）与三种 assay（10x 3' v2、10x 3' v3、CEL-seq2）。旧版「fetal normal」来自 CellTypist 模型名，不是数据本身（v2 更正）。
