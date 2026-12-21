# References

> 状态：**41 条**（2026-12-14 补至 25 条；2026-12-17 外部评审后追加 [26]–[37]，同日 prevalence 核查后再补 [38]–[39]；2026-12-18 追加第二谱系数据集 [40]–[41]）。正文与 Declarations 实引 [1]–[41]，逐条落位见文末「引用位置」。
> 本轮新增 12 条：5 条数据来源（14–18）、2 条方法与软件（19–20）、5 条统计与边界（21–25）。
> 2026-12-17 prevalence 核查追加 2 条投影工具阈值先例：[38] scmap、[39] clustifyr。
>
> ✅ **核对状态（2026-12-14，逐条按 DOI 查 Crossref 官方元数据）**：25 条全部核对完毕。
> **改正 4 条**：第 3 条原写 *Comput Struct Biotechnol J* 17:1296–1306（错刊错页，DOI 指向另一篇论文），
> 实为 *Genome Biol* 2019;20:194；第 15 条原写 Nee K 2023 *Cell Rep* 42:112736（**DOI 指向一篇肾细胞癌
> 论文**），实为 Murrow LM 等 *Cell Syst* 2022;13:644–664.e8；第 18 条第一作者实为 Yan Y（Navin 为
> 通讯作者）、卷页 654:1088–1097；第 23 条出版年为 1994（非 1993）。另补第 9 条期号、第 10 条 e-page。
> ✅ **最后一项已闭合（2026-12-14）**：第 17 条原 *bioRxiv* 预印本
> （10.1101/2024.08.26.609563）经 Crossref `is-preprint-of` 关系确认已正式发表于
> *Cancer Cell* 2026;44(1):146–165.e14（DOI 10.1016/j.ccell.2025.12.003），已按期刊版替换。

## 主要文献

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

## 数据来源（6 个队列）

14. Wu SZ, Al-Eryani G, Roden DL, Junankar S, Harvey K, Andersson A, et al. A single-cell and spatially resolved atlas of human breast cancers. *Nat Genet*. 2021;53:1334–47. doi:10.1038/s41588-021-00911-1.（GSE176078）

15. Murrow LM, Weber RJ, Caruso JA, McGinnis CS, Phong K, Gascard P, et al. Mapping hormone-regulated cell–cell interaction networks in the human breast at single-cell resolution. *Cell Syst*. 2022;13:644–64.e8. doi:10.1016/j.cels.2022.06.005.（GSE198732）

16. Sikkema L, Ramírez-Suástegui C, Strobl DC, Gillett TE, Zappia L, Madissoon E, et al. An integrated cell atlas of the lung in health and disease. *Nat Med*. 2023;29:1563–77. doi:10.1038/s41591-023-02327-2.（肺，`01ff5cf0` 所在图谱）

17. Marteau V, Nemati N, Handler K, Raju D, Kirchmair A, Rieder D, et al. Single-cell integration and multi-modal profiling reveals phenotypes and spatial organization of neutrophils in colorectal cancer. *Cancer Cell*. 2026;44(1):146–65.e14. doi:10.1016/j.ccell.2025.12.003.（结肠，`05a8c945`； 原 *bioRxiv* 预印本 10.1101/2024.08.26.609563，正式版题名／载体已更新；Epub 2026-01-12）

18. Yan Y, Lin Y, Kumar T, Bai S, Thennavan A, Li J, et al. Ecotypes of triple-negative breast cancer in response to chemotherapy. *Nature*. 2026;654:1088–97. doi:10.1038/s41586-026-10469-9.（CZI/ARTEMIS TNBC101，101 例；Navin 为通讯作者）

## 方法与软件

19. Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. *Genome Biol*. 2018;19:15. doi:10.1186/s13059-017-1382-0.

20. Traag VA, Waltman L, van Eck NJ. From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep*. 2019;9:5233. doi:10.1038/s41598-019-41695-z.

## 统计学与边界

21. Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. *J R Stat Soc B*. 1995;57:289–300. doi:10.1111/j.2517-6161.1995.tb02031.x.

22. Wilson EB. Probable inference, the law of succession, and statistical inference. *J Am Stat Assoc*. 1927;22:209–12. doi:10.1080/01621459.1927.10502953.

23. Efron B, Tibshirani RJ. *An Introduction to the Bootstrap*. New York: Chapman and Hall/CRC; 1994. doi:10.1201/9780429246593.

24. Gloor GB, Macklaim JM, Pawlowsky-Glahn V, Egozcue JJ. Microbiome datasets are compositional: and this is not optional. *Front Microbiol*. 2017;8:2224. doi:10.3389/fmicb.2017.02224.

25. Lähnemann D, Köster J, Szczurek E, McCarthy DJ, Hicks SC, Robinson MD, et al. Eleven grand challenges in single-cell data science. *Genome Biol*. 2020;21:31. doi:10.1186/s13059-020-1926-6.

## 统计学方法与验证框架（2026-12-17 追加）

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

## 投影工具与相关系数阈值（2026-12-17 prevalence 核查后追加）

38. Kiselev VY, Yiu A, Hemberg M. scmap: projection of single-cell RNA-seq data across data sets. *Nat Methods*. 2018;15(5):359–62. doi:10.1038/nmeth.4644.

39. Fu R, Gillen AE, Sheridan RM, Tian C, Daya M, Hao Y, et al. clustifyr: an R package for automated single-cell RNA sequencing cluster classification. *F1000Res*. 2020;9:223. doi:10.12688/f1000research.22969.2.

## 第二谱系数据集（2026-12-18 追加）

40. Lake BB, Menon R, Winfree S, et al. An atlas of healthy and injured cell states and niches in the human kidney. *Nature*. 2023;619(7970):585–94. doi:10.1038/s41586-023-05769-3.

41. Yazar S, Alquicira-Hernandez J, Wing K, et al. Single-cell eQTL mapping identifies cell type–specific genetic control of autoimmune disease. *Science*. 2022;376(6589):eabf3041. doi:10.1126/science.abf3041.

---

## 引用位置（正文逐条落位）

| 编号 | 位置 | 用途 |
|---|---|---|
| 1 | §1 第 1 段 | marker 门控来源 |
| 2 | §1 第 1、2 段 | label transfer；细胞级不确定性 |
| 3 | §1 第 2 段 | 注释算法已有大量 benchmark |
| 4 | §1 第 1 段 | 注释作为结构性混杂 |
| 5 | §1 第 2 段 | 无标签时的置信度 |
| 6 | §1 第 2 段、§3.1 | 最近的同类工具，划界 |
| 7 | §1 第 2 段 | 自动注释方法综述 |
| 8 | §1 第 2 段 | 注释流程指南 |
| 9 | §1 第 2 段 | 跨组织标签协调 |
| 10 | §1 第 2 段 | 跨图谱标签统一 |
| 11 | §1 第 1 段末 | ambient 造成/掩盖细胞类型 |
| 12 | §1 第 1 段末 | ambient 的量化与去除 |
| 13 | §3.4 | 相对丰度不能当绝对丰度 |
| 14 | Methods 4.1 | GSE176078 |
| 15 | Methods 4.1 | GSE198732 |
| 16 | Methods 4.1 | 肺队列所在图谱 |
| 17 | Methods 4.1 | 结肠队列（正式期刊版） |
| 18 | Methods 4.1 | CZI TNBC101 |
| 19 | Methods 4.2、4.6 | scanpy |
| 20 | Methods 4.2 | Leiden |
| 21 | Methods 4.5 | 多重比较校正（Table S3 的 BH q） |
| 22 | Methods 4.5、Fig. 4e 图注 | Wilson 区间（仅用于独立模拟的零效应队列比例） |
| 23 | Methods 4.5 | 重抽样做法 |
| 24 | §3.4 | 组成数据的可解释性边界 |
| 25 | §3.4 | 单细胞的普遍挑战 |
| 26 | §2.5、Methods 4.5 | 伪重复（单元非独立） |
| 27 | §2.5、Methods 4.5 | 按队列聚类的 bootstrap |
| 28 | §2.5、Methods 4.5 | 层级/混合模型的适用边界（6 个 cluster 不足） |
| 29 | §2.5 | 单细胞数据的伪重复偏差 |
| 30 | §3.1 | 一致性≠相关（Bland–Altman） |
| 31 | §3.1 | 一致性相关系数 |
| 32 | §3.1 | 相关系数的恰当解读 |
| 33 | §3.4 | 标注噪声的事后校正（scReClassify） |
| 34 | §3.4 | 空间/单细胞整合与解卷积基准（外部验证方向） |
| 35 | §3.3 | 预测/诊断工具的偏倚风险评估（PROBAST） |
| 36 | §3.3 | 报告规范（TRIPOD+AI） |
| 37 | Methods 4.6、06_declarations | 生成式 AI 使用与署名政策（Nature 社论） |
| 38 | §1 第 4 段、§3.4、Methods 4.3 | 投影工具相似度阈值先例（scmap：0.7 簇级默认 / 0.5 细胞级，细胞级相似度） |
| 39 | §1 第 4 段、§3.4、Methods 4.3 | 投影工具相关阈值先例（clustifyr：最小相关阈值 0.4–0.5；另有相对规则） |
| 40 | Methods 4.7 | KPMP 肾 scRNA v1.5 数据集（第二谱系：肾上皮） |
| 41 | Methods 4.7 | OneK1K PBMC 数据集（第二谱系：T 细胞） |

---

## 核对记录（2026-12-14）

**方法**：对每条 DOI 直接查 `api.crossref.org/works/{doi}`，比对题名、作者、期刊、卷期、页、年；
Crossref 无条目时（如部分预印本、老书）另用 bibliographic 检索反查。

| 编号 | 核对方式 | 结果 |
|---|---|---|
| 1, 2, 4, 5, 6, 11, 12, 13 | 前轮已核 PubMed 题名页 | 一致 |
| 3 | Crossref + 书目检索反查 | **改正**（刊、卷、页全错） |
| 7, 8, 19, 20, 21, 22, 24, 25 | Crossref | 一致 |
| 9, 10 | Crossref | 一致，补期号与 e-page |
| 14, 16 | 前轮已核 PubMed 题名页 + Crossref 复核 | 一致 |
| 15 | Crossref + 书目检索反查 | **改正**（作者、期刊全错） |
| 17 | Crossref（预印本 + `is-preprint-of` 正式版） | **改为正式版**：*Cancer Cell* 44(1):146–165.e14，doi:10.1016/j.ccell.2025.12.003 |
| 18 | Crossref | 改正第一作者与卷页 |
| 23 | Crossref（book 类型） | 改正出版年 |

**一条方法论教训**：前一轮有两条是「按检索结果摘要的片段直接填」，结果一条张冠李戴（DOI 指向
另一篇论文）、一条错刊错页。**DOI 只能来自题名页或 Crossref 记录本身，不能从摘要片段反推**。
本轮改成「先搜到 DOI，再用 `api.crossref.org/works/{doi}` 取权威字段」，两条错误都是这样被查出来的。

## 复检记录（2026-12-17，外部评审后逐条按 Crossref 重核）

外部评审（DSH）指出 6 处元数据错误，逐条按 `api.crossref.org/works/{doi}` 复核，**全部属实并已改正**：

| 编号 | 原写法 | 改正后（Crossref） |
|---|---|---|
| 1 | 题名 "…single-cell and spatial transcriptomics datasets"；38:2624–30 | "…single-cell RNA-seq datasets"；38(9):2642–4 |
| 2 | 56:2876–87 | 56(12):2731–8 |
| 4 | 2026. doi:…（缺卷与文章号） | 2026;11(1):bpag069（OpenAlex 复核卷/文章号） |
| 5 | 23:3464–72 | 23:3270–80 |
| 6 | 2026. doi:…（缺卷与文章号） | 2026;27(5):bbag496 |
| 11 | 110:4043–56 | 110(24):4043–4056.e5 |

新增 [26]–[37] 均按 PubMed esummary / Crossref 核对题名、作者、刊、卷期页与年。**教训**：2026-12-14 记录中「25 条全部核对完毕」只验了 DOI 可解析与题名，**卷期页未逐条比对**，口径过宽，本表更正。

**2026-12-17 晚追加 [38]–[39]**：两条均按 PubMed esummary 核题名、作者、刊、卷期页与 DOI；clustifyr 数值原句逐字核自 PMC7383722 全文（`efetch`），scmap 的 0.7/0.5 默认值与 bioRxiv v3（doi:10.1101/150292）方法文字一致（出版版 Nature Methods 全文为订阅获取，未再次抓取）。

**2026-12-18 追加 [40]–[41]**（第二谱系数据集）：两条均按 `api.crossref.org/works/{doi}` 核对题名、刊、卷、期、页/文章号与年。[40] Lake 2023 *Nature* 619(7970):585–594；[41] Yazar 2022 *Science* 376(6589):eabf3041（Crossref 字段为 `article-number`）。

## 仍需做的事（不属于题录核对）

1. ~~**第 17 条**：结肠图谱对应 Marteau 2024 *bioRxiv*。若已正式发表须换期刊版；若未发表，正文要写明
   「预印本图谱」——这一条会影响审稿人对数据可靠性的判断，不能只在文献表里标注。~~
   **已于 2026-12-14 闭合**：确认正式发表，已换成 *Cancer Cell* 期刊版；正文无需补「预印本图谱」字样。
2. **第 4 条**现在正文只作弱化提及（不再直接归因）。若最终不引，须从表中删除并顺延编号。
3. 投稿系统通常自带 DOI 校验，**提交前再用它跑一遍**：本轮核对的是 Crossref 记录，与出版社最终
   排版页偶有卷页差异（尤其 e-page 与 article number）。
