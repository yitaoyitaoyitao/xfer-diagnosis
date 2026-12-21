# Figure 3 (A2)　Cohort-level and sample-level view of the same three cohorts

**File** `figures/A2_rho_precision.png` / `A2_rho_precision.pdf`（fonttype 42）
**Script** `code/32_figA2.py`
**Sources** `results/dilution/A2_points.csv`、`results/dilution/real_points.csv`、`results/dilution/dilution_curves.csv`

---

## 图注（English，投稿用）

**Fig. 3　Rank concordance stays high in three breast cohorts whose annotation precision differs.** (**a**) Cohort-level Spearman rho (SFRP4 endpoint; Methods 4.3) against precision for GSE176078, GSE198732 and CZI_TNBC101 (filled symbols, donor medians; hollow, pooled values). For GSE176078 the median (0.582 [F02]) lies below the 0.60 [F253] precision line and the pooled value (0.628 [F47]) above it. Lines show simulations of uniform over-calling and under-calling (Methods 4.5); both stay above the 0.85 [F252] rho line. (**b**) Per-sample precision against the call ratio (called/author, log scale); the dotted curve is the count-based upper bound precision = 1/ratio. GSE176078 lies above parity (99% [F152] of errors false positives); GSE198732 lies below parity (recall 0.735 [F145]; 88% [F153] of errors missed cells). Open symbols mark samples below the 20-cell donor floor.

**Alt text:** Two-panel figure. (a) Cohort-level rho against precision for three breast cohorts (filled symbols, donor medians; hollow, pooled values) with simulated uniform over-calling and under-calling curves, both above the 0.85 [F252] rho line; the 0.60 [F253] precision line separates GSE176078 (median 0.582 [F02], pooled 0.628 [F47]) from the others. (b) Per-sample precision against the call ratio (called/author, log scale) with the count-based upper bound precision = 1/ratio; GSE176078 (all 26 sequenced samples are drawn, those below the 20-cell donor floor as open symbols) lies above parity with 99% [F152] of errors false positives, GSE198732 lies below parity (88% [F153] of errors missed cells), and CZI_TNBC101 is shown for reference.

## 中文对照（内部核对，不投）

**图 3　三个注释精度不同的乳腺队列中秩相关仍高。**（a）三乳腺队列的队列级 Spearman rho（SFRP4 终点；Methods 4.3）对精度（实心为供者中位，空心为合并值）；GSE176078 的供者中位 0.582 [F02] 低于 0.60 [F253] 线、合并值 0.628 [F47] 高于该线；曲线为均匀过判/漏检模拟（Methods 4.5），均在 0.85 [F252] rho 线上方。（b）逐样本精度对调用比（called/author，对数轴）；点线为仅用计数的上界 precision = 1/ratio；GSE176078 在 parity 上方（错误 99% [F152] 为假阳），GSE198732 在 parity 下方（召回 0.735 [F145]，错误 88% [F153] 为漏检）；空心点为低于 20 细胞供者门槛的样本。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a GSE176078 点 | `real_points.csv` · `rho_endpoint` / `precision_median` | F01、F02 |
| a GSE198732 点 | 同表 | F04、F05 |
| a CZI_TNBC101 点 | `A2_points.csv` · `precision_median`（合并口径另见 F51） | F52、F163、F164 |
| a 模拟曲线 | `dilution_curves.csv`（model=over / under） | 曲线端点 F10–F13 |
| a 两条参考线 | 定义值（rho = 0.85、P = 0.60） | — |
| b 176078 假阳占比 | `reporting_standard/error_composition.csv` · `fp_share` | F152 |
| b 198732 漏检占比与 recall | 同表 · `fn_share`；`real_points.csv` · `recall_median` | F153、F145 |
| b 176078 低于 0.6 的样本数 | `reporting_standard/sample_precision_summary.csv` | F155 |
| b 176078 的 23 位供者合并 precision | `a6/summary_pooled_plus.csv` | F47 |
| b 上界曲线 | 公式 1/ratio，非拟合 | — |

## 已知缺口

1. **面板 b 的标注口径与正文不同**：图中写的是全部 26 个测序样本的合并 precision（0.573 [F171]）、recall，以及 precision 低于
   parity 的样本数（3 例未达 20 细胞下限的画成空心点）；正文与 Methods 报的是 23 位保留供者。图注已写明这一区别。
   26 样本口径的 rho 0.867 [F170] 与合并 precision 0.573 [F171] 已冻结，正文 §2.4 引用。
2. **面板 a 空心点的数值未冻结**（CZI_TNBC101 的合并 precision 见 F51，其余两个空心点未单独登记）。
   图注只给中位值。
3. 模拟参数 k = 0.72（GSE176078 的隐含污染份额）出现在图 4 的图例中，未冻结，图注不引用。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 的实测点全部用实测 TP 计算，不用 a/called 上界（旧版曾把上界当 precision 画在同一横轴上）。
- 图上数值读自 `results/`，图注中的每个数值都带 `[Fn]`，未冻结的数值不进图注。
