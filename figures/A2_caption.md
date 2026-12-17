# Figure 2 (A2)　Cohort-level and sample-level view of the same three cohorts

**File** `figures/A2_rho_precision.png` / `A2_rho_precision.pdf`（fonttype 42）
**Script** `code/32_figA2.py`
**Sources** `results/dilution/A2_points.csv`、`results/dilution/real_points.csv`、`results/dilution/dilution_curves.csv`

---

## 图注（English，投稿用）

**Fig. 2　Rank concordance stays high in three breast cohorts whose annotation precision differs.**
(**a**) Cohort-level Spearman rho (endpoint) against precision (TP/called) for three breast cohorts:
GSE176078 (n = 23, tumour; rho 0.935 [F01], precision 0.582 [F02]), GSE198732 (n = 26, normal; rho 0.899
[F04], precision 0.950 [F05]) and CZI/ARTEMIS (n = 29 donors; rho 0.929 [F52], precision 0.748 [F163]).
Filled symbols are medians over samples, hollow symbols pooled values. The lines are simulations of uniform
over-calling and uniform under-calling, from no error to near-complete failure (Methods 4.5), drawn in the
same plane; both stay
above the conventional pass line rho = 0.85 while crossing the precision line P = 0.60.
(**b**) Per-sample precision against the call ratio (called/author, log scale) for the same cohorts. The
dotted curve is the count-based upper bound precision = 1/ratio, and the vertical distance from a point to
that curve is the missed fraction. GSE176078 lies above parity, its errors are 99% [F152] false positives,
and 16 of its 26 sequenced samples [F155] fall below 0.6; the three samples below the 20-cell donor floor
(open symbols) are included here. GSE198732 lies below parity: recall 0.735 [F145],
with 88% [F153] of its errors being missed cells. The pooled values printed in this panel are computed on all
26 sequenced samples of GSE176078 (pooled precision 0.573 [F171]), before the donor-inclusion rule of Methods;
on the 23 retained donors the pooled precision is 0.628 [F47].

**Alt text:** Two-panel figure. (a) Cohort-level Spearman rho against precision for three breast cohorts, with simulated over-calling and under-calling curves staying above the rho 0.85 pass line while crossing the precision 0.60 line. (b) Per-sample precision against log-scale call ratio for the same cohorts, with the count-based upper bound precision = 1/ratio; GSE176078 sits above parity and GSE198732 below it.

## 中文对照（内部核对，不投）

**图 2　三个乳腺队列的注释精度不同，秩相关却同样偏高。**
（a）队列级：横轴为 precision（TP/called），纵轴为终点 Spearman rho。GSE176078（n=23，肿瘤）rho 0.935 [F01]、
precision 0.582 [F02]；GSE198732（n=26，正常）rho 0.899 [F04]、precision 0.950 [F05]；CZI/ARTEMIS（29 位供者）
rho 0.929 [F52]、precision 0.748 [F163]。实心为逐样本中位，空心为合并值。两条曲线是均匀过判与均匀漏检的模拟
（从零误差到接近完全失效，Methods 4.5），画在同一平面上：两者都位于约定通过线 rho = 0.85 之上，同时穿过精度线 P = 0.60。
（b）逐样本：横轴为调用比（called/author，对数轴），纵轴为 precision。点线是计数上界 precision = 1/ratio，
点到该曲线的竖直距离即漏检比例。GSE176078 位于 parity 之上，错误中 99% [F152] 为假阳，26 个测序样本 [F155]
中有 16 个低于 0.6。GSE198732 位于 parity 之下：recall 0.735 [F145]，错误中 88% [F153] 为漏检。
低于 20 细胞供者下限的 3 例在图中画成空心点，仍计入本面板。本面板标注的合并值基于 GSE176078 全部
26 个测序样本（合并 precision 0.573 [F171]），未应用 Methods 的供者纳入规则；23 位保留供者上的
合并 precision 为 0.628 [F47]。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a GSE176078 点 | `real_points.csv` · `rho_endpoint` / `precision_median` | F01、F02 |
| a GSE198732 点 | 同表 | F04、F05 |
| a CZI/ARTEMIS 点 | `A2_points.csv` · `precision_median`（合并口径另见 F51） | F52、F163、F164 |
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
   26 样本口径的 rho 0.867 [F170] 与合并 precision 0.573 [F171] 已冻结，正文 §2.3 引用。
2. **面板 a 空心点的数值未冻结**（CZI/ARTEMIS 的合并 precision 见 F51，其余两个空心点未单独登记）。
   图注只给中位值。
3. 模拟参数 k = 0.72（GSE176078 的隐含污染份额）出现在图 3 的图例中，未冻结，图注不引用。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 的实测点全部用实测 TP 计算，不用 a/called 上界（旧版曾把上界当 precision 画在同一横轴上）。
- 图上数值读自 `results/`，图注中的每个数值都带 `[Fn]`，未冻结的数值不进图注。
