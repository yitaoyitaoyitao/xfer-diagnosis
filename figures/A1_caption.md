# Figure 2 (A1)　Problem statement: one verdict, opposite failures

**File** `figures/A1_problem.png` (300 dpi) / `A1_problem.pdf`（fonttype 42）
**Script** `code/34_figA1.py`
**Sources** `results/dilution/real_points.csv`、`results/natural/176078_per_sample_precision.csv`、
`results/dilution/dilution_curves.csv`、`results/dilution/tp_noise_check.csv`

---

## 图注（English，投稿用）

**Fig. 2　A rank-correlation threshold passes two breast cohorts whose donor-median precision or recall fails in opposite directions.** (**a**) GSE198732 (n = 26, normal; rho 0.899 [F04]) and GSE176078 (n = 23, tumour; rho 0.935 [F01]) both clear the 0.85 [F252] working line, but their median per-donor call ratios are 0.78 [F06] (missed cells, 88% [F153] of errors) and 1.72 [F03] (false positives, 99% [F152] of errors). GSE198732 fails on recall; GSE176078 fails the 0.60 [F253] precision line at the donor median (0.582 [F02]) but not on pooled precision (0.628 [F47]). (**b**) Per-sample precision in GSE176078, 26 sequenced samples (one per donor); median 0.568 [F154]. Open symbols mark the three samples below the 20-cell donor floor (Methods 4.1). (**c**) Simulating uniform over-calling with the contamination share held fixed across donors: precision follows 1/(1+k) to 0.512 [F12], while rho with binomial true positives stays at 0.980 [F14]. (**d**) The same simulation in the rho–precision plane; all points lie above the rho threshold.

**Alt text:** Four-panel figure. (a) Two breast cohorts that both clear the 0.85 [F252] line despite opposite error modes, separated by median call ratio. (b) Per-sample precision in GSE176078 with median and donor floor. (c) Uniform-dilution simulation in which precision falls while rho remains high. (d) The same points in the rho–precision plane above the threshold.

## 中文对照（内部核对，不投）

**图 2　秩相关阈值通过两个供者中位精度或召回反向失败的双乳腺队列。**（a）GSE198732（n=26，正常；rho 0.899 [F04]）与 GSE176078（n=23，肿瘤；rho 0.935 [F01]）均过 0.85 [F252] 工作线，但每供者中位调用比分别为 0.78 [F06]（漏检，占错误 88% [F153]）与 1.72 [F03]（假阳，占错误 99% [F152]）；GSE198732 失败于召回，GSE176078 在供者中位精度跌破 0.60 [F253] 线（0.582 [F02]）但合并精度未破（0.628 [F47]）。（b）GSE176078 26 个测序样本的逐样本精度（每供者一个点；中位 0.568 [F154]）；空心点为低于 20 细胞供者门槛的三个样本（Methods 4.1）。（c）污染份额恒定并全范围提高的均匀过判：精度沿 1/(1+k) 降至 0.512 [F12]，而含二项真阳抽样的 rho 仍为 0.980 [F14]。（d）同一模拟在 rho–精度平面；全部点在 rho 线上方。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 两个队列的 rho / ratio | `dilution/real_points.csv` · `rho_endpoint` / `ratio_median` | F01、F04、F03、F06 |
| a 误差构成占比 | `reporting_standard/error_composition.csv` · `fn_share` / `fp_share` | F152、F153 |
| b 逐样本精度 | `natural/176078_per_sample_precision.csv` · `frac_author_fibro` | 逐样本值未冻结（26 个数） |
| b 空心点（作者 CAF<20 的 3 例） | `dilution/sim_input_all26.csv` · `a`（作者注释参考细胞） | 逐样本值未冻结 |
| b 23 位保留供者的中位 / 合并精度 | `dilution/real_points.csv` · `precision_median`；`a6/summary_pooled_plus.csv` · `precision_pooled` | F02、F47 |
| b 中位与低于 0.6 的例数 | `reporting_standard/sample_precision_summary.csv` | F154、F155、F156 |
| b 极端例 924 / 12 | 同表 | F157、F158 |
| c rho 与 precision 曲线 | `dilution/dilution_curves.csv`（model=over）| F10–F13 |
| c 含噪 rho 曲线 | `dilution/tp_noise_check.csv`（model=over_noise）| F14 |
| c 1/(1+k) 解析线 | 公式，非拟合 | — |
| d 同 c | 同 c | 同 c |

## 已知缺口

1. **已解决（本轮补）**：误差构成占比、逐样本精度中位、低于 0.6 的例数、极端例的调用与参考、
   剔除后中位，均已落表并补断言（F152–F158）。
2. **逐样本 26 个值本身仍未进断言**：它们在 `results/natural/` 的上游副本里，按「只冻结汇总」
   处理。若审稿要求逐点可核，附材给该表即可。
3. **c 面板两条 rho 曲线的口径要写清**：`dilution_curves.csv`（解析包络）在 k=0.95 处给 0.995 [F11]，
   `tp_noise_check.csv`（真阳数为二项）在零污染处给出对应的含噪地板 [F14]。图注与正文一律引含噪版本并写明
   口径；若混用，图上的 rho 曲线会看起来近乎水平，读者会误以为它对污染完全无反应——
   实测含噪版本从零污染的地板开始，此后仍有可测的下降 [F14]。
4. **已更正（v9 及补修）**：最极端一例（GSM5354533）的作者注释参考细胞为 13 个，它判出 924 个、其中真阳 12 个
   （`results/dilution/sim_input_all26.csv` 的 `a`=13、`tp`=12；图注引 F158=13 与 F522=12）。
   `results/natural/176078_per_sample_precision.csv` 的原 `n_author_caf` 列实存真阳数（12），已改名为
   `n_tp`（值不变）；作者注释参考细胞数从 `dilution/sim_input_all26.csv` 的 `a` 读取，
   `sample_precision_summary.csv` 的 `worst_reference` 同步改为 13（F523）。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 用图内表格：两条 rho 差在千分位，散点会重叠，表格可同时给出 rho、ratio、误差构成三列，恰好对应这一格的三条信息。
- 图上无手写结果值，全部读自 `results/`；图注每个值都带 `[Fn]`，未冻结的不写。
