# Figure 1 (A1)　Problem statement: one verdict, opposite failures

**File** `figures/A1_problem.png` (300 dpi) / `A1_problem.pdf`（fonttype 42）
**Script** `code/34_figA1.py`
**Sources** `results/dilution/real_points.csv`、`results/natural/176078_per_sample_precision.csv`、
`results/dilution/dilution_curves.csv`、`results/dilution/tp_noise_check.csv`

---

## 图注（English，投稿用）

**Fig. 1　A rank-correlation threshold passes two transfers that fail in opposite directions.**
(**a**) Two breast cohorts annotated with the same rule family and scored against the authors' labels:
GSE198732 (n = 26, normal) reports rho 0.899 [F04] with a call ratio of 0.78 [F06], GSE176078 (n = 23,
tumour) reports rho 0.935 [F01] with a ratio of 1.72 [F03]. Both clear the conventional threshold,
although 88% [F153] of the errors in the first cohort are missed cells and 99% [F152] of the errors in the
second are false positives; the two are distinguished by the call ratio, which needs no label beyond a reference
count.
(**b**) Per-sample precision in GSE176078, 26 samples, one marker panel and one threshold. The median is
0.568 [F154] and 16 of 26 samples fall below 0.6 [F155]; the most extreme sample called 924 cells
[F157] against 12 reference cells [F158]. Removing it moves the median only to 0.581 [F156], so the
over-calling is systematic rather than driven by one sample. Three samples have fewer than 20
author-annotated fibroblasts (open symbols) and fall below the donor floor used for cohort-level
statistics (Methods 4.1); they are included in the per-sample numbers above, whereas the 23 retained
donors give a median of 0.582 [F02] and pooled precision 0.628 [F47].
(**c**) Holding the contamination share constant across donors and increasing it over its full range:
precision falls to 0.512 [F12], tracking the analytic line 1/(1+k) point by point, while rho
obtained with binomial true positives stays at 0.980 [F14] even with no contamination and declines only
marginally thereafter. Rank survives; magnitude does not.
(**d**) The same simulation in the rho-precision plane: the entire slide happens at rho above the
threshold, so a value read off the horizontal axis cannot recover the vertical one.

**Alt text:** Four-panel figure. (a) Two breast cohorts from the same rule family are compared; both clear the 0.85 rank-correlation threshold, with call ratios of 0.78 and 1.72 separating a missed-cell error mode from a false-positive one. (b) Per-sample precision strip plot for 26 GSE176078 samples with the median line and the 0.6 precision line. (c) Uniform dilution curves in which precision falls along 1/(1+k) while rho stays near 0.98. (d) The same simulation points in the rho–precision plane, all above the threshold.

## 中文对照（内部核对，不投）

**图 1　一条秩相关阈值，放过两个方向相反的失败。**
（a）两个乳腺队列，同一规则族、同一套作者标签：GSE198732（n=26，正常）rho 0.899 [F04]、调用比
0.78 [F06]；GSE176078（n=23，肿瘤）rho 0.935 [F01]、调用比 1.72 [F03]。两者都过了约定阈值，
可前者的错误 88% [F153] 是漏检、后者 99% [F152] 是假阳；把它们分开的是调用比，而调用比除参考计数外不需要
任何标签。
（b）GSE176078 的逐样本精度（26 例，单 marker 面板、单阈值）。中位 0.568 [F154]，26 例里 16 例
低于 0.6 [F155]；最极端的一例判出 924 个 [F157] 而参考只有 12 个 [F158]。剔掉它中位只变到
0.581 [F156]——过判是系统性的，不是个别样本造成的。其中 3 例作者注释成纤维细胞少于 20 个
（空心点），低于队列级统计所用的供者下限（Methods 4.1）；它们计入上述逐样本数字，而 23 位
保留供者的中位为 0.582 [F02]、合并精度 0.628 [F47]。
（c）把污染份额在所有供者上按住、在其全长区间内加大：精度一路降到 0.512 [F12]，逐点贴着
解析线 1/(1+k)；而真阳数为二项抽样的 rho 即使零污染也只有 0.980 [F14]，此后仅微降。
排序被保住，量没有。
（d）同一批模拟点放回 rho–precision 平面：整段滑落都发生在阈值右侧，因此从横轴读出的数无法
还原纵轴的数。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 两个队列的 rho / ratio | `dilution/real_points.csv` · `rho_endpoint` / `ratio_median` | F01、F04、F03、F06 |
| a 误差构成占比 | `reporting_standard/error_composition.csv` · `fn_share` / `fp_share` | F152、F153 |
| b 逐样本精度 | `natural/176078_per_sample_precision.csv` · `frac_author_fibro` | 逐样本值未冻结（26 个数） |
| b 空心点（作者 CAF<20 的 3 例） | 同表 · `n_author_caf` | 逐样本值未冻结 |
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
4. **最极端一例的作者参考细胞数是 12（真阳），不是作者 CAF 总数 13**。四处文档曾混用这两个数，
   本图取 `n_author_caf`（真阳），与 `results/natural/README.md` 的口径提醒一致。

## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 用图内表格：两条 rho 差在千分位，散点会重叠，表格可同时给出 rho、ratio、误差构成三列，恰好对应这一格的三条信息。
- 图上无手写结果值，全部读自 `results/`；图注每个值都带 `[Fn]`，未冻结的不写。
