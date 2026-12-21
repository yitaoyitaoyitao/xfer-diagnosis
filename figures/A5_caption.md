# Figure 1 (A5)　Benchmark across 30 dataset-by-rule units

**File** `figures/A5_benchmark.png` (300 dpi) / `A5_benchmark.pdf`（fonttype 42）
**Script** `code/33_figA5.py`　**Sources** `results/a6/summary_pooled_plus.csv`、`results/a6/rho_endpoint_plus.csv`、
`results/coupling/reporting_standard/floor_gate_correct.csv`、`results/coupling/reporting_standard/corpus_cohort.csv`

---

## 图注（English，投稿用）

**Fig. 1　Rank correlation and annotation precision across 30 [F255] dataset-by-rule units.** (**a**) Spearman rho (left) and pooled precision (right) for six datasets (rows) and five gating rules (columns; `ruleA`–`ruleE`, Methods 4.2); both halves share one colour scale. Boxed cells mark pancreas cluster-level score rule (rho 0.939 [F43], precision 0.135 [F42]), lung `COL1A1` rule (rho 0.039 [F150], precision 0.209 [F137]) and pancreas `PDGFRA` rule (rho −0.231 [F54], precision 0.749 [F151]). (**b**) Observed endpoint rho against median target cells per donor, with the finite-cell endpoint-sampling reference at the same donor and cell counts (vertical bars, 2.5th–97.5th percentile; horizontal bar, median; 2,000 draws per cohort). The reference is a sampling distribution, not an error-free gate. (**c**) rho against pooled precision, coloured by rule; dashed lines mark rho 0.85 [F252] and pooled precision 0.60 [F253]. The rank association does not keep its sign across rules (−0.43 [F115] for the cluster-level score rule against +0.66 [F118] for the `PDGFRA` rule).

**Alt text:** Three-panel figure. (a) Paired heatmaps of rho and pooled precision for six datasets by five gating rules. (b) Observed rho against median target cells per donor with finite-cell endpoint-sampling intervals. (c) Rho against pooled precision coloured by rule, with lines at 0.85 [F252] and 0.60 [F253].

## 中文对照（内部核对用，不投）

**图 1　30 [F255] 个数据集×规则单元上的秩相关与注释精度。**（a）六个数据集（行）×五条门控规则（列；`ruleA`–`ruleE`，Methods 4.2）的 Spearman rho（左）与合并精度（右），两半共用色标；方框标出胰腺簇级规则（rho 0.939 [F43]、精度 0.135 [F42]）、肺 `COL1A1`（0.039 [F150]、0.209 [F137]）与胰腺 `PDGFRA`（−0.231 [F54]、0.749 [F151]）。（b）观测终点 rho 对每供者目标细胞中位数，叠加同供者/同细胞数的有限细胞端点抽样参考（竖棒 2.5–97.5 百分位，横棒中位，每队列 2,000 次抽样）；该参考是抽样分布，不是零错判门控。（c）rho 对合并精度，按规则着色；虚线为 rho 0.85 [F252] 与合并精度 0.60 [F253]。秩关联随规则变号（簇级规则 −0.43 [F115]，`PDGFRA` +0.66 [F118]）。

---

## 图上每个数字的出处（自查用）

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 左半 30 格 rho | `a6/rho_endpoint_plus.csv` · `rho` | F41、F43、F46、F48、F50、F52、F54、F143 等 |
| a 右半 30 格 precision | `a6/summary_pooled_plus.csv` · `precision_pooled` | F40、F42、F45、F47、F49、F51、F99、F135、F137 等 |
| a 三处黑框 | 同上两列 | 同上 |
| a 四象限计数 | `reporting_standard/quadrants.csv` | F159–F162 |
| b 竖条区间（5 队列 × 1–5 规则） | `floor_gate_correct.csv` · `ceil_lo`/`ceil_hi`/`ceil_med` | F108–F110、F144 |
| b 横轴 | `corpus_cohort.csv` · `target_cells_median` | F121–F123 |
| c 全部点 | 同 a | 同 a |
| c Pearson 与 Spearman | 由两列现算 | F103、F114 |

## 已知缺口

1. ~~四象限计数尚未进断言~~ **已解决**：`quadrants.csv` + F159–F162（本轮补）。
2. **图内保留两位小数，图注写三位**（例如格内两位、图注 0.135 [F42]）。这是有意的：
   格内空间只够两位，校验靠图注的编号。图与正文数字由此同源，不会出现两套值。
3. **b 面板的竖条在 5 个规则之间是同一构造**，差别只来自各自队列的细胞数；`ruleA` 用深蓝加粗
   只是为了提示「这是全文基线规则」，不代表别的规则用了不同算法。

## 样式约定（与 A2/A3/A4 一致）

- 负号 ASCII，`axes.unicode_minus=False`（远端字体缺 unicode minus）
- PDF `fonttype 42`
- 两张热图**共用**色带与 vmin/vmax——否则「颜色对不上」这句话本身不成立，这是本图唯一的实质设计约束
- 所有数值读自 `results/`，脚本不手写任何结果数字（除轴标签与图例文字）
