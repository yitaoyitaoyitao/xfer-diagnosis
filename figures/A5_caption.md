# Figure 5 (A5)　Benchmark across 30 dataset-by-rule units

**File** `figures/A5_benchmark.png` (300 dpi) / `A5_benchmark.pdf`（fonttype 42）
**Script** `code/33_figA5.py`　**Sources** `results/a6/summary_pooled_plus.csv`、`results/a6/rho_endpoint_plus.csv`、
`results/coupling/reporting_standard/floor_gate_correct.csv`、`results/coupling/reporting_standard/corpus_cohort.csv`

---

## 图注（English，投稿用）

**Fig. 5　Rank correlation and annotation precision over 30 dataset-by-rule units.**
(**a**) Spearman rho (left half) and pooled precision (right half) for the same six datasets (rows) and
five gating rules (columns). Both halves share one colour scale so that a cell's colour can be compared
directly across the two halves; if rho could stand in for precision the two halves would match cell for
cell. Boxed cells are cases where the two disagree in opposite directions: pancreas with cluster-level
gating (rho 0.939 [F43], precision 0.135 [F42]), lung with the `COL1A1` threshold (rho 0.039 [F150],
precision 0.209 [F137]), and pancreas with the `PDGFRA` threshold (rho -0.231 [F54], precision 0.749
[F151]). Of the 30 units, 15 meet both criteria [F159], 5 pass the correlation threshold with precision below the
usable line [F160], 6 fail it with precision at or above that line [F161], and 4 meet neither [F162].
(**b**) Observed rho against the median number of target cells per donor, with the central interval that
a gate making **no classification error** would produce at the same donor and cell counts (vertical bars,
2,000 resamples per cohort); a horizontal bar marks the median of that interval. Cohorts with a small
median target-cell count (pancreas, lung) have intervals that straddle the conventional threshold, so at
those sample sizes a perfect gate fails as often as it passes. The two interval endpoints for the colon
and pancreatic cohorts are reported in Table 1 [F108] [F109].
(**c**) The same 30 units with rho against pooled precision, coloured by rule. The rank association
does not keep its sign across rules (-0.43 [F115] for cluster-level gating against +0.66 [F118] for the
`PDGFRA` threshold), which is why no single monotone summary is shown.

## 中文对照（内部核对用，不投）

**图 5　30 个「数据集×规则」单元上的秩相关与注释精度。**
（a）左半为 Spearman rho、右半为合并 precision，行是六个数据集、列是五条门控规则。两半共用一套
色标，因此可以逐格直接比色：若 rho 能代替 precision，两半应逐格同色。黑框是三处方向相反的反例——
胰腺簇级门控（rho 0.939 [F43] / 精度 0.135 [F42]）、肺 COL1A1 阈值（rho 0.039 [F150] /
精度 0.209 [F137]）、胰腺 PDGFRA 阈值（rho −0.231 [F54] / 精度 0.749 [F151]）。按 rho 的约定线与 precision 的可用线分四格：两边都达标 15 个 [F159]、rho 过线而精度不足
5 个 [F160]、rho 未过线而精度达标 6 个 [F161]、两边都不达标 4 个 [F162]。
（b）实测 rho 对每供者目标细胞数中位；竖条是**零错判门控**在同一供者数与细胞数下的中心区间
（每队列 2,000 次重抽），横杠是其中位。胰腺、肺这两个目标细胞数少的队列，区间横跨约定阈值——
在这些样本量下一个完美门控也会有一半机会不通过。结肠与胰腺两个区间的端点见表 1 [F108] [F109]。（c）同 30 单元，rho 对合并 precision，按规则
分色。秩关联随规则改变符号（簇级门控 −0.43 [F115] 对 PDGFRA 阈值 +0.66 [F118]），因此不给
出单一单调摘要。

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
