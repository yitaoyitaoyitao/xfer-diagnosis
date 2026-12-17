# Figure 6 (A6)　Decision flow: cheap disqualifiers, no cheap certificate

**File** `figures/A6_workflow.png` (300 dpi) / `A6_workflow.pdf`（fonttype 42）
**Script** `code/35_figA6.py`
**Sources** `results/dilution/real_points.csv`、`results/coupling/r2_calib/r2_operational.csv`、
`A_REPORTING_STANDARD.md` §2–§4（D1–D4 与 B1/B2/B3′ 的定义）

---

## 图注（English，投稿用）

**Fig. 6　A decision flow for reporting a transfer without labels, and why it can only exclude.**
(**a**) The four branches are chosen by what is available besides the called cells. With per-cell labels
(D1) precision and recall are reported directly and the standard serves only as a consistency check. With
reference counts but no labels (D2) one reports the donor count and the median target cells per donor
(R0), the call ratio per donor (R1) and, where possible, the endpoint displacement (R3); a ratio outside
the two-sided sentinel, or an off-target purity above the single calibrated cutoff of 0.15 [F250],
disqualifies the transfer, and everything else is reported as not excluded. With an expression matrix
only (D3) the off-target purity is the only available quantity: a reading at or above 0.5 [F251]
disqualifies, a reading between 0.15 [F250] and 0.5 [F251] cannot be decided without local
calibration, and a reading below 0.15 [F250] constitutes no evidence unless the marker panel covers the
locally dominant off-target lineage. The D2 cutoff and the three D3 levels are defined in Methods 4.3.
When none of the three is available (D4) the comparison is not identifiable, and that sentence must be
written rather than replaced by a correlation or a p-value.
(**b**) Which of the two count-based bounds is informative depends on the sign of the call ratio: above
parity the precision bound 1/ratio is the binding one, below parity the recall bound ratio is. The two
measured cohorts sit on opposite sides (GSE198732 ratio 0.78 [F06], GSE176078 ratio 1.72 [F03]) and are
therefore constrained by different bounds, which is why a single accuracy number cannot describe both.
(**c**) Cost of the third bound as its threshold moves (132 donor-by-rule combinations: 27 donors x 5 rules, minus 3 donors without ruleB, KNUH12, HPAP036, HPAP040). At the threshold in use the two costs are balanced; relaxing the threshold lowers the false-cancellation
cost but raises the missed-failure cost, and the literal single-marker definition would discard more than
half of the adequate units. The operating points are tabulated in Additional file 4 (Table S7).

**Alt text:** Three-panel figure. (a) Four-branch decision flow (D1–D4) for reporting a transfer without labels; D2 uses a single off-target purity cutoff of 0.15 and D3 uses three levels (0.5, 0.15–0.5, below 0.15). (b) Which count-based bound is informative depends on the sign of the call ratio, shown for GSE198732 (ratio 0.78) and GSE176078 (ratio 1.72). (c) Cost curves of the third bound as its threshold moves across 132 donor-by-rule combinations.

## 中文对照（内部核对，不投）

**图 6　无标签情形下报告一次迁移的决策流程，以及为什么它只能排除。**
（a）按「除被判出细胞之外还有什么」分四支。有逐细胞标签（D1）时直接报 precision 与 recall，
本标准只作一致性核对。只有参考计数、没有标签（D2）时，报供者数与每供者目标细胞中位（R0）、
逐供者调用比（R1），可行时再报端点位移（R3）；调用比落在双侧哨兵之外、或非目标纯度高于单一标定阈值
0.15 [F250]，即判不可用。落在哨兵内的读数一律报「未被排除」，不报「已验证」：哨兵只给必要条件，
充分条件需要外部真值；当地没有真值时，本标准到此为止。只有表达矩阵（D3）时，非目标纯度是唯一可得的量：
读数达到 0.5 [F251] 即判不合格，0.15 [F250] 至 0.5 [F251] 之间不能就地定性、需本地标定，
低于 0.15 [F250] 不构成证据——除非 marker 面板覆盖了本地主导的非目标谱系。D2 的单一阈值与 D3 的三个
电平见 Methods 4.3。三者都没有（D4）时，端点比较不可识别，这句话必须写出来，不能用一个相关系数或 p 值替代。
（b）两条计数界哪一条有效，取决于调用比在 1 的哪一侧：过判时紧的是 precision ≤ 1/ratio，
漏检时紧的是 recall ≤ ratio。实测两队列分居两侧（GSE198732 ratio 0.78 [F06]、GSE176078
ratio 1.72 [F03]），因此受不同界的约束——这正是单一准确率数字无法同时描述两者的原因。
（c）第三条界的代价随阈值变化（132 个供者×规则组合 = 27 供者 × 5 规则 − 3 个缺 ruleB 的供者 KNUH12、HPAP036、HPAP040）。在实际采用的阈值上两种代价大致相当；放宽阈值会降低
假性取消、同时抬高漏掉的失败；而按单 marker 的字面定义，会打掉一半以上合格的单元。
具体工作点在 Additional file 4（Table S7）里。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| b 两队列的 ratio | `dilution/real_points.csv` · `ratio_median` | F06、F03 |
| b 两条界的曲线 | 公式 `1/ratio`、`ratio`，非拟合 | — |
| b 两个实心点 | 同表 `precision_pooled`（**注意：纵轴刻度是上界，点是实测 precision，二者不同义**） | F02-adjacent、F05-adjacent |
| c 四条操作曲线 | `r2_calib/r2_operational.csv` · `pass_bad_frac` / `flag_good_frac` | 未冻结，见缺口 1 |
| c 阈值竖线 | `A_REPORTING_STANDARD.md` §3 | 定义值（见 F148） |
| a 各分支的阈值 | 同上 | 定义值 |
| a D3 的 0.5 与 18/18 | `r2_calib/r2_donors.csv` · `purInd ≥ 0.5` 的 18 个组合 | 已核（脚本自检） |

## 已知缺口

1. **c 面板的操作曲线未进断言**（18 行 × 4 列）。正文若要引用具体的过关率与假性取消率，
   需在 `a_text_support.py` 落表并补断言。目前它们只出现在 `A_R2_CALIBRATION.md` 的表里。
2. **b 面板的纵轴与点不同义**：曲线是「上界」，实心点是「实测 precision」。这是有意的——
   想让人看到点落在界下方多少——但**图注必须写明**，否则会被读成「实测值就是界」。
3. **18/18 的口径已核对**：`r2_donors.csv`（132 行）里 `purInd ≥ 0.5` 恰有 18 个组合，
   其中 precision < 0.5 的也是 18 个（2026-12-15 复算）。此前 `A_REPORTING_STANDARD.md` 写的是
   「132 个组合中 18 个」，与本口径一致。**132 vs 126 已闭合**：旧中间产物 `compress_donors.csv`
   （126 行）已废弃并删除；现行唯一口径是 `r2_donors.csv` 的 132 个组合（27 供者 × 5 规则 = 135 满格，
   缺 3 个 ruleB：KNUH12、HPAP036、HPAP040），全部 132 行三口径与 precision 完整无缺。
## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 用「问题 → 三问 → 三支结果 → 兜底 → 唯一结论」的纵向结构；右侧两条注记解释 rho 的位置与三界。
- 图上不写结果值；坐标与分支阈值读自 `A_REPORTING_STANDARD.md` 的定义，实测点读自 `results/`。
