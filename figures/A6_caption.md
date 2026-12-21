# Figure 6 (A6)　Decision flow: cheap flags for further checks, no cheap certificate

**File** `figures/A6_workflow.png` (300 dpi) / `A6_workflow.pdf`（fonttype 42）
**Script** `code/35_figA6.py`
**Sources** `results/dilution/real_points.csv`、`results/coupling/r2_calib/r2_operational.csv`、
`A_REPORTING_STANDARD.md` §2–§4（D1–D4 与 B1/B2/B3′/B4 的定义）

---

## 图注（English，投稿用）

**Fig. 6　Reporting checklist for an annotated compartment with provisional cutoffs.** (**a**) Four branches determined by available data. D1 (per-cell reference labels): report precision, recall and displacement directly. D2 (reference counts only): report R0 (donor count, target cells, total cells N_i, called and reference counts), R1 (call ratio) and, with a disjoint marker panel, R2 (off-target fraction); ratios outside the two-sided sentinel or R2 at or above 0.15 [F250] flag for further checks, and N_i gives the inclusion–exclusion lower bound TP_i ≥ max(0, called_i + author_i − N_i). D3 (expression matrix only): only R2 is available; readings at or above 0.5 [F251] flag, between 0.15 [F250] and 0.5 [F251] require local calibration, and below 0.15 [F250] are not evidence unless the panel covers the locally dominant off-target lineage. D4 (none): not identifiable. All cutoffs are provisional (Methods 4.3). (**b**) Binding count-based bound: precision ≤ 1/ratio above parity, recall ≤ ratio below parity; points are GSE176078 and GSE198732. (**c**) Two-way cost of R2 over eight thresholds in 132 [F247] donor-by-rule calibration combinations; solid, passing units with precision below 0.5; dashed, flagged units with precision at or above 0.5; vertical lines at 0.15 [F250] and 0.5 [F251].

**Alt text:** Three-panel figure. (a) Four-branch checklist (D1–D4) with provisional cutoffs: D1 has per-cell labels; D2 reports R0, R1 and R2 with an inclusion-exclusion lower bound using total cells N_i; D3 has only R2 at three levels; D4 is not identifiable. (b) Count-based precision or recall bound depending on call ratio, with GSE176078 and GSE198732. (c) Cost curves of the R2 diagnostic over the calibration set.

## 中文对照（内部核对，不投）

**图 6　带暂定阈值的注释区室报告检查清单。**（a）按可得数据分四支：D1 有逐细胞参考标签，直接报告精度、召回与位移；D2 只有参考计数，报告 R0（供者数、目标细胞数、总细胞 N_i、判出与参考计数）、R1（调用比）及有独立 marker 面板时的 R2（非目标占比）；比值落于双侧哨兵外或 R2 达到或高于 0.15 [F250] 标记待核查，N_i 给出容斥下界 TP_i ≥ max(0, called_i + author_i − N_i)。D3 只有表达矩阵，仅 R2 可得：达到或高于 0.5 [F251] 标记，介于 0.15 [F250] 与 0.5 [F251] 需本地标定，低于 0.15 [F250] 不构成证据（除非面板覆盖本地主导非目标谱系）。D4 三者皆无则不可识别。全部阈值为暂定值（Methods 4.3）。（b）有效计数界取决于调用比：高于 parity 为 precision ≤ 1/ratio，低于 parity 为 recall ≤ ratio；点为 GSE176078 与 GSE198732。（c）R2 诊断在 132 [F247] 个供者×规则标定组合上随八个阈值变化的两向代价：实线为过关单元中精度低于 0.5 的比例，虚线为被标记单元中精度达到或高于 0.5 的比例；竖线为 0.15 [F250] 与 0.5 [F251]。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| b 两条界的曲线 | 公式 `1/ratio`、`ratio`，非拟合 | — |
| b 两个实心点的横坐标 | `a6/summary_pooled_plus.csv` ruleA · `ratio_pooled`（合并调用比，与曲线同口径） | F576、F577 |
| b 两个实心点的纵坐标 | 同表 · `precision_pooled`（GSE176078）与 `recall_pooled`（GSE198732），即该侧受约束量的合并值 | F47、F245 |
| b 两队列的 median ratio | 仍用于 §2.1 与 Fig. 2 图注，**不在本图** | F06、F03 |
| c 四条操作曲线 | `r2_calib/r2_operational.csv` · `pass_bad_frac` / `flag_good_frac` | 未冻结，见缺口 1 |
| c 阈值竖线 | `A_REPORTING_STANDARD.md` §3 | 定义值（见 F148） |
| a 各分支的阈值 | 同上 | 定义值 |
| a 右下注记的容斥下界 | 公式 `TP_i >= max(0, called_i + author_i - N_i)`（§2.3；a17） | 非数字，定义式 |
| a D3 的 0.5 与 18/18 | `r2_calib/r2_donors.csv` · `purInd ≥ 0.5` 的 18 个组合 | 已核（脚本自检） |

## 已知缺口

1. **c 面板的操作曲线未进断言**（18 行 × 4 列）。正文若要引用具体的过关率与假性取消率，
   需在 `a_text_support.py` 落表并补断言。目前它们只出现在 `A_R2_CALIBRATION.md` 的表里。
2. **b 面板的曲线与点同口径（合并计数）**：曲线是精确上界，实心点是该侧受约束量的合并值
   （ratio>1 取合并 precision、ratio<1 取合并 recall），两点均落在各自界内，满足 §2.3 的不等式。
   v15 之前误以 median ratio 配 pooled precision（GSE176078 与 GSE198732 两点都像在界上方），
   2026-12-20 已改由 F576–F577 固定合并调用比并重绘；median ratio 仍用于 §2.1 与 Fig. 2 图注。
3. **18/18 的口径已核对**：`r2_donors.csv`（132 行）里 `purInd ≥ 0.5` 恰有 18 个组合，
   其中 precision < 0.5 的也是 18 个（2026-12-15 复算）。此前 `A_REPORTING_STANDARD.md` 写的是
   「132 个组合中 18 个」，与本口径一致。**132 vs 126 已闭合**：旧中间产物 `compress_donors.csv`
   （126 行）已废弃并删除；现行唯一口径是 `r2_donors.csv` 的 132 个组合（27 供者 × 5 规则 = 135 满格，
   缺 3 个 ruleB：KNUH12、HPAP036、HPAP040），全部 132 行三口径与 precision 完整无缺。
## 样式约定

- 负号用 ASCII，`axes.unicode_minus=False`；PDF fonttype 42。
- 面板 a 用「问题 → 三问 → 三支结果 → 兜底 → 唯一结论」的纵向结构；右侧两条注记解释 rho 的位置、两条计数界与 R2 诊断。
- 图上不写结果值；坐标与分支阈值读自 `A_REPORTING_STANDARD.md` 的定义，实测点读自 `results/`。
