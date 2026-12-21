# Figure 7 (A7)　Second lineage (non-CAF): two rho definitions on kidney epithelium and PBMC T cells

**File** `figures/A7_second_lineage.png` (300 dpi) / `A7_second_lineage.pdf`（fonttype 42）
**Script** `code/36_figA7.py`
**Sources** `results/lineage2/summary_lineage2_units.csv`（10 单元）、
`results/lineage2/decision_lineage2_counts.csv`（6 行决策四格）
**Pre-registration** `LINEAGE2_PANEL_FREEZE.md`、`configs/lineage2_panels_frozen.json`

---

## 图注（English，投稿用）

**Fig. 7　Two non-CAF target lineages: endpoint and compartment-share rho in kidney epithelium and PBMC T cells.** (**a**) Ten dataset-by-rule units (two datasets × five rules); filled symbols, endpoint rho (kidney LRP2, T-cell IL7R); open symbols of the same shape, compartment-share rho of the same unit at the same pooled precision. Blue: KPMP kidney epithelial target (73 retained donors); orange: OneK1K PBMC T-cell target (975 retained donors). Shapes give rules A–E (Methods 4.2; single-marker D is EPCAM or CD3D, E is KRT8 or CD3E). Dashed lines mark rho 0.85 [F252] and pooled precision 0.60 [F253]. Endpoint rho reaches the line in 7 [F478] units and compartment-share rho in 1 [F481]. (**b**) Decision table at these lines: green, both met; red, below the rho line with precision at or above the line; left bar, endpoint rho; right hatched bar, compartment-share rho. In kidney ruleC, 13 [F428] of 73 donors had no called cell and enter the compartment-share rho at zero; in PBMC ruleB, 1 [F455] of 975 donors is in the same position. No unit has pooled precision below the line.

**Alt text:** Two-panel figure. (a) Endpoint rho (filled) and compartment-share rho (open) for ten units in kidney epithelium and PBMC T cells, with lines at rho 0.85 [F252] and precision 0.60 [F253]. (b) Stacked bars of decisions under both rho definitions; no unit lies below the precision line.

## 中文对照（内部核对，不投）

**图 7　两个非 CAF 目标谱系：肾上皮与 PBMC T 细胞的终点与区室占比 rho。**（a）10 个数据集×规则单元（2 数据集×5 规则）；实心为终点 rho（肾 LRP2、T 细胞 IL7R），同形状空心为同单元的区室占比 rho（同合并精度）；蓝为 KPMP 肾上皮（保留 73 供者），橙为 OneK1K PBMC T 细胞（保留 975 供者）；形状为规则 A–E（Methods 4.2；单标记 D 为 EPCAM 或 CD3D，E 为 KRT8 或 CD3E）；虚线为 rho 0.85 [F252] 与合并精度 0.60 [F253]；终点 rho 在 7 [F478] 个单元过线、区室占比 rho 在 1 [F481] 个单元过线。（b）上述阈值下的判定表：绿为两线均过，红为低于 rho 线而精度在线或线上；左柱终点 rho，右柱斜线区室占比 rho；肾 ruleC 13 [F428]/73 供者零调用、PBMC ruleB 1 [F455]/975 供者零调用，均以占比零进入区室占比 rho；无任何单元合并精度低于精度线。

---

## 图上每个数字的出处

| 图上元素 | 来源 | 断言 |
|---|---|---|
| a 两条阈值线 0.85 [F252] / 0.60 [F253] | `summary_lineage2_units.csv` 的 `pass_rho_endpoint` / `pass_rho_comp` / `pass_precision` 判定线 | F252、F253 |
| a 10 个点的 x / y | `summary_lineage2_units.csv` · `pooled_precision` / `rho_endpoint` / `rho_comp` | F412–F475 |
| a 图例供者数 73 / 975 | `summary_lineage2_scale.csv` · `n_ok` | F404、F410 |
| b 各柱计数 | `decision_lineage2_counts.csv` · `pass_pass_n` / `fail_pass_n` | F488–F499 |
| b 图内注记「no unit below the precision line in any bar」 | 同表两列全为 0（脚本 assert） | 整数 0，未单独编号（脚本断言） |
| 图注 ruleC 供者数 60 / 13；ruleB 974 / 1 | `summary_lineage2_units.csv` · `n_donors_rho` / `donors_called_zero` | F427、F428、F454、F455 |

## 已知缺口

1. 图中散点不逐个标注规则编号，靠形状图例与正文 Table 4 对应；Table 4 给出每个单元的完整数字。
2. 图上不画敏感性终点（VCAM1 / GZMB）的 rho；它们只在 Table 4 与正文 §2.2 给出（F439–F443、F471–F475）。
3. 面板 b 只是决策表的图形化；`miss_rate_among_low_precision` 在六个范围上分母为 0（`na`），
   按 AGENTS.md R9 记为 `na`，不写作 0。

## 样式约定

- 负号 ASCII，`axes.unicode_minus=False`；PDF fonttype 42；色板沿用 `32_figA2.py` / `35_figA6.py`。
- 图上不写结果数值；两条阈值线是判定线，点与柱高均读自 `results/lineage2/`。
