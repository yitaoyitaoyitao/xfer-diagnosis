# 补充表文件索引（Additional files 1, 4, 5）

本目录所有表均由 `code/a_suppl_pack.py` 从 `results/` 既有产物只读拼装，没有重跑分析；`Additional_file_2.pdf` 由 `code/a_suppl_rules_pdf.py` 从 `manuscript/03_methods.md` §4.2 抽取排版；
`python code/a_suppl_pack.py` 可重建所有表（先 `pip install openpyxl`）；`python code/a_suppl_rules_pdf.py` 重建 Additional file 2（先 `pip install reportlab`）。

## 文件与稿件中的对应关系

| 稿件中的编号 | 文件 | sheet / 行数 | 对应 CSV | 源产物 |
|---|---|---|---|---|
| Additional file 1, Table S1 | `Additional_file_1.xlsx` | S1 / 704 | `Table_S1_per_donor_contingency.csv` | `results/a6/gate_per_donor_all_plus.csv` |
| Additional file 1, Table S2 | 同上 | S2 / 6 | `Table_S2_cohort_summary.csv` | `results/coupling/reporting_standard/corpus_cohort.csv` |
| Additional file 1, Table S3 | 同上 | S3 / 30 | `Table_S3_unit_matrix.csv` | `results/a6/summary_pooled_plus.csv` + `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |
| Additional file 1, Table S4 | 同上 | S4 / 2 | `Table_S4_coupling_quantities.csv` | `results/coupling/empirical_coupling.csv` |
| Additional file 1, Table S5 | 同上 | S5 / 142 | `Table_S5_simulated_curves.csv` | `results/dilution/{dilution_curves,tp_noise_check,k_sigma_fitted_noise}.csv` + `results/coupling/{coupling_curves,null_fpr}.csv` |
| Additional file 1, Table S6 | 同上 | S6 / 30 | `Table_S6_endpoint_sampling_reference.csv` | `results/coupling/reporting_standard/floor_gate_correct.csv` |
| Additional file 2（非表） | `Additional_file_2.pdf` | 1 页 | — | `manuscript/03_methods.md` §4.2（`a_suppl_rules_pdf.py` 排版） |
| Additional file 4, Table S7 | `Additional_file_4.xlsx` | S7 / 18 | `Table_S7_operating_points.csv` | `results/coupling/r2_calib/r2_operational.csv` |
| Additional file 5, Table S8 | `Additional_file_5.xlsx` | S8 / 6 | `Table_S8_cohort_inclusion.csv`（另有 `.md`） | `code/a_suppl_inclusion.py` |
| Additional file 3（非表） | `Additional_file_3.csv` | 1459 行 | 同文件 | `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv`（原样复制） |

## Table S1 列字典

一行 = 一个被筛查的供者/测序样本（704 = 390 保留 + 314 剔除；剔除行只保留前 7 列，状态列写明原因）。
5 条规则（`ruleA`、`ruleB`、`ruleC`、`markerCOL1A1`、`markerPDGFRA`）各 9 列：

| 后缀 | 含义 |
|---|---|
| `_called` | 规则判出的目标谱系细胞数 |
| `_tp` / `_fp` / `_fn` | 相对作者注释的 TP / FP / FN（`fn = n_fib_author − tp`） |
| `_p_tp` | p：正确判出细胞中 SFRP4+ 的比例（`p_tp_*`） |
| `_q_fp` | q：错判细胞中 SFRP4+ 的比例（`q_fp_*`） |
| `_k` | 污染比 `(called − tp) / n_fib_author` |
| `_endpoint` | 端点 p̃：判出域内 SFRP4+ 的比例（`sfrp4_frac1_*`） |
| `_d` | 端点位移 `d = endpoint − p_tp`（6 位小数） |

恒等式：`endpoint = (tp·p_tp + fp·q_fp) / called`（`fp=0` 时退化为 `endpoint = p_tp`，`tp=0` 时为 `q_fp`），
在全部可算组合上复算误差 < 1e-5；
`tp + fp = called`、`tp + fn = n_fib_author` 逐行校验通过。
注：`d = k(q − p)/(1 + k)` 的闭式只在 recall = 1 时严格成立，故本表只记精确差值，不带该闭式。

## Table S6 的列名与残差

S6（`Table_S6_endpoint_sampling_reference.csv`）的 `ceil_*` 列来自 `floor_gate_correct.csv`；上游 `rho_floor_observed_p.csv` 沿用历史列名 `floor_*`，两者表示同一端点抽样参考分位。`rho_minus_ceil` 与上游 `rho_minus_floor_med` 逐格相同（由源表残差直接沿用，不再用已舍入的两数相减）。

## Table S5 的五组来源

`curve` 列区分 5 组（142 行）：

| `curve` | 行数 | 来源 |
|---|---|---|
| `dilution` | 40 | `dilution_curves.csv`（over / under × 2 队列 × 10 水平） |
| `dilution_binomial_tp` | 40 | `tp_noise_check.csv`（TP 含二项抽样的稀释曲线） |
| `dispersion_sweep_noise` | 10 | `k_sigma_fitted_noise.csv`（拟合 σ 下的异质性扫描，含 TP 噪声） |
| `coupling_sweep` | 26 | `coupling_curves.csv`（β 扫描，2 队列 × 13 点） |
| `null_cohorts` | 26 | `null_fpr.csv`（零偏置队列的假证书率） |

## Table S7 的口径

18 行 = 3 种非目标纯度定义（`pur1`、`pur2`、`purInd`）× 6 个候选阈值（0.10、0.12、0.14、0.15、0.20、0.25）。
`pass_bad_frac` = 过关单元里仍不合格的比例（对应 Fig. 6c 的「still bad after passing」），
`flag_good_frac` = 被打掉单元里其实合格的比例（对应「good but discarded」）。
只为图注提供数值，正文不引用。

## 自检结果

| 项 | 结果 |
|---|---|
| 行数 S1–S7 | 704 / 6 / 30 / 2 / 142 / 30 / 18（与 Methods 5.1 一致） |
| S1 恒等式 | 390 ok 供者 × 5 规则全部通过；端点复算 1930 个组合，最大误差 9.38e-07 |
| S3 双口径 | 30 单元 `rho`（endpoint）与 `rho_comp`（compartment share）同供者集；来源 `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |
| S5 分组 | 40 / 40 / 10 / 26 / 26 = 142 |
| S7 结构 | 3 种口径 × 6 个阈值 = 18 行 |
| xlsx 回读 | 3 个工作簿的 sheet 名、表头、行数逐一比对通过 |

注：`Table_S8_cohort_inclusion.csv` 中 GSE198732 的 `target_cells_median` 为 325.5（26 个供者的中位数）；
正文 Table 1 按整数报 326 [F167]。
