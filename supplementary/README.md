# 补充表文件索引（Additional files 1, 4, 5）

本目录所有表均由 `code/governance/build/a_suppl_pack.py` 从 `results/` 既有产物只读拼装，没有重跑分析；`Additional_file_2.pdf` 由 `code/a_suppl_rules_pdf.py` 从 `manuscript/03_methods.md` §4.2 抽取排版；
`python code/governance/build/a_suppl_pack.py` 可重建所有表（先 `pip install openpyxl`）；`python code/a_suppl_rules_pdf.py` 重建 Additional file 2（先 `pip install reportlab`）；`Additional_file_7.pdf` 由 `code/31b_figS1.py` 从 `figures/S1_null_cohorts.png` 与 `figures/S1_caption.md` 生成（v45 自原 Fig. 4e 移入）。

## 文件与稿件中的对应关系

| 稿件中的编号 | 文件 | sheet / 行数 | 对应 CSV | 源产物 |
|---|---|---|---|---|
| Additional file 1, Table S1 | `Additional_file_1.xlsx` | S1 / 704 | `Table_S1_per_donor_contingency.csv` | `results/a6/gate_per_donor_all_plus.csv` |
| Additional file 1, Table S2 | 同上 | S2 / 6 | `Table_S2_cohort_summary.csv` | `results/coupling/reporting_standard/corpus_cohort.csv` |
| Additional file 1, Table S3 | 同上 | S3 / 30 | `Table_S3_unit_matrix.csv` | `results/a6/summary_pooled_plus.csv` + `rho_endpoint_plus.csv` + `rho_comp_plus.csv` |
| Additional file 1, Table S4 | 同上 | S4 / 2 | `Table_S4_coupling_quantities.csv` | `results/coupling/empirical_coupling.csv` + `results/coupling/beta_bootstrap_ci.csv` + `results/coupling/continuous_abundance_sensitivity.csv` |
| Additional file 1, Table S5 | 同上 | S5 / 142 | `Table_S5_simulated_curves.csv` | `results/dilution/{dilution_curves,tp_noise_check,k_sigma_fitted_noise}.csv` + `results/coupling/{coupling_curves,null_fpr}.csv` |
| Additional file 1, Table S6 | 同上 | S6 / 30 | `Table_S6_endpoint_sampling_reference.csv` | `results/coupling/reporting_standard/floor_gate_correct.csv` |
| Additional file 2（非表） | `Additional_file_2.pdf` | 1 页 | — | `manuscript/03_methods.md` §4.2（`a_suppl_rules_pdf.py` 排版） |
| Additional file 4, Table S7 | `Additional_file_4.xlsx` | S7 / 24 | `Table_S7_operating_points.csv` | `results/coupling/r2_calib/r2_operational.csv` |
| Additional file 5, Table S8 | `Additional_file_5.xlsx` | S8 / 6 | `Table_S8_cohort_inclusion.csv`（另有 `.md`） | `code/a_suppl_inclusion.py` |
| Additional file 6, Table S9 | `Additional_file_6.xlsx` | S9 / 26 | `Table_S9_gse176078_per_sample_precision.csv` | `results/natural/176078_per_sample_precision.csv` + `results/dilution/sim_input_all26.csv` |
| Additional file 6, Table S10 | 同上 | S10 / 1058 | `Table_S10_lineage2_per_donor.csv` | `results/lineage2/{KPMP_scRNA_v1.5,OneK1K}/gate_per_donor.csv` |
| Additional file 6, Table S11 | 同上 | S11 / 24 | `Table_S11_overdispersion_sensitivity.csv` | `results/a10/overdispersion_sensitivity.csv` |
| Additional file 6, Table S12 | 同上 | S12 / 10 | `Table_S12_r2_calibration_units.csv` | `results/coupling/r2_calib/r2_units.csv` |
| Additional file 6, Table S13 | 同上 | S13 / 390 | `Table_S13_endpoint_gene_in_hvg.csv` | `results/a11_hvg/hvg_per_donor.csv`（由 `a_hvg_check.py` 远端重放、`a_hvg_merge.py` 合并） |
| Additional file 6, Table S14 | 同上 | S14 / 38 | `Table_S14_endpoint_sensitivity_summary.csv` | `results/a12_sens/endpoint_sens_summary.csv`（`a_endpoint_sens_analysis.py`） |
| Additional file 6, Table S15 | 同上 | S15 / 30 | `Table_S15_endpoint_rho_compare.csv` | `results/a12_sens/endpoint_rho_compare.csv` |
| Additional file 6, Table S16 | 同上 | S16 / 390 | `Table_S16_col4a1_per_donor.csv` | `results/a12_sens/sens_per_donor.csv`（`a_endpoint_sens.py` 远端重放） |
| Additional file 6, Table S17 | 同上 | S17 / 61 | `Table_S17_sensitivity_candidate_genes.csv` | `results/cand/candidate_ranking.csv`（`a_endpoint_candidates.py` + `a_endpoint_rank.py`） |
| Additional file 6, Table S18 | 同上 | S18 / 107 | `Table_S18_reference_label_composition.csv` | `results/v46_narrow/reference_label_composition.csv`（`a23_ref_label_composition.py`） |
| Additional file 6, Table S19 | 同上 | S19 / 6 | `Table_S19_reference_composition_summary.csv` | `results/v46_narrow/reference_composition_summary.csv` |
| Additional file 6, Table S20 | 同上 | S20 / 10 | `Table_S20_narrow_units.csv` | `results/v46_narrow/narrow_units.csv`（`a24_v46_narrow_analysis.py`） |
| Additional file 6, Table S21 | 同上 | S21 / 15 | `Table_S21_narrow_vs_broad.csv` | `results/v46_narrow/narrow_vs_broad.csv` |
| Additional file 6, Table S22 | 同上 | S22 / 3 | `Table_S22_narrow_cohort_status.csv` | `results/v46_narrow/narrow_cohort_status.csv` |
| Additional file 6, Table S23 | 同上 | S23 / 4 | `Table_S23_narrow_summary.csv` | `results/v46_narrow/narrow_summary.csv` |
| Additional file 3（非表） | `Additional_file_3.csv` | 1459 行 | 同文件 | `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv`（原样复制） |
| Additional file 7（非表） | `Additional_file_7.pdf` | 2 页 | — | `figures/S1_null_cohorts.*` + `figures/S1_caption.md`（`code/31b_figS1.py`；数据 `results/coupling/null_fpr.csv`） |

## Table S1 列字典

一行 = 一个被筛查的供者/测序样本（704 = 390 保留 + 314 剔除；剔除行只保留前 7 列，状态列写明原因）。
5 条规则（`ruleA`、`ruleB`、`ruleC`、`markerCOL1A1`、`markerPDGFRA`）各 9 列：

| 后缀 | 含义 |
|---|---|
| `_called` | 规则判出的目标谱系细胞数 |
| `_tp` / `_fp` / `_fn` | 相对作者注释的 TP / FP / FN（`fn = n_fib_author − tp`） |

注：`d` 以作者注释参考端点 `p` 为基准；`p_tp` 是正确判出细胞的 SFRP4+ 率，二者不同（v9 更正）。
| `_p_tp` | `p_tp`：正确判出细胞中 SFRP4+ 的比例（`p_tp_*`；不是端点参考 `p`） |
| `_q_fp` | q：错判细胞中 SFRP4+ 的比例（`q_fp_*`） |
| `_k` | 污染比 `(called − tp) / n_fib_author` = FP/author（每参考细胞的假阳数） |
| `_endpoint` | 端点 p̃：判出域内 SFRP4+ 的比例（`sfrp4_frac1_*`） |
| `_endpoint_author` | 参考端点 `p`：作者注释目标域内 SFRP4+ 的比例（`sfrp4_frac1_author`） |
| `_d` | 端点位移 `d = endpoint − endpoint_author`（6 位小数） |

恒等式：`endpoint = (tp·p_tp + fp·q_fp) / called`（`fp=0` 时退化为 `endpoint = p_tp`，`tp=0` 时为 `q_fp`），
在全部可算组合上复算误差 < 1e-5；
`tp + fp = called`、`tp + fn = n_fib_author` 逐行校验通过。
注：`d = k(q − p)/(1 + k)` 的闭式只在 recall = 1 时严格成立，故本表只记精确差值，不带该闭式。

## Table S4 的追加列（β̂ 的 bootstrap 95% CI 与连续丰度敏感性）

S4 前 29 列与 `results/coupling/empirical_coupling.csv` 相同；接下来的 12 列取自 `results/coupling/beta_bootstrap_ci.csv`（`code/a15_beta_bootstrap_ci.py`）；最后 12 列取自 `results/coupling/continuous_abundance_sensitivity.csv`（`code/a16_continuous_abundance_sensitivity.py`）。两套重抽均为 10,000 次、seed 0、percentile 95% 区间：

| 列 | 含义 |
|---|---|
| `n_boot` / `seed` | 重抽次数 10,000 / 随机种子 0（每个队列 × 估计量各自独立的 `random.Random(0)` 流） |
| `n_valid_primary` / `boot_sd_primary` | 主方案（重抽样本内重取中位切分）有效重抽数 / bootstrap 标准差 |
| `ci_lo` / `ci_hi` / `includes_zero_primary` | 主方案 95% percentile 区间下端 / 上端 / 是否含零 |
| `fixed_ci_lo` / `fixed_ci_hi` / `includes_zero_fixed` / `boot_sd_fixed` / `n_valid_fixed` | 敏感性：pairs bootstrap 固定每供者观察组别（不重算切分）的同一组量 |
| `x_gap_high_minus_low` | 中位切分高/低半区的平均 ln(comp_true) 差 Δx |
| `ols_slope` / `ols_boot_sd` / `ols_ci_lo` / `ols_ci_hi` | 供者级 log–log OLS 斜率（ln μ 对 ln comp_true）/ bootstrap 标准差 / 95% percentile 区间 |
| `ts_slope` / `ts_boot_sd` / `ts_ci_lo` / `ts_ci_hi` | Theil–Sen 稳健斜率（两两供者斜率的中位数）及其同一 bootstrap 区间 |
| `beta_q35` / `beta_q65` | 切点换成 comp_true 第 35 / 65 百分位（type-7）后按合并产额比重算的 β̂；q=50 即 `beta_hat` |
| `implied_compression_ols` | exp(ols_slope · Δx)，连续斜率隐含的高/低产额比（对照 `comp_inflate`） |

自检：`beta_hat` 与 `empirical_coupling.csv` 逐队列一致（|差| ≤ 1e-6）；`beta_q50` 与 `beta_hat` 一致（|差| ≤ 1e-6）；退化重抽数（某组为空）主方案与固定切分均为 0。完整表（含 `beta_q50`、`measured_compression`、`n_donors`、`ci_level` 等 22 列）见 `results/coupling/continuous_abundance_sensitivity.csv`。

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
| `null_cohorts` | 26 | `null_fpr.csv`（零效应队列：rho 过线率、占比与终点检验拒绝率） |

## Table S7 的口径

24 行 = 3 种非目标纯度定义（`pur1`、`pur2`、`purInd`）× 8 个候选阈值（0.10、0.12、0.14、0.15、0.20、0.25、0.30、0.50）；0.15 与 0.50 对应 Methods 4.3 的 D2/D3 两级切点。
`pass_bad_n` / `flag_good_n` = 过关单元中精度仍不合格的个数 / 被打掉单元中精度仍合格的个数；
`pass_bad_frac` = `pass_bad_n / n_pass`，`flag_good_frac` = `flag_good_n / n_flag`（对应 Fig. 6c 的两条曲线：
「过关后仍不合格」与「被打掉但合格」）。正文 §3.3 引用的 0.15 与 0.50 双向代价即取自此表。

## Table S2 的拆列

原 `n_donors_skipped` 只计三个 CELLxGENE 队列在 `a5_gate` 阶段的跳行（合计 314），
与 Table S8 中两个 GEO 队列的样本级排除数（GSE176078 3、GSE198732 2，合计 5）不同口径；
v10 起拆为 `n_donors_skipped_a5gate` 与 `n_geo_samples_excluded` 两列，避免与 S8 表面冲突。

## Table S3 的 q 值

`p_value` 为 Spearman rho 的双侧 t 近似 p 值（`scipy.stats.spearmanr`，ties 取平均秩，无 exact 与连续性校正）；
`q_bh` 为 30 个单元上的 Benjamini–Hochberg 校正值 [21]。单元间共享供者，q 值仅作描述性补充，正文结论不依赖单单元显著性。

## Table S9 的列

26 行 = GSE176078 的 26 个测序样本。`cid` 取自 `results/a6/gate_gse176078_endpoint.csv` 的 `donor` 列（`GSM:CID`）；
`called` / `author_reference` / `true_positive` 来自 `results/dilution/sim_input_all26.csv`（`called` / `a` / `tp`）；
`precision` = `true_positive / called`；`endpoint` = `p_mine`；`reference_endpoint` = `p_true`；`cells_total` = `N`。
由此本表十列即可复算 26 样本层的两个 Spearman rho（endpoint 对 reference_endpoint 0.867；
`called/cells_total` 对 `author_reference/cells_total` 0.782）与 pooled precision 0.573。

## Table S12 的列（第三界标定单元）

10 行 = 2 个队列（01ff5cf0 肺 15 供者、31f657dc 胰腺 12 供者；含逐规则的有效供者数 `n_donors`）× 5 条规则。
`off_true_med` / `precision_med` = 单元内逐供者真实非目标率 / 精度的中位数；`n_bad_prec` = 精度低于 0.5 的供者数；
`pur1_med` / `pur2_med` / `purInd_med` = 三种非目标纯度读数的中位数；`*_viol` = 超过 0.15 的供者数；
`*_slack_med` = 相对 0.15 的余量中位数；`*_rho_vs_off` = 读数对真实非目标率的 Spearman rho。
胰腺两个单元（ruleA、markerCOL1A1）的 `off_true_med` 为 0.525 / 0.5068，而 `purInd_med` 为 0.1823 / 0.1742（2.8–2.9 倍低估），
即 §3.3 的「两到三倍」低估。

## Table S13 的列（终点基因与高变基因集）

390 行 = 六个队列的 390 个合格供者各一行。ruleB / ruleC 的聚类建立在每供者 2000 个高变基因上
（`sc.pp.highly_variable_genes(n_top_genes=2000, flavor="seurat")`），本表记录终点基因 SFRP4 是否在其中。
`sfrp4_in_hvg` = 1 表示入选；`ruleB_called` / `ruleC_called` = 按冻结管线重放得到的调用数，
`frozen_*` 与 `match_*` = 与 `results/a6/gate_per_donor_all_plus.csv` 的逐一比对（全部一致）。
结论：290 / 390 个供者的聚类输入含终点基因，故 ruleB / ruleC 与终点不完全独立；ruleA 与两条单标记规则不含该基因。

## Table S14–S17 的列（终点敏感性：COL4A1 替换 SFRP4）

S14 两列 `sfrp4` / `col4a1` 并列同一套量（`metric`：过线单元数、四格计数、rho–precision 相关（含按规则分层的 `*_ruleBC` / `*_ruleA` / `*_noncluster` 与判定翻转数 `gene_agreement_verdict_flip`）、位移恒等式残差、
肺 ruleA 的 rho 与冻结 k 反事实、状态对比倍数与 log2 偏差、COL4A1 的高变基因入选供者数等；为空表示该量只对 COL4A1 定义）。
S15 每行一个数据集×规则单元：`rho_sfrp4`（与 `rho_sfrp4_frozen` 逐单元一致）、`rho_col4a1`、`pass_*`、
`gene_agreement`（both_pass / sfrp4_only / col4a1_only / both_fail）、`precision_pooled`、`rho_comp`、两种基因的作者域与门控域阳性比例中位。
S16 每行一个供者（390 行）：COL4A1 在作者域与判出域的阳性比例（阈值 log1p(CP10K) ≥ 1，与主终点相同），五条规则各一列，
`col4a1_in_hvg` 为是否入选该供者 2000 个高变基因（337 / 390），`match_frozen` 为规则调用数与 SFRP4 终点块与冻结表一致（全部 390）。
S17 为敏感性终点候选基因筛选（61 个候选）：各队列作者注释成纤维细胞阳性比例中位、高变基因入选比例、
`in_panel`（是否在任一聚合面板中，全部为 0）、`r3_primary`（是否通过主规则）与排序键 `max_dev`；首行 COL4A1 为选定基因。

## Table S18–S19 的列（参考区室的逐标签构成；v46）

S19 每行一个队列（6 行）：`n_donors` / `n_cells` 为该队列保留供者的供者数与全部细胞数；
`n_reference_cells` 为按宽参考正则 `fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf`
（不区分大小写，`a5_gate.py`）计入参考的细胞数；`pct_reference_of_all_cells` 为其占全部细胞比例（%）；
`reference_labels` 列出该队列进入参考的全部作者标签及细胞数；`n_narrow_cells` 与 `pct_narrow_of_reference`
为改用窄参考正则 `fibroblast|fibro|myofibroblast|caf` 后仍计入参考的细胞数及占宽参考比例；
`excluded_under_narrow` 列出被窄参考排除的标签。
S18 每行一个队列×作者标签（107 行）：`in_reference` / `narrow_compatible` 标记该标签是否进入宽/窄参考，
`n_cells` 与 `n_donors_present` 为细胞数与出现该标签的供者数，`pct_of_all_cells` 占该队列全部细胞比例，
`pct_of_reference` 占宽参考比例（仅 `in_reference=1` 的行）。六个队列宽参考共 213,932 个细胞（占保留供者全部细胞 3,446,082 的 6.21%），
窄参考保留 167,662 个（78.37%）；三乳腺队列窄参考保留 100%，肺 98.48%（42 个 `lung pericyte` 被排除），
结肠 74.66%（44,037 个 `pericyte` 被排除），胰腺 0%（2,191 个 `pancreatic stellate cell` 全部被排除）。

## Table S20–S23 的列（更窄 fibroblast/CAF 参考敏感性；v46）

窄参考正则 `fibroblast|fibro|myofibroblast|caf`（不区分大小写）在三个 CELLxGENE 队列重跑五条规则；同一供者阈值（参考细胞 ≥ 20、非目标细胞 ≥ 100），跳过供者记入 S22。

- S20（10 行 = 结肠 5 + 肺 5；胰腺无标签匹配、无单元）：`n_donors` 为进入该规则 endpoint rho 的供者数，`n_donors_comp` 为进入区室占比 rho 的供者数，`donors_called_zero` 为零调用供者数；`tp` / `called` / `author` 为合并计数，`precision_pooled` / `recall_pooled` / `ratio_pooled` 为合并精度 / 召回 / 调用比；`rho_endpoint` / `rho_comp` 为两种 rho；`pass_rho_endpoint` / `pass_precision` / `pass_rho_comp` 为对 0.85 / 0.60 / 0.85 的通过指示（1/0），`cell_endpoint` / `cell_comp` 为「rho 线 / 精度线」四格标签。
- S21（15 行 = 3 个 CELLxGENE 队列 × 5 规则）：同一单元在宽参考（`*_broad`）与窄参考（`*_narrow`）下的供者数、两种 rho、合并 precision / recall / ratio 与通过指示并列；胰腺 5 行的 `n_donors_narrow` 为 0、窄参考列留空。
- S22（3 行 = 三个 CELLxGENE 队列）：`n_donors_screened` / `n_donors_retained` 与 `n_reference_cells_narrow`（筛查供者的窄参考细胞数合计）。
- S23（4 行 = 三个队列 + `ALL`）：`n_units`、endpoint rho 过线数、precision 过线数、四格计数（`n_both` / `n_rho_only` / `n_precision_only` / `n_neither`）与区室占比口径的同一组计数、两种 rho 与 precision 的极值。

注：S20 的规则单位与主矩阵相同（结肠 n=271、肺 n=15；结肠 ruleB endpoint 为 268、ruleC 为 264，因零调用供者在 endpoint rho 中无定义）；四项表共同支撑正文 §2.6 与 §3.2 的窄参考结果，不替代宽参考主矩阵。

## 自检结果

| 项 | 结果 |
|---|---|
| 行数 S1–S7 | 704 / 6 / 30 / 2 / 142 / 30 / 24（与 Methods 5.1 一致） |
| 行数 S9–S13 | 26 / 1058 / 24 / 10 / 390（与 Methods 5.1 一致） |
| S13 终点基因在高变基因集 | 290 / 390 个供者入选；ruleB / ruleC 调用数与冻结表 390 / 390 一致 |
| 行数 S14–S17 | 38 / 30 / 390 / 61（与 Methods 5.1 一致） |
| 行数 S18–S19 | 107 / 6；宽参考 213,932 个细胞、窄参考 167,662 个（S18 逐标签合计与 S19 一致） |
| 行数 S20–S23 | 10 / 15 / 3 / 4；窄参考可形成 10 个单元（结肠 5、肺 5），筛查 626 位供者保留 286 位（结肠 271、肺 15、胰腺 0） |
| S16 COL4A1 高变基因入选 | 337 / 390 个供者；逐供者与冻结表核对 390 / 390 一致 |
| S1 恒等式 | 390 ok 供者 × 5 规则全部通过；端点复算 1930 个组合，最大误差 9.38e-07 |
| S1 15 单元 OLS | 仅凭 S1 的 `endpoint` / `endpoint_author` / `d` 复现 §2.5：intercept 1.2315、slope -0.6721、R² 0.8064 |
| S2 拆列 | `n_donors_skipped_a5gate` 合计 314、`n_geo_samples_excluded` 合计 5；保留供者 390 |
| S3 双口径 | 30 单元 `rho`（endpoint）与 `rho_comp`（compartment share）；`n_in_rho` 为进入 rho 的供者数，`*_median` 为逐供者中位；来源 `rho_endpoint_plus.csv` + `rho_comp_plus.csv` + `summary_medians_plus.csv` |
| S3 BH 校正 | 30 个 `q_bh` 由 `p_value` 重算（BH step-up）；最小 q = 1.938e-208 |
| S5 分组 | 40 / 40 / 10 / 26 / 26 = 142 |
| S7 结构 | 3 种口径 × 8 个阈值 = 24 行；计数列 `pass_bad_n` / `flag_good_n` 与比例列一致 |
| S9 复算 | 26 样本：endpoint rho 0.867、compartment-share rho 0.782（来源十列直接复算） |
| S12 低估倍数 | 31f657dc ruleA 2.88×、markerCOL1A1 2.91× |
| xlsx 回读 | 4 个工作簿的 sheet 名、表头、行数逐一比对通过 |

注：`Table_S8_cohort_inclusion.csv` 中 GSE198732 的 `target_cells_median` 为 325.5（26 个供者的中位数）；
正文 Table 1 按整数报 326 [F167]。
