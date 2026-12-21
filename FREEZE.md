# FREEZE　数字冻结清单

> 冻结时间：2026-12-21 16:36　|　断言总数：**600**　|　通过：**600**　|　失败：**0**
> 校验工具：`python code/governance/gate/freeze.py --verify`（失败即非零退出）

## 纪律（先读这三条）

1. **正文只能引用带 `[Fn]` 编号的数字。** 没有编号的数字不许进正文；没进本表的数字，要么补一条断言，要么不进正文。
2. **断言只增不删。** 要改数，先改产物、再改本表，并在 §变更记录写明日期与原因。
3. **`--verify` 同时比对产物 md5。** 即使数值恰好没变，产物被改过也会报错——防止「改了算法但结果碰巧一样」被当成没改。

---

## 断言表

| 编号 | 数字 | 产物 · 字段 | 正文出处 | 说明 | 状态 |
|---|---|---|---|---|---|
| **F01** | 0.935 | `dilution/real_points.csv`<br>cohort=GSE176078 · `rho_endpoint` | 摘要/§1 表 | 176078 终点 rho（n=23） | ✅ |
| **F02** | 0.582 | `dilution/real_points.csv`<br>cohort=GSE176078 · `precision_median` | 摘要/§1 表 | 176078 实测 precision 中位（TP/called） | ✅ |
| **F03** | 1.719 | `dilution/real_points.csv`<br>cohort=GSE176078 · `ratio_median` | §1 表 | 176078 判出/作者比（过判 1.72 倍） | ✅ |
| **F04** | 0.899 | `dilution/real_points.csv`<br>cohort=GSE198732 · `rho_endpoint` | §1 表 | 198732 终点 rho（n=26） | ✅ |
| **F05** | 0.95 | `dilution/real_points.csv`<br>cohort=GSE198732 · `precision_median` | §1 表 | 198732 实测 precision 中位 | ✅ |
| **F06** | 0.781 | `dilution/real_points.csv`<br>cohort=GSE198732 · `ratio_median` | §1 表 | 198732 判出/作者比（漏检 0.78） | ✅ |
| **F10** | 1.00 | `dilution/dilution_curves.csv`<br>cohort=GSE176078、model=over、level=0.0 · `rho_endpoint_median` | §2 表 | k=0 时 rho（解析包络，无 TP 噪声） | ✅ |
| **F11** | 0.995 | `dilution/dilution_curves.csv`<br>cohort=GSE176078、model=over、level=0.95 · `rho_endpoint_median` | §2 表 | k=0.95 时 rho | ✅ |
| **F12** | 0.512 | `dilution/dilution_curves.csv`<br>cohort=GSE176078、model=over、level=0.95 · `precision_median` | §2 表 | k=0.95 时 precision | ✅ |
| **F13** | 0.668 | `dilution/dilution_curves.csv`<br>cohort=GSE176078、model=over、level=0.5 · `precision_median` | §2 表 | k=0.50 时 precision | ✅ |
| **F14** | 0.98 | `dilution/tp_noise_check.csv`<br>model=over_noise、level=0.0 · `rho_endpoint_median` | §2 关键句 | 含 TP 噪声时 k=0 的抽样地板 | ✅ |
| **F15** | 0.979 | `dilution/k_sigma_fitted_noise.csv`<br>level=0.0 · `rho_endpoint_median` | §2 反解段 | 含噪 σ 拟合曲线在 k=0 处的截距（= 地板） | ✅ |
| **F20** | -0.158 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `beta_hat` | 摘要/C4 | 176078 耦合系数 β̂ | ✅ |
| **F21** | -0.246 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `beta_hat` | 摘要/C4 | 198732 耦合系数 β̂ | ✅ |
| **F22** | 0.73 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `comp_inflate` | 摘要/C4 | 176078 丰度对比压缩倍数 exp(2β) | ✅ |
| **F23** | 0.612 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `comp_inflate` | 摘要/C4 | 198732 丰度对比压缩倍数 | ✅ |
| **F24** | -0.405 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `rho_mu_comp` | C4 | 176078 ρ(μ, 真实占比)（p=0.055 边缘） | ✅ |
| **F25** | -0.895 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `rho_mu_comp` | C4 | 198732 ρ(μ, 真实占比)（p=6.6e-10） | ✅ |
| **F26** | 0.00 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `rho_pass_and_sig` | §4.5/Fig.4e | 零效应队列同时拿到 rho≥0.85 与占比检验 p<0.05 的比例（n=300；2026-12-18 修正后为 0，旧值 0.967 已撤回） | ✅ |
| **F27** | 0.00 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `cert_lo` | Fig.4e 注 | 上述比例的 Wilson 95%CI 下界（k=0） | ✅ |
| **F28** | 0.0126 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `cert_hi` | Fig.4e 注 | 上述比例的 Wilson 95%CI 上界（k=0, n=300） | ✅ |
| **F29** | 0.00 | `coupling/null_fpr.csv`<br>cohort=GSE176078、beta=-0.35 · `rho_pass_and_sig` | C4 | 同 β 下过判结构的联合比例（对照，应为 0） | ✅ |
| **F30** | 0.978 | `coupling/coupling_curves.csv`<br>cohort=GSE176078、beta=0.0 · `rho_ep_median` | §3 窗口错位段 | 过判结构 β=0 的抽样地板（含 TP 噪声） | ✅ |
| **F31** | 0.676 | `coupling/coupling_curves.csv`<br>cohort=GSE176078、beta=1.0 · `rho_ep_median` | §3 表 | 过判结构 β=+1 时 rho（窗口错位的上界） | ✅ |
| **F32** | 0.937 | `coupling/coupling_curves.csv`<br>cohort=GSE176078、beta=0.2 · `rho_ep_median` | §3 表 | β=+0.20 的 rho（同一 rho 对应 1.49×） | ✅ |
| **F40** | 0.753 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=ruleA · `precision_pooled` | §4 矩阵 | 肺 ruleA 合并 precision | ✅ |
| **F41** | 0.468 | `a6/rho_endpoint_plus.csv`<br>dataset=01ff5cf0、rule=ruleA · `rho` | §4 矩阵 | 肺 ruleA 的 rho（**唯一低于 0.5 的 ruleA 单元**） | ✅ |
| **F42** | 0.135 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleB · `precision_pooled` | §4 假通过 | 胰腺 ruleB precision（假通过单元） | ✅ |
| **F43** | 0.939 | `a6/rho_endpoint_plus.csv`<br>dataset=31f657dc、rule=ruleB · `rho` | §4 假通过 | 胰腺 ruleB 的 rho（假通过单元） | ✅ |
| **F44** | 6.634 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleB · `ratio_pooled` | §4 假通过 | 胰腺 ruleB 判出/作者比（过判 6.6 倍） | ✅ |
| **F45** | 0.842 | `a6/summary_pooled_plus.csv`<br>dataset=05a8c945、rule=ruleA · `precision_pooled` | §4 矩阵 | 结肠 ruleA 合并 precision（n=285） | ✅ |
| **F46** | 0.983 | `a6/rho_endpoint_plus.csv`<br>dataset=05a8c945、rule=ruleA · `rho` | §4 矩阵 | 结肠 ruleA 的 rho | ✅ |
| **F47** | 0.628 | `a6/summary_pooled_plus.csv`<br>dataset=GSE176078、rule=ruleA · `precision_pooled` | §4 矩阵 | 176078 ruleA 合并 precision（author-anchored 口径） | ✅ |
| **F48** | 0.935 | `a6/rho_endpoint_plus.csv`<br>dataset=GSE176078、rule=ruleA · `rho` | §4 矩阵 | 176078 ruleA 的 rho | ✅ |
| **F49** | 0.928 | `a6/summary_pooled_plus.csv`<br>dataset=GSE198732、rule=ruleA · `precision_pooled` | §4 矩阵 | 198732 ruleA 合并 precision | ✅ |
| **F50** | 0.899 | `a6/rho_endpoint_plus.csv`<br>dataset=GSE198732、rule=ruleA · `rho` | §4 矩阵 | 198732 ruleA 的 rho | ✅ |
| **F51** | 0.781 | `a6/summary_pooled_plus.csv`<br>dataset=CZI_TNBC101、rule=ruleA · `precision_pooled` | §4 矩阵 | CZI ruleA 合并 precision | ✅ |
| **F52** | 0.929 | `a6/rho_endpoint_plus.csv`<br>dataset=CZI_TNBC101、rule=ruleA · `rho` | §4 矩阵 | CZI ruleA 的 rho | ✅ |
| **F53** | 0.117 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerPDGFRA · `recall_pooled` | §4 PDGFRA 段 | 胰腺 PDGFRA 召回（解释 −0.231 的 rho） | ✅ |
| **F54** | -0.231 | `a6/rho_endpoint_plus.csv`<br>dataset=31f657dc、rule=markerPDGFRA · `rho` | §4 PDGFRA 段 | 胰腺 PDGFRA 的 rho（全文唯一负值） | ✅ |
| **F60** | 0.878 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `precision_celltypist_pooled` | §5 | 肺 CellTypist 合并 precision（真交集 2302/2621；旧误值 0.377） | ✅ |
| **F61** | 0.744 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `precision_ruleA_pooled` | §5 | 肺 ruleA 合并 precision（真交集 2731/3673；旧误值 0.336） | ✅ |
| **F62** | 0.804 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `rho_author_celltypist` | §5 | 肺 rho(作者, CellTypist) | ✅ |
| **F63** | 0.60 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `rho_author_ruleA` | §5 | 肺 rho(作者, ruleA) | ✅ |
| **F64** | 0.633 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `rho_ruleA_celltypist` | §5/§6 | 肺两个独立实现之间的一致性（最低值，C2 的支撑） | ✅ |
| **F65** | 0.973 | `a7/a7_summary.csv`<br>dataset=05a8c945 · `rho_author_celltypist` | §5 | 结肠 rho(作者, CellTypist)（n=533） | ✅ |
| **F66** | 0.957 | `a7/a7_summary.csv`<br>dataset=05a8c945 · `rho_author_ruleA` | §5 | 结肠 rho(作者, ruleA) | ✅ |
| **F67** | 0.938 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_celltypist` | §5 | 胰腺 rho(作者, CellTypist) | ✅ |
| **F68** | 0.885 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_ruleA` | §5 | 胰腺 rho(作者, ruleA) | ✅ |
| **F69** | 0.806 | `a7/a7_summary.csv`<br>dataset=05a8c945 · `precision_ruleA_pooled` | §5 | 结肠 ruleA 合并 precision（n=533；旧误值 0.139） | ✅ |
| **F100** | 0.804 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=31f657dc、rule=ruleA · `floor_med` | 摘要/§1 | 胰腺 ruleA 地板中位（n=12） | ✅ |
| **F101** | 0.279 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=31f657dc、rule=ruleA · `halfwidth` | 摘要/§1 | 胰腺 ruleA 地板半宽（n=12） | ✅ |
| **F102** | 0.011 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=05a8c945、rule=ruleA · `halfwidth` | 摘要/§1 | 结肠 ruleA 地板半宽（n=285；对照肺 0.114） | ✅ |
| **F103** | 0.2372 | `a6/rho_precision_pearson.csv`<br>scope=30 单元（6 数据集 × 5 规则） · `pearson` | 摘要/§2 | rho vs pooled precision 的 Pearson（n=30；弱相关，正文写 0.24） | ✅ |
| **F104** | 0.8065 | `coupling/reporting_standard/rho_sd_fit.csv`<br>scope=全 15 单元（3 器官 × 5 规则） · `r2` | 摘要/结论 | rho ≈ 1.2315 − 0.6721·sd(d)/sd(p) 的 R²（摘要写 0.81） | ✅ |
| **F105** | -1.5881 | `coupling/reporting_standard/rho_sd_fit.csv`<br>scope=仅 肺（5 规则） · `slope` | 摘要/结论 | 肺的斜率；结肠 −0.1451、胰腺 −0.7123，极差约 10 倍（用 F106 钉结肠那个端） | ✅ |
| **F106** | -0.1451 | `coupling/reporting_standard/rho_sd_fit.csv`<br>scope=仅 结肠（5 规则） · `slope` | 摘要/结论 | 结肠的斜率（与 F105 的 −1.5881 构成 10.9 倍差） | ✅ |
| **F107** | -0.6721 | `coupling/reporting_standard/rho_sd_fit.csv`<br>scope=全 15 单元（3 器官 × 5 规则） · `slope` | 摘要/结论 | 截距 1.2315；与 F104 的 R² 同源，摘要 v3 写「rho 跟随 sd(d)/sd(p)」时同时引两者 | ✅ |
| **F108** | 0.8042 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=31f657dc、rule=ruleA · `ceil_med` | 摘要/§1 | 胰腺 n=12：有限细胞端点抽样参考的 rho 中位（固定作者比例、按 n_i 重抽端点；非零错判门控结局，零错判时 rho=1） | ✅ |
| **F109** | 0.9677 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=05a8c945、rule=ruleA · `ceil_med` | 摘要/§1 | 结肠 n=285：端点抽样参考的 rho 中位（参考分位随样本量收窄） | ✅ |
| **F110** | 0.8821 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=01ff5cf0、rule=ruleA · `ceil_med` | 摘要/§1 | 肺 n=15：端点抽样参考的 rho 中位 | ✅ |
| **F111** | 15.00 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=ruleA · `n_donors` | 摘要/§5 | 肺 ruleA 进主矩阵的供者数（a7 对照为 12 个可配对供者，口径不同） | ✅ |
| **F112** | 12.00 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleA · `n_donors` | 摘要/§5 | 胰腺 ruleA 进主矩阵的供者数（a7 对照为 19 个可配对供者） | ✅ |
| **F113** | 285.00 | `a6/summary_pooled_plus.csv`<br>dataset=05a8c945、rule=ruleA · `n_donors` | 摘要/§5 | 结肠 ruleA 进主矩阵的供者数（a7 对照为 533 个可配对供者） | ✅ |
| **F116** | 0.8855 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_ruleA` | 摘要/结果 | 胰腺：ruleA 的 rho（a7 口径，n=19 供者/14 可配对）——与 F60/F61 同一批供者 | ✅ |
| **F117** | 0.9383 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_celltypist` | 摘要/结果 | 胰腺：CellTypist 的 rho（同一批供者）；与 F116 一起构成「两种实现都过 0.85」 | ✅ |
| **F114** | 0.1996 | `a6/cross_unit_spearman.csv`<br>scope=30 单元（6 数据集 × 5 规则）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | rho 与 precision 的秩相关（Pearson 见 F103）；摘要「come apart」的正面依据 | ✅ |
| **F115** | -0.4286 | `a6/cross_unit_spearman.csv`<br>scope=分规则：ruleB（6 数据集）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | 分规则后符号翻转（min；max 为 PDGFRA +0.657，见产物末行），故不能写「同向」 | ✅ |
| **F118** | 0.6571 | `a6/cross_unit_spearman.csv`<br>scope=分规则：markerPDGFRA（6 数据集）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | F115 的另一端（max）；两者符号相反，是「符号随规则翻转」的完整证据 | ✅ |
| **F119** | 0.2618 | `a7/a7_summary.csv`<br>dataset=31f657dc · `precision_ruleA_pooled` | 摘要/结果 | 胰腺 ruleA 合并 precision（= F61 的未舍入值；与 F116 同一批供者） | ✅ |
| **F120** | 0.9095 | `a7/a7_summary.csv`<br>dataset=31f657dc · `precision_celltypist_pooled` | 敏感性 | 胰腺 CellTypist 合并 precision（Fetal_Human_Pancreas 模型；v2 起仅作敏感性，正文改引 F172–F174） | ✅ |
| **F121** | 128.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=01ff5cf0 · `target_cells_median` | §Methods R0 | 肺：每个可行供者的作者成纤维细胞数中位（R0 的「每样本目标细胞数」） | ✅ |
| **F122** | 87.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=31f657dc · `target_cells_median` | §Methods R0 | 胰腺：目标细胞数中位（全语料最低——0.85 线在这里最没分辨力） | ✅ |
| **F123** | 250.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=05a8c945 · `target_cells_median` | §Methods R0 | 结肠：目标细胞数中位 | ✅ |
| **F124** | 8.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=31f657dc · `n_donors_skipped` | §Methods | 胰腺 8 个供者因作者纤维 < 20 被排除（20 个样本中 12 个可用） | ✅ |
| **F125** | 303.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=05a8c945 · `n_donors_skipped` | §Methods | 结肠 303 个样本因作者纤维 < 20 被排除（588 中 285 可用） | ✅ |
| **F126** | 0.00000 | `coupling/reporting_standard/mechanism.csv`<br>metric=identity_max_abs_residual · `value` | §Discussion | 恒等式 p̃ = w·p_tp + (1−w)·q 在 1459 个供者×规则组合上的最大复算残差 | ✅ |
| **F127** | 5.14 | `coupling/reporting_standard/mechanism.csv`<br>metric=colon_phi_min · `value` | §Discussion | 结肠 q 的超散系数下界（真离散，不是抽样噪声） | ✅ |
| **F128** | 30.03 | `coupling/reporting_standard/mechanism.csv`<br>metric=colon_phi_max · `value` | §Discussion | 结肠 q 的超散系数上界 | ✅ |
| **F129** | 0.0227 | `coupling/reporting_standard/mechanism.csv`<br>metric=colon_shuffle_margin_min · `value` | §Discussion | 结肠 5/5 条规则实测 rho 高于置换 97.5% 上界，超出量的最小边际 | ✅ |
| **F130** | 0.4857 | `coupling/reporting_standard/mechanism.csv`<br>metric=lung_ruleA_rho_if_q_const · `value` | §Discussion | 肺 ruleA：把 q 冻结到合并值后 rho（实测 0.468 → 仍救不回） | ✅ |
| **F131** | 0.9286 | `coupling/reporting_standard/mechanism.csv`<br>metric=lung_ruleA_rho_if_k_const · `value` | §Discussion | 肺 ruleA：把 k 冻结到合并值后 rho（→ 0.929，秩基本恢复） | ✅ |
| **F132** | 0.60 | `a6/cross_unit_spearman.csv`<br>scope=分规则：ruleC（6 数据集）、metric=rho 原值 vs P · `spearman` | §Results | 分规则 ruleC：分规则后符号/量级都不稳（−0.43 / +0.60 / +0.66） | ✅ |
| **F133** | 0.6477 | `a7/a7_summary.csv`<br>dataset=31f657dc · `precision_gap_c_minus_b` | §Results | 胰腺：CellTypist 减 ruleA 的 precision 差（三个数据集里最大） | ✅ |
| **F134** | 0.7566 | `a6/rho_endpoint_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `rho` | §Results 2.2 | 胰腺 COL1A1 的 rho（ratio 0.603 的漏检单元） | ✅ |
| **F135** | 0.5113 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `precision_pooled` | §Results 2.2 | 胰腺 COL1A1 的合并 precision（与肺 0.209 对照） | ✅ |
| **F136** | 0.3085 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `recall_pooled` | §Results 2.2 | 胰腺 COL1A1 的合并 recall（漏检侧受损） | ✅ |
| **F137** | 0.2094 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `precision_pooled` | §Results 2.2 | 肺 COL1A1 的合并 precision（过判侧受损） | ✅ |
| **F138** | 0.8814 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `recall_pooled` | §Results 2.2 | 肺 COL1A1 的合并 recall（recall 反而完好） | ✅ |
| **F139** | 1322.00 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `called` | §Results 2.2 | 胰腺 COL1A1 的判出细胞数（对照作者 2191） | ✅ |
| **F140** | 2191.00 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `author` | §Results 2.2 | 胰腺 COL1A1 的作者参考细胞数 | ✅ |
| **F141** | 11640.00 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `called` | §Results 2.2 | 肺 COL1A1 的判出细胞数（对照作者 2765） | ✅ |
| **F142** | 2765.00 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `author` | §Results 2.2 | 肺 COL1A1 的作者参考细胞数 | ✅ |
| **F143** | 0.8571 | `a6/rho_endpoint_plus.csv`<br>dataset=01ff5cf0、rule=markerPDGFRA · `rho` | §Results | 肺 PDGFRA 的 rho（与结肠 0.879 同量级、precision 亦同，见报告标准 §2 对冲反例） | ✅ |
| **F144** | 0.0151 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=05a8c945、rule=ruleA · `rho_minus_ceil` | §Results 2.3 | 结肠 ruleA：实测 rho 减端点抽样参考中位（沿用源表残差 0.0151；ruleA 中唯一为正；30 单元中另有 CZI ruleC 为正） | ✅ |
| **F145** | 0.735 | `dilution/real_points.csv`<br>cohort=GSE198732 · `recall_median` | §Results 2.3 | 198732 逐样本 recall 中位（正文「召回 0.735」；合并口径是 0.645，两个不可混） | ✅ |
| **F146** | 0.8462 | `a6/rho_endpoint_plus.csv`<br>dataset=31f657dc、rule=ruleA · `rho` | §Results 2.1 | 胰腺 ruleA 的 rho（F43 是 ruleB；两规则在此器官 rho 与 precision 同向反序） | ✅ |
| **F147** | 1.30 | `coupling/reporting_standard/mechanism.csv`<br>metric=sentinel_upper · `value` | §Discussion 3.3 | R1 的哨兵上界（= 1/0.75 的保守取整）；产物行由 a_text_support.py 写出 | ✅ |
| **F148** | 0.85 | `coupling/reporting_standard/mechanism.csv`<br>metric=sentinel_lower · `value` | §Discussion 3.3 | R1 的哨兵下界（0.75 加 10 个点余量）；产物行由 a_text_support.py 写出 | ✅ |
| **F149** | 0.0474 | `coupling/reporting_standard/mechanism.csv`<br>metric=colon_shuffle_margin_max_abs · `value` | §Results 2.4 | 结肠置换检验超出量的最大边际（正值；F129 是最小边际） | ✅ |
| **F150** | 0.0393 | `a6/rho_endpoint_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `rho` | Fig.5 | 肺 COL1A1 的 rho（图 5 黑框之一：rho 极低而 precision 不低） | ✅ |
| **F151** | 0.7493 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerPDGFRA · `precision_pooled` | Fig.5 | 胰腺 PDGFRA 的合并 precision（图 5 黑框之三：rho 负而 precision 高） | ✅ |
| **F152** | 0.9897 | `coupling/reporting_standard/error_composition.csv`<br>cohort=GSE176078 · `fp_share` | Fig.1a | 176078：错误里假阳占比（图 1a「99% false positives」） | ✅ |
| **F153** | 0.8758 | `coupling/reporting_standard/error_composition.csv`<br>cohort=GSE198732 · `fn_share` | Fig.1a | 198732：错误里漏检占比（图 1a「88% missed cells」） | ✅ |
| **F154** | 0.5682 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=precision_median · `value` | Fig.1b | 176078 逐样本精度中位（图 1b） | ✅ |
| **F155** | 16.00 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=n_below_0.6 · `value` | Fig.1b | 176078 中精度 <0.6 的例数（图 1b「16 of 26」） | ✅ |
| **F156** | 0.5814 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=precision_median_without_worst · `value` | Fig.1b | 剔除最极端一例后的中位（图 1b「moves only to 0.581」） | ✅ |
| **F157** | 924.00 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=worst_called · `value` | Fig.1b | 最极端一例判出细胞数（配 F158=13 参考、F522=12 真阳一起写） | ✅ |
| **F158** | 13.00 | `dilution/sim_input_all26.csv`<br>cohort=GSE176078、sample=GSM5354533 · `a` | Fig.1b | 最极端一例（GSM5354533）的作者注释参考（目标）细胞数；2026-12-19 v9 由 12（误取真阳数）更正为 13 | ✅ |
| **F159** | 18.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_pass · `n_units` | Fig.5a | rho≥0.85 且 precision≥0.60（可用线）：18 个单元 | ✅ |
| **F160** | 2.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_fail · `n_units` | Fig.5a | **rho 过线但 precision 低于可用线 0.60**：2 个单元（假通过） | ✅ |
| **F161** | 7.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_pass · `n_units` | Fig.5a | rho 未过线但 precision ≥0.60：7 个单元（反向） | ✅ |
| **F162** | 3.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_fail · `n_units` | Fig.5a | 两边都不达标：3 个单元 | ✅ |
| **F163** | 0.748 | `dilution/A2_points.csv`<br>cohort=CZI_TNBC101 · `precision_median` | Fig.2a | CZI_TNBC101 逐供者 precision 中位（图 2a 标注 median P 0.75；合并 F51） | ✅ |
| **F164** | 1.332 | `dilution/A2_points.csv`<br>cohort=CZI_TNBC101 · `ratio_median` | Fig.2a | CZI_TNBC101 逐供者调用比中位（过判侧） | ✅ |
| **F165** | 0.3629 | `coupling/reporting_standard/parity_bound.csv`<br>metric=parity_bound_beta · `value` | §2.5 | 状态偏差为 0 的耦合区间 |beta| <= ln(1/mu_bar)（正文写 0.36） | ✅ |
| **F166** | 0.6956 | `coupling/reporting_standard/parity_bound.csv`<br>metric=parity_mu_bar · `value` | §2.5 | GSE198732 合并产额 mu_bar（F165 的底数） | ✅ |
| **F167** | 325.50 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=GSE198732 · `target_cells_median` | Table 1 | GSE198732 每供者目标细胞中位（Table 1；正文写 326） | ✅ |
| **F168** | 222.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=CZI_TNBC101 · `target_cells_median` | Table 1 | CZI_TNBC101 每供者目标细胞中位（Table 1） | ✅ |
| **F169** | 185.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=GSE176078 · `target_cells_median` | Table 1 | GSE176078 每供者目标细胞中位（Table 1） | ✅ |
| **F170** | 0.867 | `dilution/n_sensitivity.csv`<br>subset=n=26  全部样本（含作者 CAF<20 的 3 例） · `rho_endpoint` | §2.3 / Fig.2b | GSE176078 全部 26 个测序样本的 rho（与主口径 n=23 的 F01 对照） | ✅ |
| **F171** | 0.573 | `dilution/n_sensitivity.csv`<br>subset=n=26  全部样本（含作者 CAF<20 的 3 例） · `precision_pooled` | §2.3 / Fig.2b | GSE176078 全部 26 个测序样本的合并 precision（与主口径 F47 对照） | ✅ |
| **F172** | 0.7342 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultFasolino、set=own · `precC` | 摘要/§2.6 | 胰腺：成人单研究模型（Fasolino）合并 precision（三个单研究模型的下限，v2 摘要/§2.6） | ✅ |
| **F173** | 0.9488 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultMuraro、set=own · `precC` | 摘要/§2.6 | 胰腺：成人单研究模型（Muraro）合并 precision（三个单研究模型的上限，v2 摘要/§2.6） | ✅ |
| **F174** | 0.9982 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultCombined、set=own · `precC` | 摘要/§2.6 | 胰腺：成人合并模型 precision（标签集与参考相同，同源天花板，非独立估计） | ✅ |
| **F175** | 0.8662 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultFasolino、set=own · `rho_AC` | 摘要/§2.6 | 胰腺：成人单研究模型 rho(A,C) 下限（v2 摘要/§2.6；三个单研究模型均过 0.85） | ✅ |
| **F176** | 0.982 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultTosti、set=own · `rho_AC` | 摘要/§2.6 | 胰腺：成人单研究模型 rho(A,C) 上限（v2 摘要/§2.6） | ✅ |
| **F177** | 1.00 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultCombined、set=own · `rho_AC` | 摘要/§2.6 | 胰腺：成人合并模型 rho(A,C)（同源天花板） | ✅ |
| **F178** | 0.97088 | `a7_adult/curated_agreement.csv`<br>donor=AFES448 · `per_cell_agreement` | §2.6/Methods 4.4 | 合并成人模型逐细胞回判与 Curated_annotation 一致率（AFES448） | ✅ |
| **F179** | 0.98397 | `a7_adult/curated_agreement.csv`<br>donor=D30 · `per_cell_agreement` | §2.6/Methods 4.4 | 合并成人模型逐细胞回判与 Curated_annotation 一致率（D30） | ✅ |
| **F180** | 0.97363 | `a7_adult/curated_agreement.csv`<br>donor=TUM_13 · `per_cell_agreement` | §2.6/Methods 4.4 | 合并成人模型逐细胞回判与 Curated_annotation 一致率（TUM_13） | ✅ |
| **F181** | 20.00 | `a7_adult/pancreas_metadata.csv`<br> · `n_donors` | Methods 4.1 | 31f657dc 供者数（h5ad obs donor_id；v2 更正为 adult normal pancreas） | ✅ |
| **F182** | 22.00 | `a7_adult/pancreas_metadata.csv`<br> · `age_min` | Methods 4.1 | 31f657dc 最小年龄（development_stage） | ✅ |
| **F183** | 77.00 | `a7_adult/pancreas_metadata.csv`<br> · `age_max` | Methods 4.1 | 31f657dc 最大年龄（development_stage） | ✅ |
| **F184** | 1.00 | `a7_adult/pancreas_metadata.csv`<br> · `disease_normal_frac` | Methods 4.1 | 31f657dc disease 全为 normal | ✅ |
| **F185** | 4.00 | `a7_adult/pancreas_metadata.csv`<br> · `n_studies` | Methods 4.1 | 31f657dc 汇总 4 项原始研究（Dataset 列） | ✅ |
| **F186** | 3.00 | `a7_adult/pancreas_metadata.csv`<br> · `n_assays` | Methods 4.1 | 31f657dc 含 3 种 assay（10x 3' v2 / 10x 3' v3 / CEL-seq2） | ✅ |
| **F187** | 0.91 | `dilution/real_points.csv`<br>cohort=GSE176078 · `rho_comp` | §1/§2.3/Table 2 | GSE176078 区室占比口径 Spearman rho（Table 2；与 F01 的 endpoint rho 并列） | ✅ |
| **F188** | 0.748 | `dilution/real_points.csv`<br>cohort=GSE198732 · `rho_comp` | §1/§2.3/Table 2 | GSE198732 区室占比口径 Spearman rho（Table 2；低于 0.85，主文主动交代翻转） | ✅ |
| **F189** | 0.782 | `dilution/n_sensitivity.csv`<br>subset=n=26  全部样本（含作者 CAF<20 的 3 例） · `rho_comp` | Table 2 | GSE176078 全部 26 个测序样本的区室占比口径 rho（Table 2；与 F170 并列） | ✅ |
| **F190** | 0.925 | `a6/rho_comp_plus.csv`<br>dataset=01ff5cf0、rule=ruleA · `rho_comp` | §2.3/Table 2 | 肺 ruleA 区室占比口径 rho（Table 2；与 F41 的 endpoint 0.468 并列） | ✅ |
| **F191** | 0.967 | `a6/rho_comp_plus.csv`<br>dataset=05a8c945、rule=ruleA · `rho_comp` | §2.3/Table 2 | 结肠 ruleA 区室占比口径 rho（Table 2；与 F46 并列） | ✅ |
| **F192** | 0.42 | `a6/rho_comp_plus.csv`<br>dataset=31f657dc、rule=ruleA · `rho_comp` | §2.3/Table 2 | 胰腺 ruleA 区室占比口径 rho（Table 2；与 F146 的 endpoint 0.846 并列） | ✅ |
| **F193** | 0.956 | `a6/rho_comp_plus.csv`<br>dataset=CZI_TNBC101、rule=ruleA · `rho_comp` | §2.3/Table 2 | CZI/ARTEMIS ruleA 区室占比口径 rho（Table 2；与 F52 并列） | ✅ |
| **F194** | 20.00 | `a6/rho_comp_summary.csv`<br> · `n_pass_endpoint` | §2.3/§3.4 | 30 单元中 endpoint 口径通过 0.85 的单元数 | ✅ |
| **F195** | 17.00 | `a6/rho_comp_summary.csv`<br> · `n_pass_comp` | §2.3/§3.4 | 30 单元中 compartment-share 口径通过 0.85 的单元数 | ✅ |
| **F196** | 6.00 | `a6/rho_comp_summary.csv`<br> · `n_flip_ep_to_comp` | §2.3 | 30 单元中 endpoint 过、compartment-share 不过的单元数（ep→comp 翻转） | ✅ |
| **F197** | 3.00 | `a6/rho_comp_summary.csv`<br> · `n_flip_comp_to_ep` | §2.3 | 30 单元中 compartment-share 过、endpoint 不过的单元数（comp→ep 翻转） | ✅ |
| **F198** | 9.00 | `a6/rho_comp_summary.csv`<br> · `n_flip_total` | §2.3 | 30 单元中两口径判定不同的单元总数（6+3） | ✅ |
| **F70** | 0.056 | `a6/cross_unit_spearman.csv`<br>scope=30 单元（6 数据集 × 5 规则）、metric=rho 归一化超出量 vs P · `spearman` | §6 / C2 | 30 单元：归一化后 rho 与 P 的秩相关 | ✅ |
| **F71** | 0.20 | `a6/cross_unit_spearman.csv`<br>scope=30 单元（6 数据集 × 5 规则）、metric=rho 原值 vs P · `spearman` | §6 | 30 单元：未归一化（被 n 混淆，只作对照） | ✅ |
| **F72** | 0.061 | `a6/cross_unit_spearman.csv`<br>scope=15 单元（原 3 组织）、metric=rho 归一化超出量 vs P · `spearman` | §6 / C2 | 15 单元：归一化后（★ 旧稿误写为 −0.061） | ✅ |
| **F73** | 0.375 | `a6/cross_unit_spearman.csv`<br>scope=15 单元（原 3 组织）、metric=rho 原值 vs P · `spearman` | §6 | 15 单元：未归一化（被 n 混淆） | ✅ |
| **F74** | -0.429 | `a6/cross_unit_spearman.csv`<br>scope=分规则：ruleB（6 数据集） · `spearman` | §6 | 分规则 ruleB：**唯一负值**，支撑「方向不稳」 | ✅ |
| **F75** | 0.657 | `a6/cross_unit_spearman.csv`<br>scope=分规则：markerPDGFRA（6 数据集） · `spearman` | §6 | 分规则 PDGFRA：正侧最大值，与 ruleB 组成 −0.43~+0.66 | ✅ |
| **F81** | 0.882 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=01ff5cf0、rule=ruleA · `floor_med` | 摘要/§1 | 肺 ruleA 的抽样地板中位（n=15） | ✅ |
| **F82** | 0.968 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=05a8c945、rule=ruleA · `floor_med` | 摘要/§1 | 结肠 ruleA 的地板中位（n=285，收窄） | ✅ |
| **F83** | 0.114 | `coupling/reporting_standard/rho_floor_observed_p.csv`<br>dataset=01ff5cf0、rule=ruleA · `halfwidth` | §6 | 肺 ruleA 地板半宽 | ✅ |
| **F84** | 4.21 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=markerCOL1A1 · `ratio_pooled` | 摘要/§2 | 同一阈值 COL1A1>=1 在肺的 ratio（过判 4.2 倍） | ✅ |
| **F85** | 0.603 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `ratio_pooled` | 摘要/§2 | 同一阈值在胰腺的 ratio（漏检 0.60） | ✅ |
| **F86** | 1.038 | `a6/summary_pooled_plus.csv`<br>dataset=05a8c945、rule=markerCOL1A1 · `ratio_pooled` | 摘要/§2 | 同一阈值在结肠的 ratio（几乎无偏） | ✅ |
| **F99** | 0.2701 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleA · `precision_pooled` | 摘要/§2 | 胰腺 ruleA 合并 precision（摘要区间下限，写 0.270） | ✅ |
| **F87** | 1.989 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `comp_true_lfc` | 摘要/§3 | 176078 区室丰度 真实 log2FC（2^ = 3.97×） | ✅ |
| **F88** | 1.534 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `comp_obs_lfc` | 摘要/§3 | 176078 区室丰度 报出 log2FC（2^ = 2.90×） | ✅ |
| **F89** | 0.098 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `ep_true_lfc` | 摘要/§3 | 176078 状态终点 真实 log2FC（2^ = 1.07×） | ✅ |
| **F90** | 0.601 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `ep_obs_lfc` | 摘要/§3 | 176078 状态终点 报出 log2FC（2^ = 1.52×，被放大） | ✅ |
| **F95** | 0.73 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `comp_inflate` | 摘要/§3 交叉核对 | 176078 丰度压缩倍数 = 2^comp_bias；须等于 F88/F87 的倍数比（2.897/3.969 = 0.730） | ✅ |
| **F96** | 0.612 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `comp_inflate` | §3 表 | 198732 丰度压缩倍数（同口径对照） | ✅ |
| **F93** | 3.709 | `coupling/lfc_as_fold.csv`<br>cohort=GSE176078 · `ratio_true` | 摘要/§3 | 176078 真实 comp/ep 比 = 3.969113/1.070035（由 a_coupling_fold.py 换算并自检） | ✅ |
| **F94** | 1.91 | `coupling/lfc_as_fold.csv`<br>cohort=GSE176078 · `ratio_obs` | 摘要/§3 | 176078 报出 comp/ep 比 = 2.896575/1.516718（被削到 1.91） | ✅ |
| **F97** | 2.816 | `coupling/lfc_as_fold.csv`<br>cohort=GSE198732 · `ratio_true` | §3 表 | 198732 真实 comp/ep 比 | ✅ |
| **F98** | 1.316 | `coupling/lfc_as_fold.csv`<br>cohort=GSE198732 · `ratio_obs` | §3 表 | 198732 报出 comp/ep 比（被削到 1.32） | ✅ |
| **F80** | 0.935 | `dilution/n_sensitivity.csv`<br>subset=n=23  作者 CAF ≥20（主口径） · `rho_endpoint` | §1 注 | 176078 主口径 n=23 的 rho（供『n 敏感性』表） | ✅ |
| **F199** | 0.9792 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE176078、rule=ruleA · `ceil_med` | §2.3 | GSE176078 ruleA 端点抽样参考中位（23 供者） | ✅ |
| **F200** | 0.9486 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE176078、rule=ruleA · `ceil_lo` | §2.3 | GSE176078 ruleA 参考区间下界（实测 0.935 在区间下方） | ✅ |
| **F201** | 0.9931 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE176078、rule=ruleA · `ceil_hi` | §2.3 | GSE176078 ruleA 参考区间上界 | ✅ |
| **F202** | 0.9474 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE198732、rule=ruleA · `ceil_med` | §2.3 | GSE198732 ruleA 端点抽样参考中位（26 供者） | ✅ |
| **F203** | 0.8879 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE198732、rule=ruleA · `ceil_lo` | §2.3 | GSE198732 ruleA 参考区间下界（实测 0.899 在区间内） | ✅ |
| **F204** | 0.9774 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=GSE198732、rule=ruleA · `ceil_hi` | §2.3 | GSE198732 ruleA 参考区间上界 | ✅ |
| **F205** | 0.9749 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=CZI_TNBC101、rule=ruleA · `ceil_lo` | §2.3 | CZI ruleA 参考区间下界（实测 0.929 在其下方） | ✅ |
| **F206** | 0.9765 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=05a8c945、rule=ruleA · `ceil_hi` | §2.3 | 结肠 ruleA 参考区间上界（实测 0.983 在其上方） | ✅ |
| **F207** | 19.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_below · `value` | §2.3 | 30 单元中观测 rho 低于参考区间下界 | ✅ |
| **F208** | 9.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_inside · `value` | §2.3 | 30 单元中观测 rho 落在参考区间内 | ✅ |
| **F209** | 2.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_above · `value` | §2.3 | 30 单元中观测 rho 高于参考区间上界（colon ruleA、CZI ruleC） | ✅ |
| **F210** | 3.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_ruleA_below · `value` | §2.3 | 六队列 ruleA 中低于参考区间下界的个数（lung, CZI, GSE176078） | ✅ |
| **F211** | 2.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_ruleA_inside · `value` | §2.3 | 六队列 ruleA 中落在参考区间内的个数（pancreas, GSE198732） | ✅ |
| **F212** | 1.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=floor_ruleA_above · `value` | §2.3 | 六队列 ruleA 中高于参考区间上界的个数（colon） | ✅ |
| **F213** | 0.3888 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `ep_bias` | §2.5 | GSE198732 实测状态偏差 +0.389 log2（与 Fig.4d 绿星一致） | ✅ |
| **F214** | 0.5033 | `coupling/empirical_coupling.csv`<br>cohort=GSE176078 · `ep_bias` | §2.5 | GSE176078 实测状态偏差 +0.503 log2（Fig.4d 蓝星） | ✅ |
| **F215** | 0.0078 | `coupling/reporting_standard/parity_bound.csv`<br>metric=ep_bias_inside_max_abs · `value` | §2.5 | 同质模拟中 |β|≤ln(1/μ̄) 内 ep_bias 绝对值最大（正文写 0.008） | ✅ |
| **F216** | 5.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=over_parity_gse198732_ruleA · `value` | §2.5 | GSE198732 ruleA 中 called/author>1 的样本数（5/26） | ✅ |
| **F217** | 1.6719 | `coupling/reporting_standard/support_metrics.csv`<br>metric=max_ratio_gse198732_ruleA · `value` | §2.5 | GSE198732 ruleA 最大 called/author（RM142；正文写 1.67-fold） | ✅ |
| **F218** | 709.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=n_screened · `value` | Methods 4.1 | 六队列筛查总数（709→390） | ✅ |
| **F219** | 390.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=n_retained · `value` | Methods 4.1 | 主矩阵保留供者数 | ✅ |
| **F220** | 319.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=n_excluded · `value` | Methods 4.1 | 排除总数（3+8+303+3+2） | ✅ |
| **F221** | 3.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=excluded_lung · `value` | Methods 4.1 | 肺排除 3 | ✅ |
| **F222** | 8.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=excluded_pancreas · `value` | Methods 4.1 | 胰腺排除 8 | ✅ |
| **F223** | 303.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=excluded_colon · `value` | Methods 4.1 | 结肠排除 303 | ✅ |
| **F224** | 3.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=excluded_gse176078 · `value` | Methods 4.1 | GSE176078 排除 3（参考成纤维<20） | ✅ |
| **F225** | 2.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=excluded_gse198732 · `value` | Methods 4.1 | GSE198732 排除 2（QC 后 <300 细胞） | ✅ |
| **F226** | 8.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=gse176078_cid3941_fib · `value` | Methods 4.1 | CID3941 参考成纤维 8 | ✅ |
| **F227** | 15.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=gse176078_cid3948_fib · `value` | Methods 4.1 | CID3948 参考成纤维 15 | ✅ |
| **F228** | 13.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=gse176078_cid4513_fib · `value` | Methods 4.1 | CID4513 参考成纤维 13 | ✅ |
| **F229** | 110.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=gse198732_rm172_cells · `value` | Methods 4.1 | RM172 QC 后细胞 110 | ✅ |
| **F230** | 171.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=gse198732_rm176_cells · `value` | Methods 4.1 | RM176 QC 后细胞 171 | ✅ |
| **F231** | 704.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=per_donor_rows · `value` | Methods 4.1/5.1 | S1 行数 = 390 + 314 | ✅ |
| **F232** | 314.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=per_donor_skipped_rows · `value` | Methods 4.1 | S1 跳过行（三 CELLxGENE 队列） | ✅ |
| **F233** | 1459.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=identity_rows · `value` | §2.4 | 恒等式表行数（312×5−101） | ✅ |
| **F234** | 312.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=identity_donors · `value` | §2.4 | 恒等式表供者数（三 CELLxGENE 队列） | ✅ |
| **F235** | 101.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=identity_missing_pairs · `value` | §2.4 | 缺失 donor×rule 组合 101 | ✅ |
| **F236** | 132.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=r2_rows · `value` | Methods 4.1 | 第三界标定表行数（27×5−3） | ✅ |
| **F237** | 27.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=r2_donors · `value` | Methods 4.1 | 第三界标定表供者数 | ✅ |
| **F238** | 3.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=r2_missing_pairs · `value` | Methods 4.1 | 缺失 ruleB 的供者 3 | ✅ |
| **F239** | 18.00 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `n_donors` | Methods 4.1 | 肺 a7 配对口径供者 18（主矩阵 15） | ✅ |
| **F240** | 18.00 | `a7/a7_summary.csv`<br>dataset=01ff5cf0 · `n_pairs` | Methods 4.1 | 肺 a7 配对数 18 | ✅ |
| **F241** | 535.00 | `a7/a7_summary.csv`<br>dataset=05a8c945 · `n_donors` | Methods 4.1 | 结肠 a7 配对口径供者 535（主矩阵 285） | ✅ |
| **F242** | 371.00 | `a7/a7_summary.csv`<br>dataset=05a8c945 · `n_pairs` | Methods 4.1 | 结肠 a7 配对数 371 | ✅ |
| **F243** | 19.00 | `a7/a7_summary.csv`<br>dataset=31f657dc · `n_donors` | Methods 4.1 | 胰腺 a7 配对口径供者 19（主矩阵 12） | ✅ |
| **F244** | 14.00 | `a7/a7_summary.csv`<br>dataset=31f657dc · `n_pairs` | Methods 4.1 | 胰腺 a7 配对数 14 | ✅ |
| **F245** | 0.6453 | `a6/summary_pooled_plus.csv`<br>dataset=GSE198732、rule=ruleA · `recall_pooled` | §2.4 | GSE198732 ruleA 合并 recall（正文写 0.645；FN>0，d 简化式不适用） | ✅ |
| **F246** | 5140.00 | `a6/summary_pooled_plus.csv`<br>dataset=GSE198732、rule=ruleA · `fn` | §2.4 | GSE198732 ruleA 漏检细胞数 FN | ✅ |
| **F247** | 132.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=purity_calib_rows · `value` | Methods 4.3 | 标定组合数（r2_donors，132 = 27×5−3） | ✅ |
| **F248** | 18.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=purity_ge_0.5 · `value` | Methods 4.3/§3.3 | 独立面板纯度 purInd（purity_outInd）≥0.5 的组合数 | ✅ |
| **F249** | 18.00 | `coupling/reporting_standard/support_metrics.csv`<br>metric=purity_ge_0.5_prec_lt_0.5 · `value` | Methods 4.3/§3.3 | purInd ≥0.5 的 18 个组合中 precision<0.5 的仍为 18 个（18/18） | ✅ |
| **F250** | 0.15 | `coupling/reporting_standard/support_metrics.csv`<br>metric=purity_threshold_low · `value` | Methods 4.3 | D2 单阈值 / D3 三档下界（采用值） | ✅ |
| **F251** | 0.50 | `coupling/reporting_standard/support_metrics.csv`<br>metric=purity_threshold_high · `value` | Methods 4.3/Fig.6a | D3 判不合格电平（D2 不使用） | ✅ |
| **F252** | 0.85 | `coupling/reporting_standard/support_metrics.csv`<br>metric=rho_pass_line · `value` | Methods 4.3 | 约定通过线 rho = 0.85（定义值） | ✅ |
| **F253** | 0.60 | `coupling/reporting_standard/support_metrics.csv`<br>metric=usable_precision_line · `value` | Methods 4.3 | 可用 precision 线 0.60（Figs. 1b/2/5c；四象限所用） | ✅ |
| **F254** | 0.75 | `coupling/reporting_standard/support_metrics.csv`<br>metric=standard_target · `value` | Methods 4.3 | 报告标准目标 precision/recall ≥ 0.75（哨兵推导） | ✅ |
| **F255** | 30.00 | `a8/decision_metrics.csv`<br>metric=n_units · `value` | 投稿前评估（a8） | 决策表单元数（6 队列 × 5 规则） | ✅ |
| **F256** | 20.00 | `a8/decision_metrics.csv`<br>metric=rho_pass_n · `value` | 投稿前评估（a8） | endpoint rho ≥ 0.85 的单元数（30 单元中） | ✅ |
| **F257** | 10.00 | `a8/decision_metrics.csv`<br>metric=rho_fail_n · `value` | 投稿前评估（a8） | endpoint rho < 0.85 的单元数 | ✅ |
| **F258** | 25.00 | `a8/decision_metrics.csv`<br>metric=precision_usable_n · `value` | 投稿前评估（a8） | pooled precision ≥ 0.60 的单元数 | ✅ |
| **F259** | 5.00 | `a8/decision_metrics.csv`<br>metric=precision_low_n · `value` | 投稿前评估（a8） | pooled precision < 0.60（可用线以下）的单元数 | ✅ |
| **F260** | 18.00 | `a8/decision_metrics.csv`<br>metric=pass_pass_n · `value` | 投稿前评估（a8） | rho 过线且 precision 达标的单元数（与 F159 同源重算） | ✅ |
| **F261** | 2.00 | `a8/decision_metrics.csv`<br>metric=pass_fail_n · `value` | 投稿前评估（a8） | rho 过线而 precision < 0.60 的单元数（漏放；与 F160 同源重算；胰腺 ruleB、GSE176078 markerCOL1A1） | ✅ |
| **F262** | 7.00 | `a8/decision_metrics.csv`<br>metric=fail_pass_n · `value` | 投稿前评估（a8） | rho 未过线而 precision ≥ 0.60 的单元数（误排除；与 F161 同源重算） | ✅ |
| **F263** | 3.00 | `a8/decision_metrics.csv`<br>metric=fail_fail_n · `value` | 投稿前评估（a8） | rho 未过线且 precision < 0.60 的单元数（与 F162 同源重算） | ✅ |
| **F264** | 0.40 | `a8/decision_metrics.csv`<br>metric=pass_rate_among_low · `value` | 投稿前评估（a8） | precision<0.60 的 5 个单元中 rho 过线的比例（2/5，漏放率） | ✅ |
| **F265** | 0.28 | `a8/decision_metrics.csv`<br>metric=fail_rate_among_usable · `value` | 投稿前评估（a8） | precision≥0.60 的 25 个单元中 rho 未过线的比例（7/25，误排除率） | ✅ |
| **F266** | 0.30 | `a8/decision_metrics.csv`<br>metric=disagreement_rate · `value` | 投稿前评估（a8） | 两条线判定不一致的单元占比（9/30） | ✅ |
| **F267** | 17.00 | `a8/decision_metrics.csv`<br>metric=comp_rho_pass_n · `value` | 投稿前评估（a8） | 区室占比口径 rho ≥ 0.85 的单元数（敏感性） | ✅ |
| **F268** | 1.00 | `a8/decision_metrics.csv`<br>metric=comp_pass_fail_n · `value` | 投稿前评估（a8） | 区室占比口径：rho 过线而 precision < 0.60（漏放） | ✅ |
| **F269** | 9.00 | `a8/decision_metrics.csv`<br>metric=comp_fail_pass_n · `value` | 投稿前评估（a8） | 区室占比口径：rho 未过线而 precision ≥ 0.60（误排除） | ✅ |
| **F270** | 4.00 | `a8/decision_metrics.csv`<br>metric=comp_fail_fail_n · `value` | 投稿前评估（a8） | 区室占比口径：rho 未过线且 precision < 0.60 | ✅ |
| **F271** | 0.20 | `a8/decision_metrics.csv`<br>metric=comp_pass_rate_among_low · `value` | 投稿前评估（a8） | 区室占比口径漏放率（1/5） | ✅ |
| **F272** | 0.36 | `a8/decision_metrics.csv`<br>metric=comp_fail_rate_among_usable · `value` | 投稿前评估（a8） | 区室占比口径误排除率（9/25） | ✅ |
| **F273** | 0.3333 | `a8/decision_metrics.csv`<br>metric=comp_disagreement_rate · `value` | 投稿前评估（a8） | 区室占比口径不一致率（10/30） | ✅ |
| **F279** | 0.80 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.8 · `threshold` | 投稿前评估（a8） | rho 工作线敏感性下档（endpoint 口径） | ✅ |
| **F280** | 0.90 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.9 · `threshold` | 投稿前评估（a8） | rho 工作线敏感性上档（endpoint 口径） | ✅ |
| **F274** | 3.00 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.8 · `pass_fail_n` | 投稿前评估（a8） | rho≥0.80 时 precision<0.60 而过分（漏放）的单元数 | ✅ |
| **F275** | 0.60 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.8 · `pass_rate_among_low` | 投稿前评估（a8） | rho≥0.80 时的漏放率（3/5） | ✅ |
| **F276** | 12.00 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.9 · `fail_pass_n` | 投稿前评估（a8） | rho≥0.90 时 precision≥0.60 而不过线（误排除）的单元数 | ✅ |
| **F277** | 0.48 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.9 · `fail_rate_among_usable` | 投稿前评估（a8） | rho≥0.90 时的误排除率（12/25） | ✅ |
| **F278** | 0.4667 | `a8/threshold_sensitivity.csv`<br>rho_definition=endpoint、threshold=0.9 · `disagreement_rate` | 投稿前评估（a8） | rho≥0.90 时两线不一致率（14/30） | ✅ |
| **F281** | 10.00 | `a8/threshold_sensitivity.csv`<br>rho_definition=comp、threshold=0.9 · `fail_pass_n` | 投稿前评估（a8） | 区室占比口径 rho≥0.90 时误排除的单元数 | ✅ |
| **F282** | 0.2372 | `a9/cohort_level.csv`<br>dataset=ALL · `pearson_r` | §2.5 | 30 单元总体 Pearson r（描述性） | ✅ |
| **F283** | 0.1996 | `a9/cohort_level.csv`<br>dataset=ALL · `spearman_rho` | §2.5 | 30 单元总体 Spearman rho（描述性） | ✅ |
| **F284** | 0.9525 | `a9/cohort_level.csv`<br>dataset=01ff5cf0 · `pearson_r` | §2.5 | 肺队列 5 单元的 Pearson r（逐队列最高） | ✅ |
| **F285** | -0.4527 | `a9/cohort_level.csv`<br>dataset=31f657dc · `pearson_r` | §2.5 | 胰腺队列 5 单元的 Pearson r（逐队列最低） | ✅ |
| **F286** | 0.0207 | `a9/leave_one_out.csv`<br>kind=drop_cohort、dropped=01ff5cf0 · `pearson_r` | §2.5 | 留一队列（去掉肺）后的 Pearson r（LOCO 最低） | ✅ |
| **F287** | 0.5458 | `a9/leave_one_out.csv`<br>kind=drop_cohort、dropped=31f657dc · `pearson_r` | §2.5 | 留一队列（去掉胰腺）后的 Pearson r（LOCO 最高） | ✅ |
| **F288** | 0.0243 | `a9/leave_one_out.csv`<br>kind=drop_rule、dropped=markerCOL1A1 · `pearson_r` | §2.5 | 留一规则（去掉 markerCOL1A1）后的 Pearson r（留一规则最低） | ✅ |
| **F289** | 0.3683 | `a9/leave_one_out.csv`<br>kind=drop_rule、dropped=ruleB · `pearson_r` | §2.5 | 留一规则（去掉 ruleB）后的 Pearson r（留一规则最高） | ✅ |
| **F290** | -0.1436 | `a9/bootstrap.csv`<br>scheme=naive_unit · `ci_lo` | §2.5 | 朴素单元 bootstrap 95%CI 下界（20,000 次，seed 0） | ✅ |
| **F291** | 0.6445 | `a9/bootstrap.csv`<br>scheme=naive_unit · `ci_hi` | §2.5 | 朴素单元 bootstrap 95%CI 上界 | ✅ |
| **F292** | -0.1825 | `a9/bootstrap.csv`<br>scheme=cluster_cohort · `ci_lo` | §2.5 | 按队列整块重抽（cluster bootstrap）95%CI 下界 | ✅ |
| **F293** | 0.7633 | `a9/bootstrap.csv`<br>scheme=cluster_cohort · `ci_hi` | §2.5 | 按队列整块重抽（cluster bootstrap）95%CI 上界 | ✅ |
| **F294** | 285.00 | `a9/donor_weight.csv`<br>dataset=05a8c945 · `n_donors` | §2.5 | 结肠队列供者数（6 队列共 390） | ✅ |
| **F295** | 0.7308 | `a9/donor_weight.csv`<br>dataset=05a8c945 · `share` | §2.5 | 结肠供者占全部供者的比例（285/390） | ✅ |
| **F296** | 0.269 | `a9/donor_weight.csv`<br>dataset=05a8c945 · `weighted_pearson_r` | §2.5 | 按供者数加权的 Pearson r（敏感性） | ✅ |
| **F297** | 0.5744 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.05 · `rho_median` | §2.3 | ICC=0.05 时胰腺抽样参考中位 rho（敏感性） | ✅ |
| **F298** | 0.6143 | `a10/overdispersion_sensitivity.csv`<br>dataset=01ff5cf0、icc=0.05 · `rho_median` | §2.3 | ICC=0.05 时肺抽样参考中位 rho（敏感性） | ✅ |
| **F299** | 0.8726 | `a10/overdispersion_sensitivity.csv`<br>dataset=05a8c945、icc=0.05 · `rho_median` | §2.3 | ICC=0.05 时结肠抽样参考中位 rho（敏感性） | ✅ |
| **F300** | 0.3961 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.05 · `halfwidth` | §2.3 | ICC=0.05 时胰腺抽样参考半宽（敏感性） | ✅ |
| **F301** | 0.3215 | `a10/overdispersion_sensitivity.csv`<br>dataset=01ff5cf0、icc=0.05 · `halfwidth` | §2.3 | ICC=0.05 时肺抽样参考半宽（敏感性） | ✅ |
| **F302** | 0.7113 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.01 · `rho_median` | §2.3 | ICC=0.01 时胰腺抽样参考中位 rho（轻度过离散） | ✅ |
| **F303** | 0.5029 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.1 · `rho_median` | §2.3 | ICC=0.10 时胰腺抽样参考中位 rho（较强过离散） | ✅ |
| **F304** | 0.05 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.05 · `icc` | §2.3 | 过离散敏感性中档 ICC | ✅ |
| **F305** | 0.01 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.01 · `icc` | §2.3 | 过离散敏感性低档 ICC | ✅ |
| **F306** | 0.10 | `a10/overdispersion_sensitivity.csv`<br>dataset=31f657dc、icc=0.1 · `icc` | §2.3 | 过离散敏感性高档 ICC | ✅ |
| **F307** | 0.70 | `a11/literature_cutoffs.csv`<br>record_id=scmap_cluster · `cutoff_value` | §1/Methods 4.3 | scmap-cluster 默认相似度阈值 0.7（簇级投影） | ✅ |
| **F308** | 0.50 | `a11/literature_cutoffs.csv`<br>record_id=scmap_cell · `cutoff_value` | §1/Methods 4.3 | scmap-cell 默认相似度阈值 0.5（细胞级投影） | ✅ |
| **F309** | 0.40 | `a11/literature_cutoffs.csv`<br>record_id=clustifyr_cutoff_04 · `cutoff_value` | §1/Methods 4.3 | clustifyr 推荐最小相关阈值下值 0.4 | ✅ |
| **F310** | 0.50 | `a11/literature_cutoffs.csv`<br>record_id=clustifyr_cutoff_05 · `cutoff_value` | §1/Methods 4.3 | clustifyr 推荐最小相关阈值上值 0.5 | ✅ |
| **F311** | 0.80 | `a11/literature_cutoffs.csv`<br>record_id=clustifyr_relative · `cutoff_value` | §1/Methods 4.3 | clustifyr 相对阈值乘数 0.8（非绝对通过线） | ✅ |
| **F312** | -0.2314 | `a6/rho_comp_plus.csv`<br>dataset=31f657dc、rule=markerPDGFRA · `rho_endpoint` | 摘要/§2.1 | 全 30 单元 endpoint rho 最小值（胰腺 PDGFRA 阈值） | ✅ |
| **F313** | 0.9975 | `a6/rho_comp_plus.csv`<br>dataset=CZI_TNBC101、rule=ruleC · `rho_endpoint` | 摘要/§2.1 | 全 30 单元 endpoint rho 最大值（CZI_TNBC101 簇级 bulk 相关） | ✅ |
| **F314** | 0.1348 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleB · `precision_pooled` | 摘要/§2.1 | 全 30 单元 pooled precision 最小值（胰腺簇级门控） | ✅ |
| **F315** | 0.9876 | `a6/summary_pooled_plus.csv`<br>dataset=CZI_TNBC101、rule=ruleC · `precision_pooled` | 摘要/§2.1 | 全 30 单元 pooled precision 最大值（CZI_TNBC101 簇级 bulk 相关） | ✅ |
| **F316** | 0.99 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `rho_pass` | 图 S1 图注 | 零效应队列（漏检结构，β=−0.35）rho 过线率（n=300） | ✅ |
| **F317** | 0.85 | `coupling/null_fpr.csv`<br>cohort=GSE176078、beta=-0.35 · `rho_pass` | 图 S1 图注 | 零效应队列（过判结构，β=−0.35）rho 过线率（n=300） | ✅ |
| **F318** | 0.0467 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `fpr_ep` | 图 S1 图注 | 同队列终点检验拒绝率（名义 5%） | ✅ |
| **F319** | 0.0767 | `coupling/null_fpr.csv`<br>cohort=GSE176078、beta=0.0 · `fpr_ep` | 图 S1 图注 | 过判结构 β=0 的终点检验拒绝率（全表上端 7.7%） | ✅ |
| **F320** | 0.0033 | `coupling/null_fpr.csv`<br>cohort=GSE176078、beta=-0.5 · `fpr_ep` | 图 S1 图注 | 过判结构 β=−0.5 的终点检验拒绝率（全表下端 0.3%） | ✅ |
| **F400** | 225177.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_obs` | §2.7/Methods 4.7 | KPMP 肾 scRNA v1.5 细胞数 | ✅ |
| **F401** | 30635.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_vars` | Methods 4.7 | KPMP 基因数 | ✅ |
| **F402** | 77.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_donors_total` | §2.7 | KPMP 供者总数 | ✅ |
| **F403** | 165057.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_target_total` | §2.7 | KPMP 目标（上皮）细胞数 | ✅ |
| **F404** | 73.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_ok` | §2.7/摘要 | KPMP 通过 ≥20 目标 / ≥100 非目标门槛的供者数 | ✅ |
| **F405** | 4.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=KPMP_scRNA_v1.5 · `n_skipped` | §2.7 | KPMP 因门槛跳过的供者数 | ✅ |
| **F406** | 1248980.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_obs` | §2.7/Methods 4.7 | OneK1K PBMC 细胞数 | ✅ |
| **F407** | 35528.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_vars` | Methods 4.7 | OneK1K 基因数 | ✅ |
| **F408** | 981.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_donors_total` | §2.7 | OneK1K 供者总数 | ✅ |
| **F409** | 884454.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_target_total` | §2.7 | OneK1K 目标（T 细胞）细胞数 | ✅ |
| **F410** | 975.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_ok` | §2.7/摘要 | OneK1K 通过门槛的供者数 | ✅ |
| **F411** | 6.00 | `lineage2/summary_lineage2_scale.csv`<br>dataset=OneK1K · `n_skipped` | §2.7 | OneK1K 因门槛跳过的供者数 | ✅ |
| **F412** | 0.8788 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `rho_endpoint` | §2.7/Table 3 | KPMP ruleA 终点 rho（主终点 LRP2） | ✅ |
| **F413** | 0.4277 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `rho_comp` | §2.7/Table 3 | KPMP ruleA 区室占比 rho | ✅ |
| **F414** | 0.997 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `pooled_precision` | §2.7/Table 3 | KPMP ruleA 合并 precision（全 10 单元最高） | ✅ |
| **F415** | 0.6723 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `pooled_recall` | §2.7/Table 3 | KPMP ruleA 合并 recall（pooled 供者集含 called=0） | ✅ |
| **F416** | 0.6743 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `pooled_ratio` | §2.7/Table 3 | KPMP ruleA 合并调用比 | ✅ |
| **F417** | 0.6854 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `rho_endpoint` | §2.7/Table 3 | KPMP ruleB 终点 rho（全 10 单元最低） | ✅ |
| **F418** | 0.5119 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `rho_comp` | §2.7/Table 3 | KPMP ruleB 区室占比 rho | ✅ |
| **F419** | 0.9933 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `pooled_precision` | §2.7/Table 3 | KPMP ruleB 合并 precision | ✅ |
| **F420** | 0.8682 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `pooled_recall` | §2.7/Table 3 | KPMP ruleB 合并 recall（KPMP 最高） | ✅ |
| **F421** | 0.8741 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `pooled_ratio` | §2.7/Table 3 | KPMP ruleB 合并调用比 | ✅ |
| **F422** | 0.7848 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `rho_endpoint` | §2.7/Table 3 | KPMP ruleC 终点 rho（60 位供者；13 位 called=0） | ✅ |
| **F423** | 0.2304 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `rho_comp` | §2.7/Table 4 | KPMP ruleC 区室占比 rho（全部 73 位保留供者，含 13 位零调用；v43） | ✅ |
| **F424** | 0.9893 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `pooled_precision` | §2.7/Table 3 | KPMP ruleC 合并 precision | ✅ |
| **F425** | 0.6116 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `pooled_recall` | §2.7/Table 3 | KPMP ruleC 合并 recall（73 位供者，含 13 位 called=0） | ✅ |
| **F426** | 0.6183 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `pooled_ratio` | §2.7/Table 3 | KPMP ruleC 合并调用比 | ✅ |
| **F427** | 60.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `n_donors_rho` | §2.7 | KPMP ruleC 进入 rho 的供者数（called=0 的 13 位两列 endpoint 无定义） | ✅ |
| **F428** | 13.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `donors_called_zero` | §2.7 | KPMP ruleC 未判出任何细胞的供者数 | ✅ |
| **F429** | 0.9248 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `rho_endpoint` | §2.7/Table 3 | KPMP ruleD（EPCAM 单标记）终点 rho | ✅ |
| **F430** | 0.6064 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `rho_comp` | §2.7/Table 3 | KPMP ruleD 区室占比 rho（KPMP 最高，仍低于 0.85） | ✅ |
| **F431** | 0.9914 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `pooled_precision` | §2.7/Table 3 | KPMP ruleD 合并 precision | ✅ |
| **F432** | 0.5665 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `pooled_recall` | §2.7/Table 3 | KPMP ruleD 合并 recall | ✅ |
| **F433** | 0.5715 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `pooled_ratio` | §2.7/Table 3 | KPMP ruleD 合并调用比 | ✅ |
| **F434** | 0.9291 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `rho_endpoint` | §2.7/Table 3 | KPMP ruleE（KRT8 单标记）终点 rho（KPMP 最高） | ✅ |
| **F435** | 0.16 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `rho_comp` | §2.7/Table 3 | KPMP ruleE 区室占比 rho（全 10 单元最低） | ✅ |
| **F436** | 0.9862 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `pooled_precision` | §2.7/Table 3 | KPMP ruleE 合并 precision（KPMP 最低） | ✅ |
| **F437** | 0.3728 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `pooled_recall` | §2.7/Table 3 | KPMP ruleE 合并 recall（全 10 单元最低） | ✅ |
| **F438** | 0.3781 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `pooled_ratio` | §2.7/Table 3 | KPMP ruleE 合并调用比（全 10 单元最低） | ✅ |
| **F439** | 0.9707 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `rho_endpoint2` | §2.7/Table 3 | KPMP ruleA 敏感性终点（VCAM1）rho | ✅ |
| **F440** | 0.8778 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleB · `rho_endpoint2` | §2.7/Table 3 | KPMP ruleB 敏感性终点 rho | ✅ |
| **F441** | 0.8577 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `rho_endpoint2` | §2.7/Table 3 | KPMP ruleC 敏感性终点 rho（主终点 0.785 未过线、此处过线） | ✅ |
| **F442** | 0.9583 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleD · `rho_endpoint2` | §2.7/Table 3 | KPMP ruleD 敏感性终点 rho | ✅ |
| **F443** | 0.9696 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleE · `rho_endpoint2` | §2.7/Table 3 | KPMP ruleE 敏感性终点 rho | ✅ |
| **F444** | 0.9896 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `rho_endpoint` | §2.7/Table 3 | OneK1K ruleA 终点 rho（主终点 IL7R；全 10 单元最高） | ✅ |
| **F445** | 0.9058 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `rho_comp` | §2.7/Table 3 | OneK1K ruleA 区室占比 rho（全 10 单元唯一过 0.85） | ✅ |
| **F446** | 0.9905 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `pooled_precision` | §2.7/Table 3 | OneK1K ruleA 合并 precision | ✅ |
| **F447** | 0.9184 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `pooled_recall` | §2.7/Table 3 | OneK1K ruleA 合并 recall | ✅ |
| **F448** | 0.9273 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `pooled_ratio` | §2.7/Table 3 | OneK1K ruleA 合并调用比 | ✅ |
| **F449** | 0.9413 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `rho_endpoint` | §2.7/Table 3 | OneK1K ruleB 终点 rho（974 位供者；1 位 called=0） | ✅ |
| **F450** | 0.8411 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `rho_comp` | §2.7/Table 3 | OneK1K ruleB 区室占比 rho | ✅ |
| **F451** | 0.9752 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `pooled_precision` | §2.7/Table 3 | OneK1K ruleB 合并 precision | ✅ |
| **F452** | 0.9566 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `pooled_recall` | §2.7/Table 3 | OneK1K ruleB 合并 recall | ✅ |
| **F453** | 0.9809 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `pooled_ratio` | §2.7/Table 3 | OneK1K ruleB 合并调用比 | ✅ |
| **F454** | 974.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `n_donors_rho` | §2.7 | OneK1K ruleB 进入 rho 的供者数 | ✅ |
| **F455** | 1.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `donors_called_zero` | §2.7 | OneK1K ruleB 未判出任何细胞的供者数 | ✅ |
| **F456** | 0.7812 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `rho_endpoint` | §2.7/Table 3 | OneK1K ruleC 终点 rho（OneK1K 最低） | ✅ |
| **F457** | 0.513 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `rho_comp` | §2.7/Table 3 | OneK1K ruleC 区室占比 rho（OneK1K 最低） | ✅ |
| **F458** | 0.7487 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `pooled_precision` | §2.7/Table 3 | OneK1K ruleC 合并 precision（全 10 单元最低） | ✅ |
| **F459** | 0.9992 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `pooled_recall` | §2.7/Table 3 | OneK1K ruleC 合并 recall（全 10 单元最高） | ✅ |
| **F460** | 1.3347 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `pooled_ratio` | §2.7/Table 3 | OneK1K ruleC 合并调用比（全 10 单元唯一 >1） | ✅ |
| **F461** | 0.9685 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `rho_endpoint` | §2.7/Table 3 | OneK1K ruleD（CD3D 单标记）终点 rho | ✅ |
| **F462** | 0.7558 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `rho_comp` | §2.7/Table 3 | OneK1K ruleD 区室占比 rho | ✅ |
| **F463** | 0.9478 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `pooled_precision` | §2.7/Table 3 | OneK1K ruleD 合并 precision | ✅ |
| **F464** | 0.8001 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `pooled_recall` | §2.7/Table 3 | OneK1K ruleD 合并 recall | ✅ |
| **F465** | 0.8442 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `pooled_ratio` | §2.7/Table 3 | OneK1K ruleD 合并调用比 | ✅ |
| **F466** | 0.9022 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `rho_endpoint` | §2.7/Table 3 | OneK1K ruleE（CD3E 单标记）终点 rho | ✅ |
| **F467** | 0.5396 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `rho_comp` | §2.7/Table 3 | OneK1K ruleE 区室占比 rho | ✅ |
| **F468** | 0.9144 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `pooled_precision` | §2.7/Table 3 | OneK1K ruleE 合并 precision（OneK1K 最低） | ✅ |
| **F469** | 0.7424 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `pooled_recall` | §2.7/Table 3 | OneK1K ruleE 合并 recall（OneK1K 最低） | ✅ |
| **F470** | 0.812 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `pooled_ratio` | §2.7/Table 3 | OneK1K ruleE 合并调用比 | ✅ |
| **F471** | 0.99 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleA · `rho_endpoint2` | §2.7/Table 3 | OneK1K ruleA 敏感性终点（GZMB）rho（全 10 单元最高） | ✅ |
| **F472** | 0.8846 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `rho_endpoint2` | §2.7/Table 3 | OneK1K ruleB 敏感性终点 rho | ✅ |
| **F473** | 0.7979 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleC · `rho_endpoint2` | §2.7/Table 3 | OneK1K ruleC 敏感性终点 rho（全 10 单元最低） | ✅ |
| **F474** | 0.9792 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleD · `rho_endpoint2` | §2.7/Table 3 | OneK1K ruleD 敏感性终点 rho | ✅ |
| **F475** | 0.9071 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleE · `rho_endpoint2` | §2.7/Table 3 | OneK1K ruleE 敏感性终点 rho | ✅ |
| **F476** | 3.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=KPMP_scRNA_v1.5 · `n_pass_rho_endpoint` | §2.7/摘要 | KPMP 5 单元中终点 rho≥0.85 的单元数 | ✅ |
| **F477** | 4.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=OneK1K · `n_pass_rho_endpoint` | §2.7/摘要 | OneK1K 5 单元中终点 rho≥0.85 的单元数 | ✅ |
| **F478** | 7.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `n_pass_rho_endpoint` | §2.7/摘要 | 10 单元中终点 rho≥0.85 的单元数 | ✅ |
| **F479** | 0.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=KPMP_scRNA_v1.5 · `n_pass_rho_comp` | §2.7/摘要 | KPMP 5 单元中区室占比 rho≥0.85 的单元数 | ✅ |
| **F480** | 1.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=OneK1K · `n_pass_rho_comp` | §2.7/摘要 | OneK1K 5 单元中区室占比 rho≥0.85 的单元数 | ✅ |
| **F481** | 1.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `n_pass_rho_comp` | §2.7/摘要 | 10 单元中区室占比 rho≥0.85 的单元数 | ✅ |
| **F482** | 10.00 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `n_pass_precision` | §2.7/摘要 | 10 单元中 pooled precision≥0.60 的单元数 | ✅ |
| **F483** | 0.6064 | `lineage2/summary_lineage2_overview.csv`<br>scope=KPMP_scRNA_v1.5 · `rho_comp_max` | §2.7 | KPMP 区室占比 rho 最大值（5 规则均未过线） | ✅ |
| **F484** | 0.513 | `lineage2/summary_lineage2_overview.csv`<br>scope=OneK1K · `rho_comp_min` | §2.7 | OneK1K 区室占比 rho 最小值 | ✅ |
| **F485** | 0.7487 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `pooled_precision_min` | §2.7/摘要 | 10 单元 pooled precision 最小值（OneK1K ruleC） | ✅ |
| **F486** | 0.997 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `pooled_precision_max` | §2.7 | 10 单元 pooled precision 最大值（KPMP ruleA） | ✅ |
| **F487** | 0.7979 | `lineage2/summary_lineage2_overview.csv`<br>scope=ALL · `rho_endpoint2_min` | §2.7 | 10 单元敏感性终点 rho 最小值 | ✅ |
| **F488** | 3.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=KPMP_scRNA_v1.5、rho_def=endpoint · `pass_pass_n` | §2.7 | KPMP 终点口径：rho 过线且 precision 达标的单元数 | ✅ |
| **F489** | 2.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=KPMP_scRNA_v1.5、rho_def=endpoint · `fail_pass_n` | §2.7 | KPMP 终点口径：rho 未过线而 precision 达标（误排除） | ✅ |
| **F490** | 0.40 | `lineage2/decision_lineage2_counts.csv`<br>scope=KPMP_scRNA_v1.5、rho_def=endpoint · `false_exclusion_rate_among_precise` | §2.7 | KPMP 终点口径误排除率（2/5） | ✅ |
| **F491** | 5.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=KPMP_scRNA_v1.5、rho_def=comp · `fail_pass_n` | §2.7 | KPMP 区室占比口径：5 单元全部误排除 | ✅ |
| **F492** | 1.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=KPMP_scRNA_v1.5、rho_def=comp · `false_exclusion_rate_among_precise` | §2.7 | KPMP 区室占比口径误排除率（5/5） | ✅ |
| **F493** | 4.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=OneK1K、rho_def=endpoint · `pass_pass_n` | §2.7 | OneK1K 终点口径 pass_pass 单元数 | ✅ |
| **F494** | 1.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=OneK1K、rho_def=endpoint · `fail_pass_n` | §2.7 | OneK1K 终点口径误排除单元数（ruleC） | ✅ |
| **F495** | 0.20 | `lineage2/decision_lineage2_counts.csv`<br>scope=OneK1K、rho_def=endpoint · `false_exclusion_rate_among_precise` | §2.7 | OneK1K 终点口径误排除率（1/5） | ✅ |
| **F496** | 1.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=OneK1K、rho_def=comp · `pass_pass_n` | §2.7 | OneK1K 区室占比口径 pass_pass 单元数（ruleA） | ✅ |
| **F497** | 4.00 | `lineage2/decision_lineage2_counts.csv`<br>scope=OneK1K、rho_def=comp · `fail_pass_n` | §2.7 | OneK1K 区室占比口径误排除单元数 | ✅ |
| **F498** | 0.30 | `lineage2/decision_lineage2_counts.csv`<br>scope=ALL、rho_def=endpoint · `false_exclusion_rate_among_precise` | §2.7/摘要 | 10 单元终点口径误排除率（3/10） | ✅ |
| **F499** | 0.90 | `lineage2/decision_lineage2_counts.csv`<br>scope=ALL、rho_def=comp · `false_exclusion_rate_among_precise` | §2.7/摘要 | 10 单元区室占比口径误排除率（9/10） | ✅ |
| **F500** | -0.343 | `coupling/beta_bootstrap_ci.csv`<br>cohort=GSE176078 · `ci_lo` | §2.5 | 176078 β̂ 的 95% CI 下端（主方案：重抽内重取中位切分） | ✅ |
| **F501** | 0.007 | `coupling/beta_bootstrap_ci.csv`<br>cohort=GSE176078 · `ci_hi` | §2.5 | 176078 β̂ 的 95% CI 上端（含零） | ✅ |
| **F502** | -0.372 | `coupling/beta_bootstrap_ci.csv`<br>cohort=GSE198732 · `ci_lo` | §2.5 | 198732 β̂ 的 95% CI 下端 | ✅ |
| **F503** | -0.125 | `coupling/beta_bootstrap_ci.csv`<br>cohort=GSE198732 · `ci_hi` | §2.5 | 198732 β̂ 的 95% CI 上端（不含零） | ✅ |
| **F504** | -0.23 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ols_slope` | §2.5/Methods 4.5 | 176078 供者级 log–log OLS 斜率（ln μ 对 ln comp_true） | ✅ |
| **F505** | -0.378 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ols_ci_lo` | §2.5 | 176078 OLS 斜率 bootstrap 95% CI 下端 | ✅ |
| **F506** | -0.044 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ols_ci_hi` | §2.5 | 176078 OLS 斜率 bootstrap 95% CI 上端（不含零） | ✅ |
| **F507** | -0.376 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ols_slope` | §2.5 | 198732 供者级 log–log OLS 斜率 | ✅ |
| **F508** | -0.528 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ols_ci_lo` | §2.5 | 198732 OLS 斜率 bootstrap 95% CI 下端 | ✅ |
| **F509** | -0.274 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ols_ci_hi` | §2.5 | 198732 OLS 斜率 bootstrap 95% CI 上端（不含零） | ✅ |
| **F510** | -0.116 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ts_slope` | §2.5 | 176078 Theil–Sen 稳健斜率 | ✅ |
| **F511** | -0.423 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ts_slope` | §2.5 | 198732 Theil–Sen 稳健斜率 | ✅ |
| **F512** | -0.182 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `beta_q35` | §2.5 | 176078 第 35 百分位切点的 β̂ | ✅ |
| **F513** | -0.197 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `beta_q65` | §2.5 | 176078 第 65 百分位切点的 β̂ | ✅ |
| **F514** | -0.233 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `beta_q35` | §2.5 | 198732 第 35 百分位切点的 β̂ | ✅ |
| **F515** | -0.228 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `beta_q65` | §2.5 | 198732 第 65 百分位切点的 β̂ | ✅ |
| **F516** | -0.316 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ts_ci_lo` | §2.5 | 176078 Theil–Sen 斜率 bootstrap 95% CI 下端 | ✅ |
| **F517** | 0.012 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `ts_ci_hi` | §2.5 | 176078 Theil–Sen 斜率 bootstrap 95% CI 上端（含零） | ✅ |
| **F518** | -0.629 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ts_ci_lo` | §2.5 | 198732 Theil–Sen 斜率 bootstrap 95% CI 下端 | ✅ |
| **F519** | -0.276 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `ts_ci_hi` | §2.5 | 198732 Theil–Sen 斜率 bootstrap 95% CI 上端（不含零） | ✅ |
| **F520** | 0.711 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE176078 · `implied_compression_ols` | §2.5 | 176078 连续斜率隐含的高/低产额比 exp(γ·Δx)（对照实测 0.730 [F95]） | ✅ |
| **F521** | 0.652 | `coupling/continuous_abundance_sensitivity.csv`<br>cohort=GSE198732 · `implied_compression_ols` | §2.5 | 198732 连续斜率隐含的高/低产额比 exp(γ·Δx)（对照实测 0.612 [F96]） | ✅ |
| **F522** | 12.00 | `dilution/sim_input_all26.csv`<br>cohort=GSE176078、sample=GSM5354533 · `tp` | Fig.1b | 最极端一例判出的 924 个细胞中真阳（与作者参考的交集）数；v9 图注改用此号 | ✅ |
| **F523** | 13.00 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=worst_reference · `value` | Fig.1b | 逐样本汇总表最极端一例的作者注释参考细胞数（与 F158 一致；旧值 12 为真阳）；v9 补修由 a_text_support.py 重算 | ✅ |
| **F524** | 16.00 | `a8/decision_metrics.csv`<br>metric=comp_pass_pass_n · `value` | §2.5 | 区室占比口径：rho 过线且 precision 达标同时满足的单元数（16/30；v10 更正 §2.5 原写的 17） | ✅ |
| **F525** | 0.525 | `coupling/r2_calib/r2_units.csv`<br>dataset=31f657dc、rule=ruleA · `off_true_med` | §3.3 | 胰腺 ruleA 标定单元真实非目标率中位（Table S12） | ✅ |
| **F526** | 0.1823 | `coupling/r2_calib/r2_units.csv`<br>dataset=31f657dc、rule=ruleA · `purInd_med` | §3.3 | 胰腺 ruleA 的 purInd 读数中位（对比真实非目标率 0.525，约 2.9 倍低估） | ✅ |
| **F527** | 0.5068 | `coupling/r2_calib/r2_units.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `off_true_med` | §3.3 | 胰腺 markerCOL1A1 标定单元真实非目标率中位（Table S12） | ✅ |
| **F528** | 0.1742 | `coupling/r2_calib/r2_units.csv`<br>dataset=31f657dc、rule=markerCOL1A1 · `purInd_med` | §3.3 | 胰腺 markerCOL1A1 的 purInd 读数中位（约 2.9 倍低估） | ✅ |
| **F529** | 76.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.15 · `n_pass` | §3.3/§4.3 | purInd 在 0.15 阈值下放行的供者×规则组合数 | ✅ |
| **F530** | 56.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.15 · `n_flag` | §3.3/§4.3 | purInd 在 0.15 阈值下打掉的供者×规则组合数 | ✅ |
| **F531** | 7.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.15 · `pass_bad_n` | §3.3/§4.3 | purInd 在 0.15 下放行但 precision<0.5 的组合数 | ✅ |
| **F532** | 5.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.15 · `flag_good_n` | §3.3/§4.3 | purInd 在 0.15 下打掉但 precision≥0.5 的组合数 | ✅ |
| **F533** | 40.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.5 · `pass_bad_n` | §3.3 | purInd 在 0.5 下放行但 precision<0.5 的组合数 | ✅ |
| **F534** | 114.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.5 · `n_pass` | §3.3 | purInd 在 0.5 阈值下放行的供者×规则组合数 | ✅ |
| **F535** | 0.00 | `coupling/r2_calib/r2_operational.csv`<br>variant=purInd、t=0.5 · `flag_good_n` | §3.3 | purInd 在 0.5 下打掉但 precision≥0.5 的组合数（0，配合 F248/F249 的 18/18） | ✅ |
| **F536** | 15.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=01ff5cf0 · `n_donors_ok` | §3.3 | 肺队列保留供者数（标定集 27 供者的肺部分） | ✅ |
| **F537** | 12.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=31f657dc · `n_donors_ok` | §3.3 | 胰腺队列保留供者数（标定集 27 供者的胰腺部分） | ✅ |
| **F538** | 15.00 | `a11_hvg/hvg_summary.csv`<br>dataset=01ff5cf0 · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | 肺：15 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F539** | 5.00 | `a11_hvg/hvg_summary.csv`<br>dataset=31f657dc · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | 胰腺：12 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F540** | 194.00 | `a11_hvg/hvg_summary.csv`<br>dataset=05a8c945 · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | 结肠：285 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F541** | 21.00 | `a11_hvg/hvg_summary.csv`<br>dataset=GSE176078 · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | GSE176078：23 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F542** | 26.00 | `a11_hvg/hvg_summary.csv`<br>dataset=GSE198732 · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | GSE198732：26 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F543** | 29.00 | `a11_hvg/hvg_summary.csv`<br>dataset=CZI_TNBC101 · `n_sfrp4_in_hvg` | Additional file 6 / Table S13 | CZI_TNBC101：29 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F544** | 290.00 | `a11_hvg/hvg_summary.csv`<br>dataset=all · `n_sfrp4_in_hvg` | Methods 4.2 | 六个队列合计：390 个供者中 SFRP4 入选高变基因集的供者数 | ✅ |
| **F545** | 390.00 | `a11_hvg/hvg_summary.csv`<br>dataset=all · `n_match_ruleB` | Methods 4.2 / Table S13 | 重放的 ruleB 调用数与冻结逐供者表一致的供者数（ruleC 同为 390） | ✅ |
| **F546** | 2000.00 | `a11_hvg/hvg_per_donor.csv`<br>dataset=01ff5cf0、donor=KNUH01 · `n_hvg` | Methods 4.2 | 每供者进入 ruleB/ruleC 聚类的高变基因数 | ✅ |
| **F547** | 0.541 | `a12_sens/endpoint_sens_summary.csv`<br>metric=pearson_rho_vs_precision_pooled · `col4a1` | §2.1/§2.5 | COL4A1 终点：30 单元 rho 与 pooled precision 的 Pearson r | ✅ |
| **F548** | 0.5115 | `a12_sens/endpoint_sens_summary.csv`<br>metric=spearman_rho_vs_precision_pooled · `col4a1` | §2.1/§2.5 | COL4A1 终点：30 单元 rho 与 pooled precision 的 Spearman rho | ✅ |
| **F549** | 1.0334 | `a12_sens/state_contrast.csv`<br>cohort=GSE176078、rule=ruleA、gene=col4a1 · `state_fold_reference` | §2.5 | COL4A1 终点：GSE176078 状态对比参考值（倍数） | ✅ |
| **F550** | 0.9946 | `a12_sens/state_contrast.csv`<br>cohort=GSE176078、rule=ruleA、gene=col4a1 · `state_fold_observed` | §2.5 | COL4A1 终点：GSE176078 状态对比观测值（倍数） | ✅ |
| **F551** | -0.0552 | `a12_sens/state_contrast.csv`<br>cohort=GSE176078、rule=ruleA、gene=col4a1 · `state_bias_log2` | §2.5 | COL4A1 终点：GSE176078 状态对比偏差（log2） | ✅ |
| **F552** | 16.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=n_pass_rho_line · `col4a1` | §2.5/Table S14 | COL4A1 终点：30 单元中 rho >= 0.85 的单元数（SFRP4 为 20） | ✅ |
| **F553** | 11.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=gene_agreement_both_pass · `col4a1` | §2.5/Table S14 | 两种终点基因都过 rho 线的单元数 | ✅ |
| **F554** | 9.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=gene_agreement_sfrp4_only · `col4a1` | §2.5/Table S14 | 只有 SFRP4 过 rho 线的单元数 | ✅ |
| **F555** | 5.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=gene_agreement_col4a1_only · `col4a1` | §2.5/Table S14 | 只有 COL4A1 过 rho 线的单元数 | ✅ |
| **F556** | 0.4333 | `a12_sens/endpoint_sens_summary.csv`<br>metric=tally_disagreement_rate · `col4a1` | §2.5 | COL4A1 终点：rho 线与 pooled precision 线四格不一致率 | ✅ |
| **F557** | 0.7893 | `a12_sens/displacement_compare.csv`<br>dataset=01ff5cf0、rule=ruleA · `rho_col4a1` | §2.5 | COL4A1 终点：肺 ruleA 的 rho | ✅ |
| **F558** | 0.9857 | `a12_sens/displacement_compare.csv`<br>dataset=01ff5cf0、rule=ruleA · `rho_if_k_const_col4a1` | §2.5 | COL4A1 终点：肺 ruleA 冻结 k 后的 rho | ✅ |
| **F559** | 337.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=col4a1_in_hvg_donors · `col4a1` | §2.5/§4.3 | COL4A1 入选 ruleB/ruleC 高变基因集的供者数（390 中；SFRP4 为 290） | ✅ |
| **F560** | 0.9793 | `a12_sens/state_contrast.csv`<br>cohort=GSE198732、rule=ruleA、gene=col4a1 · `state_fold_reference` | §2.5 | COL4A1 终点：GSE198732 状态对比参考值（倍数） | ✅ |
| **F561** | 0.9304 | `a12_sens/state_contrast.csv`<br>cohort=GSE198732、rule=ruleA、gene=col4a1 · `state_fold_observed` | §2.5 | COL4A1 终点：GSE198732 状态对比观测值（倍数） | ✅ |
| **F562** | 0.000001 | `a12_sens/endpoint_sens_summary.csv`<br>metric=identity_max_abs_residual · `col4a1` | §2.5 | COL4A1 终点：位移恒等式在 1,459 组合上的最大绝对残差 | ✅ |
| **F563** | 5.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=gene_agreement_both_fail · `col4a1` | §2.5/Table S14 | 两种终点基因都不过 rho 线的单元数 | ✅ |
| **F564** | -0.0738 | `a12_sens/state_contrast.csv`<br>cohort=GSE198732、rule=ruleA、gene=col4a1 · `state_bias_log2` | §2.5 | COL4A1 终点：GSE198732 状态对比偏差（log2） | ✅ |
| **F565** | 0.0306 | `cand/candidate_ranking.csv`<br>gene=SFRP4 · `medfib_pancreas` | §2.5 | SFRP4 胰腺供者内阳性比例中位（候选基因表） | ✅ |
| **F566** | 0.0621 | `cand/candidate_ranking.csv`<br>gene=SFRP4 · `medfib_colon` | §2.5 | SFRP4 结肠供者内阳性比例中位（候选基因表） | ✅ |
| **F567** | 0.2457 | `cand/candidate_ranking.csv`<br>gene=COL4A1 · `med_min` | §2.5 | COL4A1 六队列供者内阳性比例中位的最小值（候选基因表） | ✅ |
| **F568** | 0.525 | `cand/candidate_ranking.csv`<br>gene=COL4A1 · `med_max` | §2.5 | COL4A1 六队列供者内阳性比例中位的最大值（候选基因表） | ✅ |
| **F569** | 1.522 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `comp_true_lfc` | Abstract/§2.5 | GSE198732 参考定义区室丰度对比（log2FC；摘要写 2.87 倍） | ✅ |
| **F570** | 0.813 | `coupling/empirical_coupling.csv`<br>cohort=GSE198732 · `comp_obs_lfc` | Abstract/§2.5 | GSE198732 报出区室丰度对比（log2FC；摘要写 1.76 倍） | ✅ |
| **F571** | 0.8023 | `a12_sens/endpoint_sens_summary.csv`<br>metric=pearson_rho_vs_precision_ruleBC · `col4a1` | §2.5/§3.4/Table S14 | COL4A1 终点：两条聚类规则（ruleB+ruleC，n=12）的 rho–pooled precision Pearson | ✅ |
| **F572** | 0.047 | `a12_sens/endpoint_sens_summary.csv`<br>metric=pearson_rho_vs_precision_ruleA · `col4a1` | §2.5/§3.4/Table S14 | COL4A1 终点：ruleA（n=6）的 rho–pooled precision Pearson | ✅ |
| **F573** | 0.5185 | `a12_sens/endpoint_sens_summary.csv`<br>metric=pearson_rho_vs_precision_noncluster · `col4a1` | §2.5/§3.4/Table S14 | COL4A1 终点：非聚类三规则（ruleA+两条单标记，n=18）的 rho–pooled precision Pearson | ✅ |
| **F574** | 0.2962 | `a12_sens/endpoint_sens_summary.csv`<br>metric=spearman_rho_vs_precision_noncluster · `col4a1` | §2.5/§3.4/Table S14 | COL4A1 终点：非聚类三规则（n=18）的 rho–pooled precision Spearman | ✅ |
| **F575** | 14.00 | `a12_sens/endpoint_sens_summary.csv`<br>metric=gene_agreement_verdict_flip · `col4a1` | 摘要/§2.5/Table S14 | 30 单元中随终点基因改变而翻转 rho 过线判定的单元数（9 SFRP4-only + 5 COL4A1-only） | ✅ |
| **F576** | 0.696 | `a6/summary_pooled_plus.csv`<br>dataset=GSE198732、rule=ruleA · `ratio_pooled` | Fig. 6b/图注 | GSE198732 ruleA 合并调用比（Fig. 6b 红点横坐标；recall 界 0.696） | ✅ |
| **F577** | 1.582 | `a6/summary_pooled_plus.csv`<br>dataset=GSE176078、rule=ruleA · `ratio_pooled` | Fig. 6b/图注 | GSE176078 ruleA 合并调用比（Fig. 6b 蓝点横坐标；precision 界 1/1.582=0.632） | ✅ |
| **F600** | 11.00 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=caf_positive_units · `value` | §3.2 | 30 个 CAF 单元中逐供者容斥下界 TP>0 的单元数（池化口径 30/30 为 0） | ✅ |
| **F601** | 30.00 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=caf_pooled_bound_zero_units · `value` | §3.2 | 30 个 CAF 单元中池化容斥下界 called+author-N<=0 的单元数 | ✅ |
| **F602** | 0.235 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=caf_max_lb_precision · `value` | §3.2 | CAF 矩阵逐供者容斥下界的最大 precision 下界（GSE198732 ruleC） | ✅ |
| **F603** | 10.00 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=noncaf_positive_units · `value` | §3.2 | 10 个非 CAF 单元中逐供者容斥下界 TP>0 的单元数 | ✅ |
| **F604** | 0.291 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=noncaf_min_lb_precision · `value` | §3.2 | 非 CAF 单元中逐供者容斥下界 precision 最小值（kidney ruleE） | ✅ |
| **F605** | 58961.00 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=kidney_ruleA_lb_tp · `value` | §3.2 | kidney ruleA 逐供者容斥下界 TP（求和） | ✅ |
| **F606** | 0.531 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=kidney_ruleA_lb_precision · `value` | §3.2 | kidney ruleA 容斥下界：pooled precision >= 0.531 | ✅ |
| **F607** | 0.358 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=kidney_ruleA_lb_recall · `value` | §3.2 | kidney ruleA 容斥下界：pooled recall >= 0.358 | ✅ |
| **F608** | 812318.00 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=pbmc_ruleC_lb_tp · `value` | §3.2 | PBMC ruleC 逐供者容斥下界 TP（求和） | ✅ |
| **F609** | 0.691 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=pbmc_ruleC_lb_precision · `value` | §3.2 | PBMC ruleC 容斥下界：pooled precision >= 0.691 | ✅ |
| **F610** | 0.923 | `v37_review/inclusion_exclusion_summary.csv`<br>metric=pbmc_ruleC_lb_recall · `value` | §3.2 | PBMC ruleC 容斥下界：pooled recall >= 0.923 | ✅ |
| **F611** | 0.50 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.50 · `threshold` | §2.5 | precision 工作线下移到 0.50 的网格点 | ✅ |
| **F612** | 19.00 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.50 · `pass_pass_n` | §2.5 | precision 线 0.50 时两边都过线的单元数 | ✅ |
| **F613** | 1.00 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.50 · `pass_fail_n` | §2.5 | precision 线 0.50 时 rho 过线而 precision 未过线的单元数 | ✅ |
| **F614** | 0.70 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.70 · `threshold` | §2.5 | precision 工作线上移到 0.70 的网格点 | ✅ |
| **F615** | 15.00 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.70 · `pass_pass_n` | §2.5 | precision 线 0.70 时两边都过线的单元数 | ✅ |
| **F616** | 5.00 | `v37_review/precision_line_sensitivity.csv`<br>threshold=0.70 · `pass_fail_n` | §2.5 | precision 线 0.70 时 rho 过线而 precision 未过线的单元数 | ✅ |
| **F617** | 24.00 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=n_units_without_ruleC · `value` | §2.1 | 排除 ruleC 后剩余单元数（30-6） | ✅ |
| **F618** | 15.00 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=rho_pass_without_ruleC · `value` | §2.1 | 排除 ruleC 后 rho 过线的单元数 | ✅ |
| **F619** | 13.00 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=pass_pass_without_ruleC · `value` | §2.1 | 排除 ruleC 后 rho 与 precision 都过线的单元数 | ✅ |
| **F620** | 2.00 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=pass_fail_without_ruleC · `value` | §2.1 | 排除 ruleC 后 pass_fail 单元数（不变） | ✅ |
| **F621** | 0.766 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=col4a1_pearson_ruleB · `value` | §2.1/§2.5/§3.4 | COL4A1 终点：仅 ruleB 6 单元的 rho-precision Pearson | ✅ |
| **F622** | 0.491 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=col4a1_pearson_without_ruleC · `value` | §2.1 | COL4A1 终点：排除 ruleC 后 24 单元的 rho-precision Pearson | ✅ |
| **F623** | 0.951 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=colon_ruleC_precision · `value` | §2.1 | 结肠 ruleC pooled precision | ✅ |
| **F624** | 0.958 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=colon_ruleC_rho · `value` | §2.1 | 结肠 ruleC endpoint rho | ✅ |
| **F625** | 0.911 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=colon_markerPDGFRA_precision · `value` | §2.1 | 结肠 markerPDGFRA pooled precision | ✅ |
| **F626** | 0.879 | `v37_review/rulec_exclusion_sensitivity.csv`<br>metric=colon_markerPDGFRA_rho · `value` | §2.1 | 结肠 markerPDGFRA endpoint rho | ✅ |
| **F627** | 0.334 | `v37_review/non_caf_yield_abundance.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `yield_min` | §2.7 | kidney ruleA 逐供者产额最小值 | ✅ |
| **F628** | 0.993 | `v37_review/non_caf_yield_abundance.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `yield_max` | §2.7 | kidney ruleA 逐供者产额最大值 | ✅ |
| **F629** | -0.305 | `v37_review/non_caf_yield_abundance.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleA · `spearman_yield_abundance` | §2.7 | kidney ruleA 产额与参考丰度的 Spearman | ✅ |
| **F630** | 0.935 | `coupling/coupling_curves.csv`<br>cohort=GSE176078、beta=-0.2 · `rho_ep_median` | Fig. 4b/图注 | Fig. 4b 负侧：GSE176078 beta=-0.2 时的 rho | ✅ |
| **F631** | 0.742 | `coupling/coupling_curves.csv`<br>cohort=GSE176078、beta=-1.0 · `rho_ep_median` | Fig. 4b/图注 | Fig. 4b 负侧：GSE176078 beta=-1 时的 rho | ✅ |
| **F632** | 0.932 | `coupling/coupling_curves.csv`<br>cohort=GSE198732、beta=-0.2 · `rho_ep_median` | Fig. 4b/图注 | Fig. 4b 负侧：GSE198732 beta=-0.2 时的 rho | ✅ |
| **F633** | 0.5054 | `v37_review/review_v38_support.csv`<br>metric=kidney_ruleA_called_share · `value` | §3.2 | kidney ruleA 被判出域占全部细胞的比例（Σcalled/ΣN；审阅读 50.5%） | ✅ |
| **F634** | 0.7495 | `v37_review/review_v38_support.csv`<br>metric=kidney_ruleA_author_share · `value` | §3.2 | kidney ruleA 参考定义域占全部细胞的比例（Σauthor/ΣN；审阅读 74.9%） | ✅ |
| **F635** | 63.00 | `v37_review/review_v38_support.csv`<br>metric=kidney_ruleA_donors_over_parity · `value` | §3.2 | kidney ruleA 73 位供者中 called_i+author_i>N_i 的供者数（逐供者下界为正的条件） | ✅ |
| **F636** | 0.1951 | `v37_review/review_v38_support.csv`<br>metric=sfrp4_pearson_without_ruleC · `value` | §2.1 | SFRP4 终点：排除 ruleC 后 24 单元 rho–pooled precision Pearson | ✅ |
| **F637** | 0.0609 | `v37_review/review_v38_support.csv`<br>metric=sfrp4_spearman_without_ruleC · `value` | §2.1 | SFRP4 终点：排除 ruleC 后 24 单元 rho–pooled precision Spearman | ✅ |
| **F638** | 0.9443 | `v37_review/review_v38_support.csv`<br>metric=pbmc_ruleC_called_share · `value` | §3.2 | PBMC ruleC 被判出域占全部细胞的比例（Σcalled/ΣN） | ✅ |
| **F639** | 0.7075 | `v37_review/review_v38_support.csv`<br>metric=pbmc_ruleC_author_share · `value` | §3.2 | PBMC ruleC 参考定义域占全部细胞的比例（Σauthor/ΣN） | ✅ |
| **F640** | 0.9071 | `v37_review/review_v40_support.csv`<br>metric=pooled_pass_fail_gse176078_col1a1_rho · `value` | §2.1 | pooled 判据下第二个 pass_fail 单元：GSE176078 COL1A1 终点 rho | ✅ |
| **F641** | 0.5393 | `v37_review/review_v40_support.csv`<br>metric=pooled_pass_fail_gse176078_col1a1_precision · `value` | §2.1 | 同上：GSE176078 COL1A1 合并 precision（低于 0.60 线） | ✅ |
| **F642** | 3.00 | `v37_review/review_v40_support.csv`<br>metric=median_pass_fail_n · `value` | §2.1/§3.1 | median 判据下 pass_fail 单元数（pooled 为 2） | ✅ |
| **F643** | 17.00 | `v37_review/review_v40_support.csv`<br>metric=median_pass_pass_n · `value` | §2.1 | median 判据下 pass_pass 单元数（pooled 为 18） | ✅ |
| **F644** | 0.5929 | `v37_review/review_v40_support.csv`<br>metric=median_pass_fail_gse176078_ruleb_precision · `value` | §2.1 | median 判据 pass_fail 单元 GSE176078 ruleB 的中位 precision | ✅ |
| **F645** | 0.5918 | `v37_review/review_v40_support.csv`<br>metric=median_pass_fail_czi_tnbc101_markercol1a1_precision · `value` | §2.1 | median 判据 pass_fail 单元 CZI_TNBC101 COL1A1 的中位 precision | ✅ |
| **F646** | 0.8864 | `v37_review/review_v40_support.csv`<br>metric=median_pass_fail_gse176078_ruleb_rho · `value` | §2.1 | 同上 GSE176078 ruleB 的终点 rho | ✅ |
| **F647** | 0.8695 | `v37_review/review_v40_support.csv`<br>metric=median_pass_fail_czi_tnbc101_markercol1a1_rho · `value` | §2.1 | 同上 CZI_TNBC101 COL1A1 的终点 rho | ✅ |
| **F648** | 5.00 | `v37_review/review_v40_support.csv`<br>metric=criterion_discordant_units · `value` | §2.1 | pooled 与 median 两判据四格分类不同的单元数 | ✅ |
| **F649** | 1.00 | `v37_review/review_v40_support.csv`<br>metric=loo_drop_ruleB_pass_fail · `value` | §2.1 | 去掉 ruleB 后（24 单元）pooled 判据 pass_fail 数 | ✅ |
| **F650** | 1.00 | `v37_review/review_v40_support.csv`<br>metric=loo_drop_col1a1_pass_fail · `value` | §2.1 | 去掉 COL1A1 规则后（24 单元）pooled 判据 pass_fail 数 | ✅ |
| **F651** | 0.00 | `v37_review/review_v40_support.csv`<br>metric=loo_drop_both_pass_fail · `value` | §2.1 | 同时去掉 ruleB 与 COL1A1 后（18 单元）pooled 判据 pass_fail 数 | ✅ |
| **F652** | 1.00 | `v37_review/review_v40_support.csv`<br>metric=loo_drop_both_median_pass_fail · `value` | §2.1 | 同时去掉 ruleB 与 COL1A1 后 median 判据 pass_fail 数（GSE176078 ruleA） | ✅ |
| **F653** | 0.8216 | `v37_review/review_v40_support.csv`<br>metric=lung_celltypist_recall · `value` | §2.6 Table 3 | 肺队列 CellTypist 合并 recall（18 供者） | ✅ |
| **F654** | 0.9747 | `v37_review/review_v40_support.csv`<br>metric=lung_ruleA_recall · `value` | §2.6 Table 3 | 肺队列本地 ruleA 合并 recall（同一批 18 供者） | ✅ |
| **F655** | 0.965 | `v37_review/review_v40_support.csv`<br>metric=colon_celltypist_precision · `value` | §2.6 Table 3 | 结肠队列 CellTypist 合并 precision（535 供者） | ✅ |
| **F656** | 0.7327 | `v37_review/review_v40_support.csv`<br>metric=colon_celltypist_recall · `value` | §2.6 Table 3 | 结肠队列 CellTypist 合并 recall | ✅ |
| **F657** | 0.9511 | `v37_review/review_v40_support.csv`<br>metric=colon_ruleA_recall · `value` | §2.6 Table 3 | 结肠队列本地 ruleA 合并 recall | ✅ |
| **F658** | 0.7743 | `v37_review/review_v40_support.csv`<br>metric=pancreas_ruleA_recall · `value` | §2.6 Table 3 | 胰腺队列本地 ruleA 合并 recall（19 供者） | ✅ |
| **F659** | 0.3744 | `v37_review/review_v40_support.csv`<br>metric=adult_fasolino_recall · `value` | §2.6 Table 3 | 胰腺成人 Fasolino 模型合并 recall | ✅ |
| **F660** | 0.9306 | `v37_review/review_v40_support.csv`<br>metric=adult_tosti_recall · `value` | §2.6 Table 3 | 胰腺成人 Tosti 模型合并 recall | ✅ |
| **F661** | 0.1092 | `v37_review/review_v40_support.csv`<br>metric=adult_muraro_recall · `value` | §2.6 Table 3 | 胰腺成人 Muraro 模型合并 recall | ✅ |
| **F662** | 0.9964 | `v37_review/review_v40_support.csv`<br>metric=adult_combined_recall · `value` | §2.6 Table 3 | 胰腺成人合并模型合并 recall | ✅ |
| **F663** | 0.743 | `v37_review/review_v40_support.csv`<br>metric=fetal_recall · `value` | §2.6 Table 3 | 胰腺胎儿模型（敏感性）合并 recall | ✅ |
| **F664** | 0.7361 | `v37_review/review_v40_support.csv`<br>metric=adult_tosti_precision · `value` | §2.6 Table 3 | 胰腺成人 Tosti 模型合并 precision | ✅ |
| **F665** | 0.9152 | `v37_review/review_v40_support.csv`<br>metric=adult_muraro_rho · `value` | §2.6 Table 3 | 胰腺成人 Muraro 模型 rho(作者, CellTypist) | ✅ |
| **F666** | 254.00 | `v37_review/review_v40_support.csv`<br>metric=adult_muraro_called · `value` | §2.6 | 胰腺成人 Muraro 模型判出的细胞总数（高 precision 靠少 call） | ✅ |
| **F667** | 15.00 | `v37_review/review_v40_support.csv`<br>metric=adult_fasolino_pairs · `value` | §2.6 Table 3 | 胰腺成人 Fasolino 模型进入 rho 的配对数 | ✅ |
| **F668** | 15.00 | `v37_review/review_v40_support.csv`<br>metric=adult_tosti_pairs · `value` | §2.6 Table 3 | 胰腺成人 Tosti 模型进入 rho 的配对数 | ✅ |
| **F669** | 12.00 | `v37_review/review_v40_support.csv`<br>metric=adult_muraro_pairs · `value` | §2.6 Table 3 | 胰腺成人 Muraro 模型进入 rho 的配对数 | ✅ |
| **F670** | 15.00 | `v37_review/review_v40_support.csv`<br>metric=adult_combined_pairs · `value` | §2.6 Table 3 | 胰腺成人合并模型进入 rho 的配对数 | ✅ |
| **F671** | 14.00 | `v37_review/review_v40_support.csv`<br>metric=fetal_pairs · `value` | §2.6 Table 3 | 胰腺胎儿模型进入 rho 的配对数 | ✅ |
| **F700** | 0.9464 | `a6/rho_comp_plus.csv`<br>dataset=01ff5cf0、rule=ruleB · `rho_comp` | §2.3/Table S3 | 肺 ruleB 区室占比 rho（全部 15 位保留供者，含 1 位零调用） | ✅ |
| **F701** | 0.7526 | `a6/rho_comp_plus.csv`<br>dataset=05a8c945、rule=ruleB · `rho_comp` | §2.3/Table S3 | 结肠 ruleB 区室占比 rho（全部 285 位，含 6 位零调用） | ✅ |
| **F702** | 0.964 | `a6/rho_comp_plus.csv`<br>dataset=05a8c945、rule=ruleC · `rho_comp` | §2.3/Table S3 | 结肠 ruleC 区室占比 rho（全部 285 位，含 11 位零调用） | ✅ |
| **F703** | 0.5569 | `a6/rho_comp_plus.csv`<br>dataset=31f657dc、rule=ruleB · `rho_comp` | §2.3/Table S3 | 胰腺 ruleB 区室占比 rho（全部 12 位，含 2 位零调用） | ✅ |
| **F704** | 12.00 | `a6/rho_comp_plus.csv`<br>dataset=31f657dc、rule=ruleB · `n_donors_comp` | §2.3/Methods 4.3 | 胰腺 ruleB 进入区室占比 rho 的全部保留供者数（= 12；endpoint 为 10） | ✅ |
| **F705** | 73.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=KPMP_scRNA_v1.5、rule=ruleC · `n_donors_rho_comp` | §2.7/Table 4 | KPMP ruleC 区室占比 rho 的全部保留供者数（endpoint 60） | ✅ |
| **F706** | 975.00 | `lineage2/summary_lineage2_units.csv`<br>dataset=OneK1K、rule=ruleB · `n_donors_rho_comp` | §2.7/Table 4 | OneK1K ruleB 区室占比 rho 的全部保留供者数（endpoint 974） | ✅ |
| **F709** | 0.121 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultMuraro、set=common · `recallC` | §2.6 | 共同 12 供者集上 Muraro 模型 pooled recall（full set 为 0.109 [F661]） | ✅ |
| **F800** | 2.602 | `v46_narrow/reference_composition_summary.csv`<br>dataset=01ff5cf0 · `pct_reference_of_all_cells` | §2.6/Table S19 | 肺队列宽参考占全部保留供者细胞比例（%） | ✅ |
| **F801** | 2.3275 | `v46_narrow/reference_composition_summary.csv`<br>dataset=31f657dc · `pct_reference_of_all_cells` | §2.6/Table S19 | 胰腺队列宽参考占全部细胞比例（%） | ✅ |
| **F802** | 32.746 | `v46_narrow/reference_composition_summary.csv`<br>dataset=GSE198732 · `pct_reference_of_all_cells` | §2.6/Table S19 | GSE198732 宽参考占全部细胞比例（%） | ✅ |
| **F803** | 173762.00 | `v46_narrow/reference_composition_summary.csv`<br>dataset=05a8c945 · `n_reference_cells` | §2.6/Table S19 | 结肠队列宽参考细胞数（含 pericyte） | ✅ |
| **F804** | 129725.00 | `v46_narrow/reference_composition_summary.csv`<br>dataset=05a8c945 · `n_narrow_cells` | §2.6/Table S19 | 结肠队列窄参考细胞数（仅 fibroblast） | ✅ |
| **F805** | 74.6567 | `v46_narrow/reference_composition_summary.csv`<br>dataset=05a8c945 · `pct_narrow_of_reference` | §2.6/Table S19 | 结肠队列窄参考保留宽参考的比例（%） | ✅ |
| **F806** | 2723.00 | `v46_narrow/reference_composition_summary.csv`<br>dataset=01ff5cf0 · `n_narrow_cells` | §2.6/Table S19 | 肺队列窄参考细胞数（排除 42 个 lung pericyte） | ✅ |
| **F807** | 98.481 | `v46_narrow/reference_composition_summary.csv`<br>dataset=01ff5cf0 · `pct_narrow_of_reference` | §2.6/Table S19 | 肺队列窄参考保留宽参考的比例（%） | ✅ |
| **F808** | 42.00 | `v46_narrow/reference_label_composition.csv`<br>dataset=01ff5cf0、label=lung pericyte · `n_cells` | §2.6/Table S18 | 肺队列参考中 lung pericyte 标签的细胞数 | ✅ |
| **F809** | 44037.00 | `v46_narrow/reference_label_composition.csv`<br>dataset=05a8c945、label=pericyte · `n_cells` | §2.6/Table S18 | 结肠队列参考中 pericyte 标签的细胞数 | ✅ |
| **F810** | 2191.00 | `v46_narrow/reference_composition_summary.csv`<br>dataset=31f657dc · `n_reference_cells` | §2.6/Table S19 | 胰腺队列宽参考细胞数（全部为 pancreatic stellate cell） | ✅ |
| **F811** | 15.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=01ff5cf0 · `n_donors_retained` | §2.6/Table S22 | 窄参考下肺队列保留供者数 | ✅ |
| **F812** | 18.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=01ff5cf0 · `n_donors_screened` | §2.6/Table S22 | 窄参考下肺队列筛查供者数 | ✅ |
| **F813** | 271.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=05a8c945 · `n_donors_retained` | §2.6/Table S22 | 窄参考下结肠队列保留供者数 | ✅ |
| **F814** | 588.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=05a8c945 · `n_donors_screened` | §2.6/Table S22 | 窄参考下结肠队列筛查供者数 | ✅ |
| **F815** | 0.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=31f657dc · `n_donors_retained` | §2.6/Table S22 | 窄参考下胰腺队列保留供者数（无标签匹配） | ✅ |
| **F816** | 20.00 | `v46_narrow/narrow_cohort_status.csv`<br>dataset=31f657dc · `n_donors_screened` | §2.6/Table S22 | 窄参考下胰腺队列筛查供者数 | ✅ |
| **F817** | 0.9672 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleA · `rho_endpoint` | §2.6/Table S20 | 窄参考结肠 ruleA endpoint rho | ✅ |
| **F818** | 0.97 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleA · `rho_comp` | §2.6/Table S20 | 窄参考结肠 ruleA 区室占比 rho | ✅ |
| **F819** | 0.6491 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleA · `precision_pooled` | §2.6/Table S20 | 窄参考结肠 ruleA pooled precision | ✅ |
| **F820** | 0.7763 | `v46_narrow/narrow_vs_broad.csv`<br>dataset=05a8c945、rule=ruleB · `precision_pooled_broad` | §2.6/Table S21 | 宽参考结肠 ruleB pooled precision（对照） | ✅ |
| **F821** | 0.9189 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleB · `rho_endpoint` | §2.6/Table S20 | 窄参考结肠 ruleB endpoint rho | ✅ |
| **F822** | 0.7206 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleB · `rho_comp` | §2.6/Table S20 | 窄参考结肠 ruleB 区室占比 rho | ✅ |
| **F823** | 0.5815 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleB · `precision_pooled` | §2.6/Table S20 | 窄参考结肠 ruleB pooled precision（低于 0.60） | ✅ |
| **F824** | 0.9452 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleC · `rho_endpoint` | §2.6/Table S20 | 窄参考结肠 ruleC endpoint rho | ✅ |
| **F825** | 0.9542 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleC · `rho_comp` | §2.6/Table S20 | 窄参考结肠 ruleC 区室占比 rho | ✅ |
| **F826** | 0.7955 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleC · `precision_pooled` | §2.6/Table S20 | 窄参考结肠 ruleC pooled precision | ✅ |
| **F827** | 0.6019 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=markerCOL1A1 · `precision_pooled` | §2.6/Table S20 | 窄参考结肠 COL1A1 单标记 pooled precision | ✅ |
| **F828** | 0.8389 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=markerPDGFRA · `precision_pooled` | §2.6/Table S20 | 窄参考结肠 PDGFRA 单标记 pooled precision | ✅ |
| **F829** | 0.9037 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=markerPDGFRA · `rho_endpoint` | §2.6/Table S20 | 窄参考结肠 PDGFRA 单标记 endpoint rho | ✅ |
| **F830** | 3.00 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleB · `donors_called_zero` | §2.6/Table S20 | 窄参考结肠 ruleB 零调用供者数 | ✅ |
| **F831** | 5.00 | `v46_narrow/narrow_summary.csv`<br>dataset=05a8c945 · `n_endpoint_rho_pass` | §2.6/Table S23 | 窄参考结肠 endpoint rho 过线单元数 | ✅ |
| **F832** | 4.00 | `v46_narrow/narrow_summary.csv`<br>dataset=05a8c945 · `n_precision_pass` | §2.6/Table S23 | 窄参考结肠 precision 过线单元数 | ✅ |
| **F833** | 4.00 | `v46_narrow/narrow_summary.csv`<br>dataset=05a8c945 · `n_both` | §2.6/Table S23 | 窄参考结肠 endpoint rho 与 precision 均过线单元数 | ✅ |
| **F834** | 10.00 | `v46_narrow/narrow_summary.csv`<br>dataset=ALL · `n_units` | §2.6/Table S23 | 窄参考可形成单元数（结肠 5 + 肺 5） | ✅ |
| **F835** | 6.00 | `v46_narrow/narrow_summary.csv`<br>dataset=ALL · `n_endpoint_rho_pass` | §2.6/Table S23 | 窄参考全部单元 endpoint rho 过线数 | ✅ |
| **F836** | 8.00 | `v46_narrow/narrow_summary.csv`<br>dataset=ALL · `n_precision_pass` | §2.6/Table S23 | 窄参考全部单元 precision 过线数 | ✅ |
| **F837** | 5.00 | `v46_narrow/narrow_summary.csv`<br>dataset=ALL · `n_both` | §2.6/Table S23 | 窄参考全部单元 endpoint rho 与 precision 均过线数 | ✅ |
| **F838** | 0.4214 | `v46_narrow/narrow_units.csv`<br>dataset=01ff5cf0、rule=ruleA · `rho_endpoint` | §2.6/Table S20 | 窄参考肺 ruleA endpoint rho | ✅ |
| **F839** | 0.7522 | `v46_narrow/narrow_units.csv`<br>dataset=01ff5cf0、rule=ruleA · `precision_pooled` | §2.6/Table S20 | 窄参考肺 ruleA pooled precision | ✅ |
| **F840** | 0.911 | `v46_narrow/narrow_units.csv`<br>dataset=01ff5cf0、rule=markerPDGFRA · `precision_pooled` | §2.6/Table S20 | 窄参考肺 PDGFRA 单标记 pooled precision | ✅ |
| **F841** | 0.9833 | `v46_narrow/narrow_units.csv`<br>dataset=05a8c945、rule=ruleB · `recall_pooled` | §2.6/Table S20 | 窄参考结肠 ruleB pooled recall | ✅ |
| **F842** | 1.00 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultCombined、set=common · `rho_AC` | §2.6 | 共同 12 供者集上合并模型 endpoint rho（次序仍最高） | ✅ |
| **F843** | 0.986 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultTosti、set=common · `rho_AC` | §2.6 | 共同 12 供者集上 Tosti 模型 endpoint rho（次序仍第二） | ✅ |
| **F844** | 0.3776 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultFasolino、set=common · `recallC` | §2.6 | 共同 12 供者集上 Fasolino 模型 pooled recall | ✅ |
| **F845** | 0.9368 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultFasolino、set=common · `rho_AC` | §2.6 | 共同 12 供者集上 Fasolino 模型 endpoint rho（高于 Muraro 的 0.9152） | ✅ |
| **F846** | 0.9152 | `a7_adult/a7b_model_comparison.csv`<br>key=AdultMuraro、set=common · `rho_AC` | §2.6 | 共同 12 供者集上 Muraro 模型 endpoint rho（被 Fasolino 超过） | ✅ |

---

## 产物清单（md5，共 357 个文件）

完整清单见 `freeze_manifest.json`。以下是 results/ 下的关键表：

| 文件 | md5 前 12 位 |
|---|---|
| `results/a10/overdispersion_sensitivity.csv` | `7c25669dcffb` |
| `results/a11/literature_cutoffs.csv` | `adad8631f4de` |
| `results/a11_hvg/hvg_01ff5cf0_31f657dc.csv` | `a12544ac8f6d` |
| `results/a11_hvg/hvg_05a8c945.csv` | `c8b7abf8fcd0` |
| `results/a11_hvg/hvg_czi.csv` | `afd401e10f93` |
| `results/a11_hvg/hvg_gse176078.csv` | `cf8a347c83eb` |
| `results/a11_hvg/hvg_gse198732.csv` | `fe69134045c3` |
| `results/a11_hvg/hvg_per_donor.csv` | `dc245db5f2b6` |
| `results/a11_hvg/hvg_summary.csv` | `be29acff381b` |
| `results/a12_sens/displacement_compare.csv` | `57cc73ac84d4` |
| `results/a12_sens/endpoint_rho_compare.csv` | `d78abe78c3a2` |
| `results/a12_sens/endpoint_sens_summary.csv` | `e8862adc91dd` |
| `results/a12_sens/raw/sens_01ff5cf0_31f657dc.csv` | `2fd8ec3a9eee` |
| `results/a12_sens/raw/sens_05a8c945.csv` | `6441e6f79a96` |
| `results/a12_sens/raw/sens_czi.csv` | `9ff0c0073cfa` |
| `results/a12_sens/raw/sens_gse176078.csv` | `9255503a7c8c` |
| `results/a12_sens/raw/sens_gse198732.csv` | `d5adadd70e94` |
| `results/a12_sens/sens_per_donor.csv` | `1393087bf12e` |
| `results/a12_sens/state_contrast.csv` | `befc61cb6750` |
| `results/a6/A6_MERGE_REPORT.md` | `5899dd4b0273` |
| `results/a6/breast_crosscheck.csv` | `f652dec41472` |
| `results/a6/cross_unit_spearman.csv` | `a8cca98ac935` |
| `results/a6/gate_czi.csv` | `77269e9d1f9e` |
| `results/a6/gate_czi_meta.json` | `3b90c00393e4` |
| `results/a6/gate_gse176078.csv` | `f21a09575f33` |
| `results/a6/gate_gse176078_endpoint.csv` | `310ff942a484` |
| `results/a6/gate_gse176078_endpoint_meta.json` | `9aac4d41d539` |
| `results/a6/gate_gse176078_meta.json` | `b5a781e95a54` |
| `results/a6/gate_gse198732.csv` | `609d4042c59b` |
| `results/a6/gate_gse198732_meta.json` | `b324a49a1ac9` |
| `results/a6/gate_per_donor_all_plus.csv` | `26e82b4ec461` |
| `results/a6/rho_comp_plus.csv` | `8b6b1f8cd3ef` |
| `results/a6/rho_comp_summary.csv` | `cc3ad9cf216a` |
| `results/a6/rho_endpoint_plus.csv` | `749b38dff66a` |
| `results/a6/rho_precision_pearson.csv` | `1ca2347bd66b` |
| `results/a6/summary_medians_plus.csv` | `1043462d0e22` |
| `results/a6/summary_pooled_plus.csv` | `be2ea9f6de90` |
| `results/a7/a7_domains.csv` | `94863be696cb` |
| `results/a7/A7_REPORT.md` | `33efbb1b9294` |
| `results/a7/a7_rho_compare.csv` | `be38d1cdb613` |
| `results/a7/a7_summary.csv` | `acc24ac0357f` |
| `results/a7/celltypist_01ff5cf0.csv` | `8a14179f944c` |
| `results/a7/celltypist_01ff5cf0_meta.json` | `f21343084ac5` |
| `results/a7/celltypist_05a8c945.csv` | `ff941cf1effd` |
| `results/a7/celltypist_05a8c945_meta.json` | `1b2cc6ad9a61` |
| `results/a7/celltypist_31f657dc.csv` | `6134be05cf63` |
| `results/a7/celltypist_31f657dc_meta.json` | `4cd077782a55` |
| `results/a7_adult/A7B_ADULT_REPORT.md` | `c69e65f74145` |
| `results/a7_adult/a7b_model_comparison.csv` | `21e03f5f45a8` |
| `results/a7_adult/combined/a7_domains.csv` | `63fda4c0f87c` |
| `results/a7_adult/combined/A7_REPORT.md` | `b67080100529` |
| `results/a7_adult/combined/a7_rho_compare.csv` | `a45a172d16c9` |
| `results/a7_adult/combined/a7_summary.csv` | `56d6c65b02e6` |
| `results/a7_adult/combined/celltypist_31f657dc.csv` | `34470ea8ab41` |
| `results/a7_adult/combined/celltypist_31f657dc_meta.json` | `71430846e251` |
| `results/a7_adult/curated_agreement.csv` | `083f4116cc08` |
| `results/a7_adult/Fasolino/a7_domains.csv` | `94c99a01ffba` |
| `results/a7_adult/Fasolino/A7_REPORT.md` | `6f5645f0ff86` |
| `results/a7_adult/Fasolino/a7_rho_compare.csv` | `8f2b26d79fbe` |
| `results/a7_adult/Fasolino/a7_summary.csv` | `68daf4400a26` |
| `results/a7_adult/Fasolino/celltypist_31f657dc.csv` | `af2fea42db79` |
| `results/a7_adult/Fasolino/celltypist_31f657dc_meta.json` | `cb9a90e1a306` |
| `results/a7_adult/Muraro/a7_domains.csv` | `03bfa65f0f6d` |
| `results/a7_adult/Muraro/A7_REPORT.md` | `2d79e1a068e4` |
| `results/a7_adult/Muraro/a7_rho_compare.csv` | `88f15831b147` |
| `results/a7_adult/Muraro/a7_summary.csv` | `a40c500794a5` |
| `results/a7_adult/Muraro/celltypist_31f657dc.csv` | `6ff43a7e5e6c` |
| `results/a7_adult/Muraro/celltypist_31f657dc_meta.json` | `fedba89cf87e` |
| `results/a7_adult/pancreas_metadata.csv` | `ef84b0802ab0` |
| `results/a7_adult/Tosti/a7_domains.csv` | `9ae3bb6ca10c` |
| `results/a7_adult/Tosti/A7_REPORT.md` | `467755b28caf` |
| `results/a7_adult/Tosti/a7_rho_compare.csv` | `f13fd2e5cb38` |
| `results/a7_adult/Tosti/a7_summary.csv` | `0f900c2b4c69` |
| `results/a7_adult/Tosti/celltypist_31f657dc.csv` | `c535a6bc3702` |
| `results/a7_adult/Tosti/celltypist_31f657dc_meta.json` | `dfb178f18665` |
| `results/a8/decision_metrics.csv` | `6c529018adc6` |
| `results/a8/decision_table.csv` | `7a12357579a0` |
| `results/a8/threshold_sensitivity.csv` | `9cacc2841a61` |
| `results/a9/bootstrap.csv` | `38f8a087ffc1` |
| `results/a9/cohort_level.csv` | `b1a933f99c48` |
| `results/a9/donor_weight.csv` | `178df323ebd7` |
| `results/a9/leave_one_out.csv` | `ecf6a50aec25` |
| `results/cand/cand_01ff5cf0_31f657dc.csv` | `9fdf2621244e` |
| `results/cand/cand_05a8c945.csv` | `a0e7cef65e61` |
| `results/cand/cand_czi.csv` | `341bf1cecb92` |
| `results/cand/cand_gse176078.csv` | `62a1a1b164f4` |
| `results/cand/cand_gse198732.csv` | `ca130b6a1b25` |
| `results/cand/candidate_ranking.csv` | `0003dc4677cd` |
| `results/coupling/A4_REPORT.md` | `12b4a4875fef` |
| `results/coupling/benchmark/a5_batch/colon_probe/probe_celltypes.csv` | `9a83f8e0ff23` |
| `results/coupling/benchmark/a5_batch/colon_probe/probe_datasets.csv` | `fdf69f55c5c2` |
| `results/coupling/benchmark/a5_batch/colon_probe/probe_donors.csv` | `7dc4ccf200be` |
| `results/coupling/benchmark/a5_batch/colon_probe/probe_genes.csv` | `a9ef5967bc89` |
| `results/coupling/benchmark/a5_batch/colon_r2/colon_r2.log` | `d2fcab507b20` |
| `results/coupling/benchmark/a5_batch/colon_r2/gate_per_donor.csv` | `70b708f2d692` |
| `results/coupling/benchmark/a5_batch/colon_r2/gate_run_meta.json` | `5ae3a68ddb06` |
| `results/coupling/benchmark/a5_batch/gate_per_donor.csv` | `dc35a2359b60` |
| `results/coupling/benchmark/a5_batch/gate_per_donor_2cohort.csv` | `dc35a2359b60` |
| `results/coupling/benchmark/a5_batch/gate_per_donor_all.csv` | `e35a20095c65` |
| `results/coupling/benchmark/a5_batch/gate_per_donor_v4_unpinned.csv` | `ef60e14e9921` |
| `results/coupling/benchmark/a5_batch/gate_run_meta.json` | `18cb3331707c` |
| `results/coupling/benchmark/a5_batch/prev_2cohort/rho_endpoint.csv` | `c5669217684d` |
| `results/coupling/benchmark/a5_batch/prev_2cohort/summary_medians.csv` | `eed8edfd6b88` |
| `results/coupling/benchmark/a5_batch/prev_2cohort/summary_pooled.csv` | `78553e40375f` |
| `results/coupling/benchmark/a5_batch/probe_celltypes.csv` | `1af18340bcc5` |
| `results/coupling/benchmark/a5_batch/probe_datasets.csv` | `4a5b4e2e6d49` |
| `results/coupling/benchmark/a5_batch/probe_donors.csv` | `b269582b3f68` |
| `results/coupling/benchmark/a5_batch/probe_genes.csv` | `d0a42d8e784a` |
| `results/coupling/benchmark/a5_batch/q_analysis/q_crosscell.csv` | `1040a24fe03a` |
| `results/coupling/benchmark/a5_batch/q_analysis/q_donor_level.csv` | `e7b4ad529af7` |
| `results/coupling/benchmark/a5_batch/q_analysis/q_identity_residual.csv` | `3b0ed62c4a07` |
| `results/coupling/benchmark/a5_batch/q_analysis/q_null_rho.csv` | `428808972eb1` |
| `results/coupling/benchmark/a5_batch/q_analysis/q_rule_summary.csv` | `7b6fe883ac25` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_crosscell.csv` | `e185ab48e48b` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_dispersion.csv` | `fbf3d27c8604` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_donor_level.csv` | `67d158e9a32a` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv` | `c7fa3195d2ef` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_null_rho.csv` | `780663251524` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_rule_summary.csv` | `fe3f32ecb95d` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_shuffle.csv` | `f728e2f5fae2` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_term_dominance.csv` | `3a5fb48e1c38` |
| `results/coupling/benchmark/a5_batch/rho_endpoint.csv` | `ee67b90169ee` |
| `results/coupling/benchmark/a5_batch/summary_medians.csv` | `11ccdd13adbe` |
| `results/coupling/benchmark/a5_batch/summary_pooled.csv` | `7d37515514a2` |
| `results/coupling/benchmark/A5_cellxgene_candidates.csv` | `56ca8c0e7769` |
| `results/coupling/benchmark/A5_discover_breast.csv` | `1fa36b385045` |
| `results/coupling/benchmark/A5_discover_colorectal.csv` | `cfe203caa4b0` |
| `results/coupling/benchmark/A5_discover_lung.csv` | `f503419e9e36` |
| `results/coupling/benchmark/A5_discover_pancreas.csv` | `faf7cfb6d413` |
| `results/coupling/benchmark/A5_local_pool.csv` | `0e63bb3df7a1` |
| `results/coupling/benchmark/A5_RECOMMENDED_MATRIX.csv` | `eeed4d2e48bb` |
| `results/coupling/benchmark/A5_SHORTLIST.csv` | `4a4bcdafed19` |
| `results/coupling/beta_bootstrap_ci.csv` | `e56fb717bbd0` |
| `results/coupling/continuous_abundance_sensitivity.csv` | `f509fd08e12a` |
| `results/coupling/coupling_curves.csv` | `0bc772bbb4de` |
| `results/coupling/coupling_input_per_sample.csv` | `5e13c9f12201` |
| `results/coupling/empirical_coupling.csv` | `9d27c6b7b468` |
| `results/coupling/figA4_coupling.png` | `1c63d93c7031` |
| `results/coupling/lfc_as_fold.csv` | `55ef5a05941a` |
| `results/coupling/null_fpr.csv` | `9a0312615c1f` |
| `results/coupling/r2_ambient/ambient_fix.log` | `c32859308e26` |
| `results/coupling/r2_ambient/ambient_fix_donors.csv` | `1773b5de94d4` |
| `results/coupling/r2_ambient/ambient_flag_bins.csv` | `9481bac30f47` |
| `results/coupling/r2_ambient/ambient_gene_level.csv` | `c431d6921bf5` |
| `results/coupling/r2_ambient/ambient_panel_compartment.csv` | `b420086b7c05` |
| `results/coupling/r2_ambient/ambient_silent.csv` | `df2e540caf6f` |
| `results/coupling/r2_calib/audit2_donors.csv` | `cf6bc1e05c7f` |
| `results/coupling/r2_calib/compress_cells.csv` | `9c6beca1005f` |
| `results/coupling/r2_calib/compress_donors.csv` | `154fd08dbfa0` |
| `results/coupling/r2_calib/fp_composition.csv` | `48f9c81b6e1e` |
| `results/coupling/r2_calib/gate_lung_panc.csv` | `43455e4b1a3a` |
| `results/coupling/r2_calib/meta_lung_panc.json` | `9d48542aa223` |
| `results/coupling/r2_calib/r2_by_dataset.csv` | `3f45c080c43e` |
| `results/coupling/r2_calib/r2_donors.csv` | `dda0b0efb31d` |
| `results/coupling/r2_calib/r2_floor.csv` | `b4c4b53cda65` |
| `results/coupling/r2_calib/r2_operational.csv` | `d594ac3c49fd` |
| `results/coupling/r2_calib/r2_sweep.csv` | `8e9777c360dc` |
| `results/coupling/r2_calib/r2_tolerance.csv` | `963867441ec5` |
| `results/coupling/r2_calib/r2_units.csv` | `eb657f7384fd` |
| `results/coupling/reporting_standard/cohort_floor.csv` | `0184972100a2` |
| `results/coupling/reporting_standard/corpus_cohort.csv` | `40752b9fd62d` |
| `results/coupling/reporting_standard/discrepancy.csv` | `d0b27927130a` |
| `results/coupling/reporting_standard/displacement_units.csv` | `652342128db7` |
| `results/coupling/reporting_standard/error_composition.csv` | `4bfc79ab3466` |
| `results/coupling/reporting_standard/floor_gate_correct.csv` | `1483c84daa7e` |
| `results/coupling/reporting_standard/mechanism.csv` | `322b3a8f47fd` |
| `results/coupling/reporting_standard/parity_bound.csv` | `d6e2861fcfef` |
| `results/coupling/reporting_standard/precision_moments.csv` | `a304e99c367a` |
| `results/coupling/reporting_standard/prev_2cohort_cohort_floor.csv` | `9fb39e7a2039` |
| `results/coupling/reporting_standard/quadrants.csv` | `5be44a0e9bbf` |
| `results/coupling/reporting_standard/rho_floor_observed_p.csv` | `6698c7c3bf85` |
| `results/coupling/reporting_standard/rho_floor_observed_p_meta.json` | `5a2b45ebebf3` |
| `results/coupling/reporting_standard/rho_sampling_floor.csv` | `0da376c44989` |
| `results/coupling/reporting_standard/rho_sd_fit.csv` | `7af9afbd833a` |
| `results/coupling/reporting_standard/rho_within_study.csv` | `3cbb918d4a19` |
| `results/coupling/reporting_standard/run_meta.json` | `b3e90c49728b` |
| `results/coupling/reporting_standard/sample_precision_summary.csv` | `f46802d3d25a` |
| `results/coupling/reporting_standard/support_metrics.csv` | `e93678ad9dd3` |
| `results/dilution/A2_points.csv` | `4a14e29bf17d` |
| `results/dilution/A2_rho_precision.png` | `1571b35476ab` |
| `results/dilution/A3_REPORT.md` | `4ec31ed3e179` |
| `results/dilution/dilution_curves.csv` | `e4589b87598b` |
| `results/dilution/figA3_dilution.png` | `4653da3ce834` |
| `results/dilution/k_dispersion.csv` | `c5042a27f66a` |
| `results/dilution/k_dispersion_noise.csv` | `4c2fe7a0febb` |
| `results/dilution/k_sigma_fitted.csv` | `210f8e9b4a6a` |
| `results/dilution/k_sigma_fitted_noise.csv` | `80c0eebbf381` |
| `results/dilution/n_sensitivity.csv` | `909e15eb868a` |
| `results/dilution/real_points.csv` | `fae89640c446` |
| `results/dilution/sim_input_all26.csv` | `4a33ed884645` |
| `results/dilution/sim_input_per_sample.csv` | `0980886f37e1` |
| `results/dilution/tp_noise_check.csv` | `32ce376c8975` |
| `results/lineage2/decision_lineage2_counts.csv` | `0b9deb376a7c` |
| `results/lineage2/kpmp_run.log` | `eb1d2e360bf8` |
| `results/lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv` | `6325ed37ffb3` |
| `results/lineage2/KPMP_scRNA_v1.5/gate_run_meta.json` | `2f7b6cc4ddac` |
| `results/lineage2/OneK1K/gate_per_donor.csv` | `1409690c447c` |
| `results/lineage2/OneK1K/gate_run_meta.json` | `678a0a3adad5` |
| `results/lineage2/onek1k_run.log` | `99cd05494a1c` |
| `results/lineage2/summary_lineage2_overview.csv` | `7c82be027558` |
| `results/lineage2/summary_lineage2_scale.csv` | `7dbbc90c63a3` |
| `results/lineage2/summary_lineage2_selfcheck.json` | `63c14ee1b52b` |
| `results/lineage2/summary_lineage2_units.csv` | `8ee0e9e3d11b` |
| `results/natural/176078_per_sample_precision.csv` | `7aed9e506190` |
| `results/natural/198732_per_sample_metrics.csv` | `fbe4588bf3a0` |
| `results/natural/README.md` | `16d958862353` |
| `results/v37_review/inclusion_exclusion_bounds.csv` | `b79617e93a57` |
| `results/v37_review/inclusion_exclusion_summary.csv` | `346d8e0b2ea4` |
| `results/v37_review/non_caf_yield_abundance.csv` | `74f66ad7ebfc` |
| `results/v37_review/precision_line_sensitivity.csv` | `9c6eb612696c` |
| `results/v37_review/review_v38_support.csv` | `93a28ffe50ad` |
| `results/v37_review/review_v40_support.csv` | `d34643c0bb65` |
| `results/v37_review/rulec_exclusion_sensitivity.csv` | `bcae11e10566` |
| `results/v46_narrow/gate_per_donor.csv` | `4588d05638fb` |
| `results/v46_narrow/narrow_cohort_status.csv` | `9c7da3acf87e` |
| `results/v46_narrow/narrow_run_meta.json` | `08668aa34cc1` |
| `results/v46_narrow/narrow_summary.csv` | `db3a3b84401a` |
| `results/v46_narrow/narrow_units.csv` | `9b44bbe514d7` |
| `results/v46_narrow/narrow_vs_broad.csv` | `838cd89098ea` |
| `results/v46_narrow/reference_composition_summary.csv` | `6ed620f220a7` |
| `results/v46_narrow/reference_label_composition.csv` | `cd5751ea62ec` |
| `results/v46_narrow_shard/s0/gate_per_donor.csv` | `f725626c90cd` |
| `results/v46_narrow_shard/s0/gate_run_meta.json` | `030611ce1d42` |
| `results/v46_narrow_shard/s1/gate_per_donor.csv` | `b257a829ab9b` |
| `results/v46_narrow_shard/s1/gate_run_meta.json` | `e525c7a88088` |
| `results/v46_narrow_shard/s2/gate_per_donor.csv` | `4d48be07422e` |
| `results/v46_narrow_shard/s2/gate_run_meta.json` | `03b7d98f32a5` |
| `results/v46_narrow_shard/s3/gate_per_donor.csv` | `97d6eb19e821` |
| `results/v46_narrow_shard/s3/gate_run_meta.json` | `2d29e6438be4` |
| `results/v46_narrow_shard/s4/gate_per_donor.csv` | `2ac6896d61f6` |
| `results/v46_narrow_shard/s4/gate_run_meta.json` | `a2fc7a6ac5d6` |
| `results/v46_narrow_shard/s5/gate_per_donor.csv` | `82023683c2a1` |
| `results/v46_narrow_shard/s5/gate_run_meta.json` | `a6b5a2efa881` |
| `results/v46_narrow_small/gate_per_donor.csv` | `fa2d130c631c` |
| `results/v46_narrow_small/gate_run_meta.json` | `d289f17bf00b` |
| `results/v46_narrow_small/run.log` | `8de1c6ed081a` |

---

## 变更记录

| 日期 | 变更 | 原因 |
|---|---|---|
| 2026-12-14 | 新增 **F163 / F164**（图 2 图注：CZI/ARTEMIS 的 precision 中位 0.748、调用比中位 1.332，产物 `dilution/A2_points.csv`）；摘要改 v4（Genome Biology 结构） | 补写图 2–4 图注时，图 2a 上标注的第三个队列数值只有合并口径的断言（F51），按 R2「先加断言再引用」补齐。**受影响文档**：`figures/A2_caption.md` |
| 2026-12-14 | 首次冻结（600 条断言） | 分析侧 blocking 清零（序 1–2、乳腺并表、CellTypist 对照全部完成），进入写作/出图期，需固定数字防止再动 |
| 2026-12-14 | **改摘要「定向失效」句** + 修 5 个检查器 bug（详见下条） | 原句是抽象断言无数字。查产物发现 `empirical_coupling.csv` 的 `comp_*_lfc`/`ep_*_lfc` 一直没用上：真实 7.31× 报成 4.64×、真实 1.10× 放大到 1.82×、比值 6.63 塌到 2.54。新增 `results/coupling/lfc_as_fold.csv`（exp 换算，可比对），断言 F87–F94 指向倍数而非 lfc。**不需要新数据，是原先没查** |
| 2026-12-14 | **更正「定向失效」倍数的换算底数**（F87–F90 重算，F95–F98 补） | 上一版把 `pooled_lfc` 当成自然对数、用 `exp(lfc)` 换算倍数，实际函数体是 `np.log2`——176078 区室丰度被虚报为 7.31×（实 **3.97×**）。三条独立证据：①函数体 `np.log2`；②恒等式 `log2FC_obs−log2FC_true = 2β̂/ln2` 精确成立（−0.45447 = −0.45447）；③同表 `comp_inflate = np.exp2(comp_bias)`。**新值（真实性→报出值）**：176078 区室 3.97→2.90×、状态终点 1.07→1.52×、比值 3.71→1.91×；198732 区室 2.87→1.76×、状态终点 1.02→1.34×、比值 2.82→1.32×。**结构性修正**：①新写 `code/a_coupling_fold.py`（上一版该表无生成脚本，等于一个无法复算的数）；②F87–F90 改为**直接指向 `empirical_coupling.csv` 的 lfc 字段**，中间表降为换算留痕；③补 F95/F96（`comp_inflate`）作换算口径的交叉核对；④F93/F94/F97/F98 钉比值（两个出栏值相除，不是 lfc 差）。**受影响文档**：摘要英文稿与中文对照（「定向失效」整句）、`lfc_as_fold.csv`。另：`ep` 是 endpoint（域内 SFRP4⁺ 比例），旧稿译作「上皮差异」亦属错译 |
| 2026-12-14 | 检查器加**换算声明** `CONVERTED`（逐编号生效） | F87–F90 断言钉 log2FC、正文写倍数，R2a 会如实报「不符」。若把这开成「倍数一律放过」，就又给「底数用回 exp」开了后门——上一版正是这么错的。故只对登记过的编号接受 2^lfc，且必须字段名以 `_lfc` 结尾。**踩到一次**：首版按「组」加换算值，`[F87–F92]` 里 2^1.534=2.90 与正文 2.54 凑巧相邻，把真错放过了；已改为逐编号。回归：正确的 3.97/2.90/1.07/1.52 放行，旧 exp 值 7.31/4.64 被拦 |
| 2026-12-14 | 检查器**距离规则改为「紧邻」**，删除「覆盖比例」 | 旧规则是「120 字符内有**任意**编号」，未冻结的 0.270 借相邻 `[F01]` 过关。现要求编号紧跟数字，间隔只允许标点/单位/空白且 ≤12 字符。回归：三类正确（单值紧跟、多值各自紧跟、倍数）放行；三类错误（远距离借编号、`0.468 and 0.270 [F41]` 二数一标、`0.468 to 0.983 [F41]`）全拦。**代价**：一个编号只能管它前面那一个数字，区间写法必须两头各标。摘要因此从 10 处增到 13 处——**新增的 3 处是旧规则漏掉的，不是新错误** |
| 2026-12-14 | **更正 A-7 全部 precision（F60/F61/F69，附 rho 不变）** | `a7_summarize.pooled_precision` 把 `p_tp_{域} × n_{域}` 当 TP，而 `p_tp` 的定义是「域内 **SFRP4⁺** 比例」（`pos[m & truth].mean()`），不是「域 ∩ 作者域」。真交集本来就在 `_jac()` 里算过、只是没落盘。**新值**：肺 ruleA 0.336→**0.744**（2731/3673）、肺 CellTypist 0.377→**0.878**（2302/2621）；结肠 ruleA 0.139→**0.806**（165764/205633）、CellTypist 0.170→**0.965**；胰腺 ruleA 0.027→**0.262**（1708/6524）、CellTypist 0.032→**0.909**（1639/1802）。**修复**：`a7_celltypist.py` 落 `n_inter_ruleA`/`n_inter_celltypist`；`a7_summarize.pooled_precision` 改用交集列并**缺列即 SystemExit**（不再静默退回旧算法）。**连带影响**：①旧论断「CellTypist 与 ruleA 同量级、换实现修不好精度」**作废**——实际差 0.135/0.159/0.648，换实现确实把精度做上去了；②摘要那句「Swapping our gate for CellTypist does not repair precision (0.377 vs 0.336)」不能再用；③`a7_summarize.py` 末尾 `pA` 未定义（2026-12-13 删判据时漏改）导致的 NameError 一并修复。**rho 列未受影响**（不经过该函数），F62–F68 数值不变 |
| 2026-12-14 | 摘要 v2 收尾三项（补引用 / 写实组织构成 / 结论句改弱） | ①**首句补 3 篇**：scGate（PMID 35258562，门控术语与做法来源）、popV（PMID 39567746，label transfer 现状）、RNA-content 审计框架（PMID 43122276，「注释是结构性混杂而非中性测量误差」几乎就是本文前提，不引会被指漏引同思潮）；三篇均取自 `A1_SCOPING_REPORT.md` 已核实条目。②**「4 tissues」改为写实**：「4 organs (lung, colon, pancreas, breast) and 3 tumour plus 3 non-tumour samples」——原写法易被读成 4 器官各 1 队列，实际乳腺占 3 个（1 肿瘤 + 2 正常）。③**结论句由「governed by different moments」改为经验关系 + 失效条件**：原句是机制断言，而支撑它的只有 15 单元的经验拟合；现改为「descriptive, not a mechanism」并以「斜率在器官间从 −1.59 到 −0.15」作证伪条件。**顺带更正一处我自己的误记**：该拟合是 **15 单元（3 器官 × 5 规则）**，此前在摘要自检里写成「n=3 队列」是错的。新增 F104（R²=0.8065）、F105（肺斜率 −1.5881）、F106（结肠斜率 −0.1451），产物 `results/coupling/reporting_standard/rho_sd_fit.csv`（本次新建，含分器官斜率）| 
| 2026-12-14 | 检查器加 **DOI 豁免** | 参考文献里的 `10.1093/…` 被当成统计数字，三篇引用各报一处假错。DOI 不是统计量，按格式整段剥离 |
| 2026-12-14 | **摘要 v2**（+8 条断言 F100–F103 与 F69/F99；新增分段 F100–F199） | 相对 v1 改了九处：①倍数底数（7.31→**3.97** 等）；②`epithelial`→**endpoint**；③CellTypist 句由「does not repair precision (0.377 vs 0.336)」改为「raises precision without repairing this (0.878 vs 0.744)」（a7 修正后）；④「analytically」→「by resampling」（实为蒙特卡洛）；⑤小样本断言改为引地板与半宽（旧句「neither falsifiable nor informative」被肺 rho 0.468 反驳）；⑥precision 统一用 pooled 口径（旧稿混用 median）；⑦96.7% 补条件；⑧宽区间编号改逐个；⑨期刊由 BIB 改为 Biology Methods and Protocols。新增断言：F99（胰腺 ruleA precision 0.270）、F100/F101（胰腺地板 0.804/半宽 0.279）、F102（结肠半宽 0.011）、F103（30 单元 rho vs precision 的 Pearson 0.2372，产物 `results/a6/rho_precision_pearson.csv` 本次新建）| 
| 2026-12-14 | **检查器归属规则定稿**（紧邻 + 三个必要例外） | 核心：编号必须紧跟它自己的数字，中间只允许标点/空白 + 词形后缀（-fold/倍/%）+ 至多 2 个纯字母词。三个例外各有实测理由：①**CI 组**——`96.7% [F26] of runs (95% CI 94.0-98.2%) [F27] [F28]` 里 F28 前面没有数字，接受同串编号的值；②**元信息区**——`## 写作自检` 之后（变更记录、未解决清单）不参与判定，否则「v1→v2」对照表里的旧数字会被当正文；③**阈值作定语**——「the 0.85 cut-off」与「rho≥0.85」同类，只是语序不同。同时把数值检查的 ±60 字符窗口改为「本编号之前、中间无其它编号的最近数字」，修掉 `[F86]` 拿 F85 的 0.603 比对报假错。回归：5 类正确全放行（含中文倍数、CI 三元组、log2→倍数换算），4 类错误全拦（远距借号、二数一标、中文二数一标、编号对调）| 
| 2026-12-14 | 补 **F99**（胰腺 ruleA 合并 precision 0.270） | 摘要写「pooled precision 0.270 到 0.928」，下限一直未冻结。它此前能过闸门，是因为 120 字符内有相邻的 `[F01]` 借了过去——这正是检查器已知缺口 ①。按 R3d「只进 markdown 不进断言表的数字视为未冻结」补断言 |
| 2026-12-14 | 摘要压到 298 词（BIB 上限 250–300） | 加「定向失效」数字后涨到 325 词，删掉冗余从句与重复限定语 |
| 2026-12-14 | **摘要 v3：撤回 3 处无据/错称句，补 3 处缺失定义**（+7 条断言 F107–F113，新增产物 2 张） | 第六轮审核回溯源表后发现：①**「96.7%」描述不符**——载荷分支是「按真实丰度配对、对内随机分组」的**单门控**模拟，没有「用不同规则排序供者」这一步；`p<0.05` 是**丰度组间 Mann–Whitney** 的 p，不是 rho 的 p；且该值只在 GSE198732、β=−0.35 成立（同队列 β=−0.2 为 0.3%，176078 同 β 为 0%），实测 β̂=−0.246 落在两点之间**未跑**。改为「即便门控零错判，rho 仍≥0.85 的比例」并写明是模拟、哪个结构。②**「floor」是误称**——`floor_med` 是 k=0（零错判门控）的 rho **中位**，表内本有 9 个单元位于其下；改称 `ceil_med` 并新建 `floor_gate_correct.csv`（原名产物按 R7 不动）。摘要改用更强的表述：**胰腺 n=12 时零错判门控的 rho 中位只有 0.804**，正确门控反而多半不通过——这比「不可证伪」更硬。③**a5/a7 同单元两套数**（肺 ruleA rho 0.468 vs 0.600，precision 0.753 vs 0.744）源于供者纳入不同（主矩阵要求作者成纤维细胞 ≥20，对照只要求 ≥300 细胞）；摘要补 F111–F113 写明 n。④**CellTypist 例改选胰腺**——肺两种实现 rho 均 <0.85（0.804/0.600），说明不了「假通过」；胰腺 precision 0.262→0.909 而 rho 0.885→0.938 均过线，才是干净例子。⑤**撤回「precision tracks its mean」**——15 单元复算 P~mean_d 仅 R²=0.204（t=1.83，不显著），P~sd_p 反而 0.354；R²=0.81 只属于 rho 那条。新产物 `precision_moments.csv` 留证，断言 F107 钉拟合斜率、F108–F110 钉三器官零错判门控中位 |
| 2026-12-14 | 检查器四处修正（均为「误拦真写法」，非放水） + 新增回归测试 | ①**词串边界**：原「至多 2 个纯字母词」是全局计数，`calls only 60% of the true domain in fetal pancreas [F85]` 因短语 7 个词被判「未紧邻」——规则与英文习惯冲突，只会逼出反英语写法。改为**连续词串 ≤40 字符**，词串内出现数字仍立即判违规（那才是本规则真要防的「一标多值」）。同时把循环边界 `MAX_GAP+24`（36）统一为 `MAX_RUN = MAX_GAP + MAX_WORDS_RUN`——原边界比规则本身更紧，自相矛盾。②**PVAL 误吞正文**：原先统计量前缀无左界（p/α/rho/r/P 后面跟比较符），`R2 = 0.81` 的 `r` 被当成统计量、把后面的 `2 = 0.81 … 0.67` 一起吞掉，导致「结论段数字无编号」。加负向后视 `(?<![A-Za-z])` 并把数值改为必须含小数点。③**全角负号**：中文稿用 U+2212 等三个 Unicode 负号，STAT 只认 ASCII 正负号，「−0.43」被切成 `0.43` 与断言 −0.4286 对不上。改为扫描前 1:1 映射（位置不变）。④**显示精度**：正文写「−1.59」、断言存 −1.5881，两位小数舍入上限 0.005 与旧容差 0.006 擦边；改为「按正文显示位数取整后相等的视为一致」。**回归**：新增 `code/test_writing_rules.py`（18 例：7 拦 / 11 放），每次改检查器必须跑，非零不许提交 |
| 2026-12-14 | 检查器修 5 处：①`expand_tag` 的 `int(hi[1:])` 把 "92" 切成 "2" → 区间编号静默变空集；②同一 bug 在 `scan_file` 里还有一份**内联拷贝**（修一处漏一处），已收拢为单一函数；③百分比等价（96.7% ↔ 0.967）；④有序列表项单独成段 + 续行并入；⑤CRLF 统一。回归测试：6 类错误全拦、8 类正确全放行 |
| 2026-12-14 | 新增 **R2a 编号↔数值一致性检查**（`scan_file` 增加 `POS_ALL`/`expand_tag`/`TOL_MATCH`）与**模拟参数豁免**（`PARAM`），并限定规则一致性检查只扫 R3b 分段表 | 上一版只查「有没有编号」，把 0.582 标成 [F01] 也放行。加检查后**立刻抓到摘要自检段一处错标**（β=−0.35 误标 [F26]，F26 实为 0.967）。参数豁免覆盖 β=/k=/n= 这类「怎么设的」而非「测到什么」。边界复测：单值错标✅拦、区间内无该值✅拦、参数行✅放行 |
| 2026-12-14 | 检查器连修 4 个 bug + 加 2 条新约束 | 见下：① `TAG` 正则未被替换（replace 静默失败，区间编号 `[F26–F28]` 报假错）；② 修完又出双前缀 `FF02`；③ 段落级判定会放过「多数字共 1 编号」，加**覆盖比例**约束；④ 加**距离 ≤120 字符**约束（防数字在段首、编号在段尾）。边界用例已复测：覆盖不足✅拦、表格无编号✅拦、区间编号✅通过 |
| 2026-12-14 | 补 F81–F86（摘要所需：地板、阈值三器官摆幅） | 写摘要时发现这几个数不在断言表里，按 R2 先补断言再引用 |
| 2026-12-14 | 检查器改为**段落级**判定 + 阈值豁免 | 逐行判定会因编辑器软换行误报（编号被折到下一行）；阈值型数值（rho≥0.85 / p<0.05）不是观测值，应豁免。实测三类错误仍全部拦住 |
| 2026-12-14 | 检查器加 R5 机制句扫描（`MECH`/`LIMIT_WORDS`） | AGENTS.md §2 要求机制句必须跟失效条件；机器只能查「有无限定语」，限定是否恰当仍需人工复核（AGENTS.md §7 已列为已知局限） |
| 2026-12-14 | 建立写作期闸门：`code/check_writing.py`（正文数字必须有 `[Fn]`）与 `code/gate.sh`（一条命令跑完两项检查） | 四次推翻中第 4 次是「数字与产物脱钩」，需机器断言而非人脑记忆。规则见 `WRITING_RULES.md` |
| 2026-12-14 | **更正一处符号**：15 单元 `Spearman(超出量, P)` 由 **−0.061 改为 +0.061**（p=0.83） | 冻结时复算发现原值是 +0.0612，旧稿把符号抄反。该错误从 `A5_BATCH_REPORT` §4.4 传到 `A5_Q_ADDENDUM`、`A6_BREAST_MERGE`、`A_SUBMISSION_ASSESSMENT` 共 4 处，已全部更正。**连带影响**：原来写的「15 单元为负、30 单元变正 → 符号翻转」是假结论，真实情况是「两个口径都接近零且不显著」 |
| 2026-12-16 | **A-7 / A-7b 代码审计补丁**（主表数值零变化；重生成 A7_REPORT、a7_summary、模型对比表） | 逐行复审计 CellTypist 对照代码，修 6 处：①`a7_celltypist.py` 在 `majority_vote=False` 时仍跑 HVG(seurat_v3)/PCA/leiden，结肠 `Wu_2024_Cell.COAD15`、`deVries_2023_Nature.HTO1` 在该段 loess 抛 ValueError 被记 error 丢掉（best-match 用不到这段）→ 以 `MAJORITY_VOTE=False` 门控；**未重跑结肠**，F65/F66/F69 仍为 533 供者旧值，回收 2 供者待 v2 决定；②`pos` 掩码在全集算却用 kept 长度索引（掉任一细胞即 IndexError）→ 对齐 `kept`，并落 `n_cells_kept`/`n_dropped`（本期各队列均为 0）；③`a7_summarize.med()` 偶数取上中位 → 改真中位，肺 J(A,C) 0.7525→0.7263、J(A,B) 0.7649→0.7423、结肠 J(A,C) 0.6059→0.6033（precision/rho 不变，F60–F69 不受影响）；④报告表 `n` 改为 n_ok / n_pairs，并补第 5 条边界（n_pairs 差异来自零分母端点，不是丢细胞；原 A7B 报告归因错误已改）；⑤单数据集目录（成人 4 模型）不再照抄三队列判定文案，加 `--runner` 抬头；⑥删死函数 `hermetic_adata`、改过期模型名注释、注释掉未运行的 `GSE176078` 配置；meta 增记 `model_md5`/`majority_vote`。新增 `code/a7b_compare.py` 重生成 `results/a7_adult/a7b_model_comparison.csv`（原表无生成脚本；J 口径统一为全部有定义行，共同 12 供者行自检 rho_AB 恒 0.9579），`code/a7b_curated_agreement.py` 落逐细胞一致率（AFES448/D30/TUM_13 = 97.1/98.4/97.4%）。另更正 `A7B_ADULT_REPORT.md` 两处：成人合并模型元数据 `source: TBD`，不能称「训练来源即四篇研究」（可证的是 14 标签与 Curated_annotation 逐一相同 + 逐细胞 97–98%）；「15/19 完全相等」含 4 个 0 对 0 |
| 2026-12-16 | **稿件 v2：CellTypist 成人模型网格 + 胰腺队列标签更正**（新增 F172–F186，25 个文件重登记） | ①Table 1/Table S8 的 `31f657dc` 由 `fetal normal` 改为 `normal (adult)`，来源引用由 [16] 改为 [10]（Xu et al. 2023）；Methods 4.1 增补元数据事实（20 供者、22–77 岁、disease 全 normal、4 项原始研究、3 种 assay；F181–F186，产物 `results/a7_adult/pancreas_metadata.csv`，脚本 `code/a7b_pancreas_metadata.py`）；②§2.2「胎胰」改「胰腺」，并把「只能是组织差异」改为叠加研究/assay 构成差异；③§2.6 改写为成人模型网格：三个成人单研究模型精度 0.734–0.949（F172/F173）、rho 0.866–0.982（F175/F176），合并模型 0.998/1.000（F174/F177，同源天花板，逐细胞一致率 F178–F180）；原胎胰 0.909/0.938（F120/F117）降为敏感性；F133（0.648）留在冻结清单但正文不再引用；④摘要中英文同步改写，词数压回 ≤350；⑤Methods 4.4 增补模型选择留痕与同源说明 |
| 2026-12-16 | **稿件 v2：A1 双 rho 口径**（新增 F187–F189） | 主指标保持 endpoint；§1 改写为同时定义 endpoint 与 compartment-share 两个每样本比例并声明未限定 rho=endpoint；§2.3 第 3 段限定「endpoint 口径」，其后新增一段 + Table 2 并列两口径 rho（GSE176078 0.910/0.935、GSE198732 0.748/0.899、26 样本 0.782/0.867）并主动交代 GSE198732 在 compartment 口径跌破 0.85 的翻转；Methods 4.3 补两个 rho 的定义、主次理由与「两口径不互换」；§3.4 补一句定义边界；摘要中英文同步（≤350 词仍成立）。 |
| 2026-12-16 | **稿件 v2：A1 双 rho 口径补全**（新增 F190–F198；新增 `code/a6_rho_comp.py`） | ①Table 2 扩为 ruleA 六队列（01ff5cf0 肺、05a8c945 结肠、31f657dc 胰腺、CZI_TNBC101 乳腺、GSE176078、GSE198732）+ GSE176078 全 26 样本行，endpoint 与 compartment-share 两列并列；②§2.3 补 30 单元全矩阵两口径结果：endpoint 通过 20/30、compartment-share 通过 17/30，9 个单元翻转（6 个 endpoint_only、3 个 comp_only）；③§3.4 定义边界由「两个乳腺队列更低」改为六队列双向变化并引 30 单元通过数；④Methods 4.3 补两口径已对 30 单元报告（Table S3）；Methods 5.1 S3 行与 `a_suppl_pack.py` 的 S3 同步加 `rho_comp` 列；⑤`results/a6/rho_comp_plus.csv`、`rho_comp_summary.csv` 与 `supplementary/Table_S3_unit_matrix.csv`、`Additional_file_1.xlsx`、`README.md` 重建。 |
| 2026-12-17 | **A-7 产物同步为 DSH 复现版 + S1 行序稳定化**（无新增断言；F60–F69、F116–F120 全过） | ①用 `PaperA_DSH_check/results/a7*` 替换本地与 `PaperA_manual_check` 的旧 A-7 产物（25 个文件 md5 变更）：结肠 `05a8c945` 供者 533→535（回收 2 个此前被 loess 异常丢弃的供者），`jaccard_author_celltypist_median` 0.6033→0.6004、`jaccard_ruleA_celltypist_median` 0.3926→0.3922、`precision_ruleA_pooled` 0.8061→0.806；F65/F66 的 rho 0.973/0.957 不变，F69 0.806 仍在容差内；`celltypist_*.csv` 由 26 列增至 28 列（补 `n_cells_kept`、`n_dropped`），`a7_domains.csv` 的 `n_dropped` 由空填 0；`a7_adult/` 四个模型目录同步刷新（数值不变，仅 meta 与行尾差异），`A7B_ADULT_REPORT.md` 保留；②`code/a_suppl_pack.py` 的 `build_s1()` 按 `(dataset, donor, gsm)` 稳定排序后写出，使 S1 CSV 与 xlsx sheet 行序不随上游 `gate_per_donor_all_plus.csv` 行序漂移；重建 `supplementary/` 后两端 `Table_S1_per_donor_contingency.csv` md5 同为 `d5a2a834…`（704 行）。 |
| 2026-12-17 | **稿件 v4：DSH v3 复核 F8 残余口径与文字修订**（断言值零变化；229 条仍全过） | ①**纯度指标命名**：Methods 4.3 改用独立面板定义 `purity_outInd`（`purInd`），并区分字面单标记 `pur1`/`pur2`（Table S7 仅作对照）；§3.3 中英文同步点明 18/18 是 `purInd` 口径。②**D2/D3 阈值分叉**：Methods 4.3 写明 D2 用单一 0.15 阈值、D3 用 0.5/0.15/0.15 三档；Fig. 6 图注中英文同步，不再把三档写成整张 Fig. 6a 的统一规则。③**Methods 4.1** 补 `MIN_NONFIB`（≥100 other cells）保留条件，与 Table S8 一致（390 保留供者无变化）。④**图 1 图注** 0.513→0.512（与 F12、Fig. 3 统一），并修字面 `/n`；`34_figA1.py` 注释同步。⑤Methods 4.3 “Lines and targets” 明确 0.60 线在 Fig. 1b 为 per-sample、Figs. 2/5c 为 pooled。⑥`floor_gate_correct.csv` 的 `rho_minus_ceil` 改为沿用源表 `rho_minus_floor_med`（结肠 ruleA 0.0152→0.0151；S6 与 xlsx 重建），`a_suppl_pack.py` 在 README 加 `floor_*`/`ceil_*` 列名映射；`a_text_support.py` 的 purity_threshold_low 备注改为 D2 单阈值/D3 三档下界。⑦F108–F110、F144、F248–F251 描述更新（不再是「零错判门控」）；Fig. 6 图注表源文件名改为 `r2_donors.csv`。 |
| 2026-12-17 | **新增 a8 决策表断言 F255–F273**（新脚本 `code/a8_decision_table.py`，产物 `results/a8/decision_table.csv` 30 行、`results/a8/decision_metrics.csv` 21 项；既有 229 条断言零变化） | 投稿前评估 §三.4 要求量化「漏放多少、误排除多少」：endpoint ρ≥0.85 的 20 单元中 2 个 pooled precision<0.60（漏放率 2/5 = 0.400），ρ<0.85 的 10 单元中 7 个 precision≥0.60（误排除率 7/25 = 0.280），不一致 9/30 = 0.300；四格 18/2/7/3 与 F159–F162 逐格对账一致；区室占比口径敏感性：过线 17、漏放 1、误排 9、不一致 10/30 = 0.333。**未改任何既有结果表**，仅新增 `results/a8/` 两表并登记 md5；稿件正文尚未引用，引用时按 R2 先标 [Fn]。 |
| 2026-12-17 | **外部评审后 P0/P1/P2 修订：新增断言 F274–F303**（a8 阈值敏感性 6 行、a9 单元依赖敏感性 4 表、a10 过离散敏感性 24 行；新增脚本 `a8` 扩写、`code/a9_unit_sensitivity.py`、`code/a10_overdispersion_sensitivity.py`；既有 248 条零变化） | ①a8 扩写 `threshold_sensitivity.csv`：rho 工作线 0.80/0.85/0.90 × endpoint/comp 两口径；endpoint 0.80 漏放 3/5=0.600、0.90 误排除 12/25=0.480（不一致 14/30=0.4667）；comp 0.90 误排除 10；0.85 行与 decision_metrics 逐格对账（自检 E）。②a9 四表：总体 Pearson 0.2372 / Spearman 0.1996；逐队列 r 从 −0.4527（胰腺）到 0.9525（肺）；留一队列 r 0.0207–0.5458，留一规则 0.0243–0.3683；朴素 bootstrap 95%CI [−0.1436, 0.6445] vs 队列整块重抽 [−0.1825, 0.7633]；结肠 285/390=0.7308 供者，供者数加权 r 0.2690。③a10 beta-binomial 敏感性（ICC 0/0.01/0.05/0.10，2,000 次，seed 0；ICC=0 复现 F108/F110/F109）：ICC=0.05 时中位 rho 胰腺 0.5744、肺 0.6143、结肠 0.8726（半宽 0.3961/0.3215）；ICC=0.01 胰腺 0.7113、ICC=0.10 0.5029。 |
| 2026-12-17 | **prevalence 核查回写：新增断言 F307–F311**（新增 `code/a11_prevalence_check.py`、`results/a11/literature_cutoffs.csv` 5 行；既有 281 条零变化） | ①正文 §1 第 4 段与 Methods 4.3 写明已发表投影工具在**单细胞层**以相似度/相关阈值放行：scmap 默认 0.7（簇级）/0.5（细胞级）；clustifyr 最小相关阈值 0.4–0.5，0.8×最高相关是相对规则、非绝对通过线；本稿 0.85 只是 working line，定向 PubMed tiab + PMC OA 全文核查未检出跨供者 pseudobulk 0.85 通过线的发表先例（不作流行率估计）。②§3.4 limitation 增一句（阈值同样未外部标定；已发表阈值仅作用于单细胞层且更低）；新增 [38]–[39]。③外部 AI 审计中未核实的 0/40、7.5% 等计数**未写入正文**，见 `manuscript_review/Prevalence_audit_resolution_2026-12-17.md`。 |
| 2026-12-18 | **外部审稿（Manuscript_review_draft_v4）文本修订：新增断言 F312–F315**（全 30 单元 rho / pooled precision 最小与最大值；既有 286 条零变化） | ①摘要与 §2.1 原先把 6 个基线（ruleA）单元的范围写成 30 个单元的范围；现分开报告：6 个基线单元为 0.468–0.983 与 0.270–0.928，全 30 单元为 −0.2314–0.9975（F312/F313）与 0.1348–0.9876（F314/F315）。②`0.60` 线改称「0.60 pooled-precision line」，逐处标明 pooled / median，并将四格计数明确为 precision-only 敏感性，点名 GSE198732 recall 0.645 反例。③R3 与 D2 解绑（R3 需逐细胞参考标签，仅 D1 可得）；Fig. 6a 图内文字尚待重绘。④稀释公式补 `q_i` 条件；β 段补「点估计、无 CI、2β/ln2 为代数恒等式」限定；§4.5 null 族改为准确描述（检验对象为 compartment share，误差随随机化组标签）并撤回 false-pass 解释；Fig. 4e 图内文字尚待重绘。⑤Methods 补 ruleA margin 0.05、ruleC 构建细节、QC/ambient 说明、CELLxGENE 文件级 ID 与 md5 校验和、软件版本、代码 commit/新归档占位；§3.4 补谱系范围边界。⑥`check_writing.py` 增 VERSION（三段版本号）与 `margin =` 参数豁免；`test_writing_rules.py` 增 2 例。 |
| 2026-12-18（图表修订） | **零效应家族重跑 + Fig. 1/2/3/4/6 重绘：F26–F29 期望值随产物更新，新增 F316–F320**（断言 290→295 条；主分支三表 md5 未变） | ①`31_coupling_sim.py` null 分支原先耦合挂在随机化组标签上（误差随组别变化），且 `_summ_null` 联合比例用区室占比检验；β=−0.35 的 96.7% 假证书率是设计缺陷，撤回。现改为：按参考定义丰度配对、对内随机分组，耦合挂在样本自身丰度半区 h；检验为占比与终点的双侧 Mann–Whitney。重跑后 `null_fpr.csv`：rho_pass_and_sig 全为 0（F26 0.967→0.000、F27 0.940→0.000、F28 0.982→0.0126、F29 仍 0），新增 F316（GSE198732 β=−0.35 rho_pass 0.990）、F317（GSE176078 同处 0.850）、F318/F319/F320（fpr_ep 0.0467/0.0767/0.0033）。②Fig. 4 重绘（图幅 16.6×10.6）：面板 e 改画 rho 过线率（实线）与终点检验拒绝率（点线），占比检验 0% 图内注明；A4 图注重写 e 段与缺口 2/3；Methods 4.5 null 段重写。③`35_figA6.py` 面板 a：D1 `R0-R3 all available`、D2 `R0 + R1 (+R2)` 并注 `R3 needs per-cell labels`；重绘 A6。④`34_figA1.py`：b 纵轴 `samples (one per donor), ranked`、图内 `conventional`→`working line`；重绘 A1。⑤`32_figA2.py`：每点标 `median P` 与 `pooled P`、`CZI/ARTEMIS`→`CZI_TNBC101`（F163/F164 选择子同步）、`conventional`→`working line`、`P = 0.60`→`precision line  P = 0.60`；重绘 A2，`A2_points.csv` cohort 更名。⑥`30_dilution_sim.py` 图内 `conventional`→`working line`；用已存 `results/dilution/` 表重绘 A3（模拟未重跑）。⑦`a_suppl_pack.py` 重建 Supplementary（Table_S5 含新 null_fpr；Additional_file_1/4/5 xlsx 时间戳更新），`figures/README.md`、A1 图注 `one point per sample`。⑧标题页 Methods 词数 3,444→3,487。 |
| 2026-12-18（第二谱系预注册） | **新增 F400–F499 段（预留），预注册第二谱系（non-CAF）公共数据验证的定义**：KPMP 肾 scRNA v1.5（dataset_version_id `08648660-9898-4644-a9a1-ff3a159a0041`，md5 `f2325e948d5b870f083c5ffe2561a9ee`，225,177 细胞 / 77 供者，目标上皮）与 OneK1K PBMC（`1e44db10-b572-46cc-adae-dcc7acd44ca6`，md5 `3a21c0752190ab5cb53aeef84c49d9f5`，1,248,980 细胞 / 981 供者，目标 T 细胞）；冻结文件 `configs/lineage2_panels_frozen.json`（md5 `447d0240f9d83e6774778413b6955db7`）与 `LINEAGE2_PANEL_FREEZE.md`；既有 295 条断言零变化 | 审稿意见「只测了一个谱系 / 样本量小」；KPMP 的四区间 / 审计 panel 与 paper A 完全一致（仅目标从 fib 换成 epi），OneK1K 的 PBMC 四区间 panel 为预注册新定义；冒烟只作技术验证、未据其结果改基因或阈值；正式全供者运行在此之后，结果断言随后按 F400+ 补入 |
| 2026-12-18（第二谱系断言 F400–F499） | **新增 100 条断言**（F400–F411 规模、F412–F443 KPMP 5 规则 × 5 指标 + 2 个 ruleC 供者计数、F444–F475 OneK1K 同构、F476–F487 概览过线计数与极值、F488–F499 决策四格）；产物为 `results/lineage2/` 的 `summary_lineage2_scale.csv`、`summary_lineage2_units.csv`、`summary_lineage2_overview.csv`、`decision_lineage2_counts.csv`；正式运行：KPMP 77 供者 73 ok / 4 skipped，OneK1K 981 供者 975 ok / 6 skipped，error 均 0；汇总改按 paper A `a5_summarize.py` 口径把 called=0 供者计入 pooled 分母（KPMP ruleC n=73、rho n=60，OneK1K ruleB n=975、rho n=974）；既有 295 条断言零变化 | 外部审稿意见「只测了一个谱系 / 样本量小」；正文新增 §2.7、Methods 4.7 与 Fig. 7 |
| 2026-12-18（第二谱系复审收尾：正文舍入与投稿清洗修正） | **更正正文三处三位小数舍入**：F432 pooled recall 0.566→**0.567**（真值 0.566528）、F433 pooled ratio 0.572→**0.571**（真值 0.571451）、F446 正文 §2.7 的 PBMC 精度上界 0.991→**0.990**（真值 0.990475；表 3 原已写 0.990）；**断言期望值未改**（F432=0.5665、F433=0.5715、F446=0.9905 仍按产物四位小数钉住）；修复 `code/40_clean_submission.py` 的 `R2→R²` 全局替换（误把基因 `FCER2`/`CR2`、报告项 **R2** 与 Fig. 6 图注 `(R2)` 改成上标；源文件统计量本就写作 `R²`，该替换已删除；`code/40_clean_submission.py` md5 随之更新，manifest 由 `--audit` 重算）；受影响文档：`01_main_body.md`、`02_main_body_zh.md` 与由此重建的 `manuscript/submission/*`、`Manuscript_submission_v5.docx`、`Manuscript_review_draft_v5.docx`；`results/` 无改动 |
| 2026-12-19（外部评审 P1 #7：补 β 的 bootstrap CI） | **新增 F500–F503**（断言 395→399；新增产物 `results/coupling/beta_bootstrap_ci.csv`、脚本 `code/a15_beta_bootstrap_ci.py`）：GSE176078 β̂（−0.158 [F20]）的 95% CI −0.343 [F500] 至 0.007 [F501]（含零），GSE198732 β̂（−0.246 [F21]）−0.372 [F502] 至 −0.125 [F503]（不含零）；主方案 = 供者级非参数 bootstrap（10,000 次重抽、seed 0、重抽内重取中位切分再算合并产额比、percentile 区间）；固定切分 pairs bootstrap 为敏感性（176078 [−0.330, 0.002]、198732 [−0.381, −0.141]），结论同向；`empirical_coupling.csv` 的 β̂、恒等式与既有 395 条断言零变化；正文 §2.5、中文对照、Methods 4.5、`03_methods.md` 5.1 的 S4 行描述与 `a_suppl_pack.py`（S4 追加 CI 列）同步；`05_title_page.md` 词数刷新 | 外部评审 v4 #7「β 无 CI；2β/ln2 由同一 split 定义」；原处置为降格措辞（无区间），现实际补供者级 CI；关联 p 值仍检验秩耦合而非 β |
| 2026-12-19（外部评审 P1 #7 续：连续丰度敏感性） | **新增 F504–F521**（断言 399→417；新增产物 `results/coupling/continuous_abundance_sensitivity.csv`、脚本 `code/a16_continuous_abundance_sensitivity.py`）：供者级 log–log OLS 斜率 GSE176078 −0.230 [F504]（95% CI −0.378 [F505] 至 −0.044 [F506]）、GSE198732 −0.376 [F507]（−0.528 [F508] 至 −0.274 [F509]）；Theil–Sen 稳健斜率 −0.116 [F510] / −0.423 [F511]（CI 分别 −0.316 [F516] 至 0.012 [F517] 含零、−0.629 [F518] 至 −0.276 [F519] 不含零）；切点 q=0.35/0.65 的 β̂ 分别为 −0.182 [F512] / −0.197 [F513] 与 −0.233 [F514] / −0.228 [F515]；连续斜率隐含高/低产额比 0.711 [F520] / 0.652 [F521]，对照实测 0.730 [F95] / 0.612 [F96]；恒等式、既有 399 条断言与既有产物零变化；正文 §2.5（中英）、Methods 4.5、§5.1 S4 行描述与 `a_suppl_pack.py`（S4 追加连续敏感性列）同步；`05_title_page.md` 词数刷新 | 外部评审 v4 #7「加 donor bootstrap CI 与连续丰度敏感性」；CI 已补（F500–F503），本轮补连续/切点敏感性；它只显示符号与切点稳健，不改变 β̂ 作为中位切分实测锚点的地位 |
| 2026-12-19（治理脚本目录整理） | **数字与产物零变化**：写作闸门、构建链、独立复现三类脚本迁入 `code/governance/{gate,build,repro}/`；各脚本 `ROOT` 解析改为新层级，`freeze_manifest.json` 由 `--audit` 重算（登记文件 279 → **286**：新增纳入 `code/governance/` 下此前未登记的 7 个脚本，417 条断言全过） | 把治理脚本与 `code/` 下分析脚本分开，便于整套复用到其它项目；只改脚本位置与路径常量，未改断言、期望值、结果产物或正文数字 |
| 2026-12-19（外部评审后 v9 定向修订） | **修正 F158（12→13），新增 F522**（断言 417→418；F158 改指 `results/dilution/sim_input_all26.csv` 的 `a`=13，F522 记 `tp`=12：最极端一例 GSM5354533 的作者注释参考 13 个、真阳 12 个；旧值取自 `sample_precision_summary.csv` 的 `worst_reference`，该字段实为真阳）；`results/coupling/r2_calib/r2_operational.csv` 由 `code/a_r2_calib.py` 追加 0.30/0.50 两档（18→24 行，前 18 行逐格相同），S7 相应更新；`a_suppl_pack.py` 更新 S1（新增 `_endpoint_author` 与按参考端点重算的 `_d`）、S3（新增 `n_in_rho` 与中位列）、并新增 Additional file 6（S9 逐样本 26 行、S10 第二谱系逐供者 1058 行、S11 过离散 24 行）；图 1b 标注与 Fig. 5a 轴标签重绘（`A1_problem`、`A5_benchmark`）；2×2 叙述改描述性标签（保留计数与 recall，不再用 false-exclusion）；摘要/结论写入受试范围（250 词）；Methods 4.3/4.5 改 `p_i`/`k` 并删修订痕迹与 Wilson 承诺；同步 `00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、图注与 `claims.json` C9 | 外部评审（2026-12-19）指出的 s1 位移基准、13/12 混用、S7 缺 0.30/0.50、附材缺逐样本与第二谱系表、2×2 标签与措辞、摘要未限定受试范围；标题按作者决定不加限定 |
| 2026-12-19（v9 补修：列名、引文与 Additional file 2） | **新增 F523；文件 md5 更新**（断言 418→419；`results/natural/176078_per_sample_precision.csv` 仅把 `n_author_caf` 改名为 `n_tp`，值不变；`a_text_support.py` 的 `worst_reference` 改读 `sim_input_all26.csv` 的 `a`，`sample_precision_summary.csv` 的该值 12→13（F523）；正文 §1 第 2 段补引 [7]，Methods 4.6 补引 [37] 并写明生成式 AI 使用与署名政策；`04_references.md` 状态与落位同步；`a_suppl_inclusion.py`、`a_std_sim.py`、`34_figA1.py` 改读 `n_tp`/`a`；`a_suppl_rules_pdf.py` 重建 Additional file 2，其 ruleC 段落与 Methods 4.2 同步；`figures/A1_caption.md`、`results/natural/README.md` 同步） | 外部评审/作者指出：原表列名实存真阳、文献表 [7]/[37] 未在正文出现、Additional file 2 仍落后 Methods 4.2 |
| 2026-12-19（外部评审后 v10 定向修订） | **修正 §2.5 四格 17→16，新增 F524–F537**（断言 419→433；F524 = a8 决策表 comp_pass_pass_n 16（原正文误写 17）；F525–F528 = 第三界标定单元（S12）胰腺 ruleA/markerCOL1A1 的 off_true_med 0.525/0.5068 与 purInd_med 0.1823/0.1742（约 2.8–2.9 倍低估）；F529–F535 = r2_operational 的 purInd 在 0.15 与 0.5 的双向代价（n_pass 76/114、n_flag 56、pass_bad_n 7/40、flag_good_n 5/0）；F536–F537 = 肺 15、胰腺 12 供者；`code/a_r2_calib.py` 为 r2_operational.csv 追加 pass_bad_n/flag_good_n 计数列并重跑（前三列值不变）；`a_suppl_pack.py` 新增 S12（r2_units.csv，10 行，入 Additional file 6）、S2 拆列（a5gate 314 / GEO 5）、S3 补 q_bh、S9 补 cid/endpoint/reference_endpoint/cells_total 并列 26 样本 rho 自检、S7 计数列，附 README 同步；`build_review.py` 改读仓库根 figures/、`build_docx.py` 增 7/7 md5 自检；重绘 A2/A6/A7（A1/A5 重绘后字节未变）；正文 §2.5/§3.2/§3.3、中文对照、Methods 4.1（删 fetal normal 修订句）/4.2（ruleB 方法性线程说明、删 ruleA 修订句）/4.3（删字段名与修订语、加 state contrast 定义、删 wrongly excludes）/4.5（Wilson [22] 仅用于零效应队列、BH [21] q 与 t 近似说明）/4.6（删 10/27 修订语）/5.1（S2/S3/S7/S9/S12）同步；`00_abstract_v1.md` 246 词（含节标签 249）、标题加 fibroblast/CAF 限定（README、CITATION.cff、cover letter、题名页、`40_clean_submission.py` 同步）；`06_declarations.md` 与 `40_clean_submission.py` 内联声明改 dataset identifiers 并补四个 UUID；`04_references.md` 引用位置更新；`a_suppl_rules_pdf.py` 重建 Additional file 2 | 外部评审 v9 指出的 s1 四格错算、第三界双向代价缺失、标题范围、修订痕迹、S7/S12 支撑与声明口径 |
| 2026-12-19（v10 后：终点基因与高变基因集核查） | **新增 F538–F546**（断言 433→442）：`code/a_hvg_check.py` 在远端按冻结管线逐步骤重放 390 个供者，记录终点基因 SFRP4 是否入选 ruleB/ruleC 聚类用的 2000 个高变基因，并核对重放的 ruleB/ruleC 调用数与 `results/a6/gate_per_donor_all_plus.csv` 一致（390/390）；`code/a_hvg_merge.py` 合并为 `results/a11_hvg/hvg_per_donor.csv` 与 `hvg_summary.csv`（原始分队列表 `hvg_*.csv` 同目录保留）；入选供者 290/390（肺 15、胰腺 5、结肠 194、GSE176078 21、GSE198732 26、CZI_TNBC101 29）。补充材料新增 Table S13（Additional file 6，390 行）；Methods 4.2 加一句说明、5.1 同步 | 外部评审：主终点标志物全文未定义；补终点前先核查其与门控的独立性 |
| 2026-12-19（v12：敏感性终点基因 COL4A1 + 正文命名为 SFRP4） | **新增 F547–F564**（断言 442→460）：`code/a_endpoint_candidates.py` 在远端统计 61 个候选基因（六队列 390 供者）的作者注释成纤维细胞阳性比例与高变基因入选，`code/a_endpoint_rank.py` 按预先规则（不在任何门控面板、六队列均存在、六队列中位数均在 0.10–0.90、并列取最接近 0.50）选出 7 个；作者选定 COL4A1（`results/cand/candidate_ranking.csv`）；`code/a_endpoint_sens.py` 逐供者重放冻结管线，核对 390/390 供者的规则调用数与 SFRP4 终点块与冻结表一致后，写出 COL4A1 终点块（`results/a12_sens/raw/`、`sens_per_donor.csv`）；`code/a_endpoint_sens_analysis.py` 汇总 30 单元 rho、四格表、位移分解与状态对比（`results/a12_sens/` 5 张表）。正文 §1 与 Methods 4.3 写出终点基因 SFRP4（log1p(CP10K) >= 1，六队列一致）；§2.1 与 §2.5 的「弱相关」「状态对比放大」改为按终点基因限定的表述，§2.5 末尾新增敏感性终点段落；补充材料新增 Table S14–S17（Additional file 6）；中文对照与摘要 Background 同步（摘要仍 ≤250 词） | 外部评审：主终点标志物未定义；敏感性终点基因按预先规则选取并重算依赖终点的量 |
| 2026-12-19（v12 复核修正） | **新增 F565–F568**（断言 460→464）：§2.5 敏感性段补一句边界——两终点阳性比例不同（SFRP4 胰腺 0.031、结肠 0.062；COL4A1 六队列 0.246–0.525，`results/cand/candidate_ranking.csv`），基因与阳性比例未被分开；同时更正 §2.5 区室占比四格表标签（1 个为 rho 过线而 precision < 0.60，即 F268，原文误写 meeting the precision line only），Fig. 2–4 图注首次 endpoint 处标注 SFRP4（Methods 4.3），cover letter 第 1 条加主终点限定与 COL4A1 敏感性一句 | 2026-12-19 内部复核（形态一致性 + 表述准确性） |
| 2026-12-19（v13：外部评审 v10 意见 1–5 修复） | **新增 F569–F570**（断言 464→466）：摘要 Results 的丰度对比例改用证据较强的 GSE198732（`coupling/empirical_coupling.csv` 的 comp_true_lfc 1.522 → 2.87 倍、comp_obs_lfc 0.813 → 1.76 倍）；参考文献 [1] 作者更正为 Andreatta M, Berenstein AJ, Carmona SJ（Crossref DOI 10.1093/bioinformatics/btac141）；摘要 Conclusions 改「with per-cell labels」并把报告集改为「warning signals for further checks」；§3.1 改「a pass is not a reliable substitute for a measured precision」；§3.3 与 Methods 4.3 的 R1 哨兵、R2/D3 阈值改「提示进一步核查的预警信号」而非严格排除；§2.5 与 Methods 4.5、Fig. 4a 图注写明 β 为两半合并产额因子（Σcalled/Σauthor）的半对数比并区分逐样本口径；Fig. 2b 图注/图内标注更正竖直距离为界差（ratio<1 时 1−precision，ratio>1 时 FN/called），Fig. 5c 图内改「precision line 0.60」，Fig. 6a 改「flag, further checks / not flagged」；重绘 A2/A5/A6；中文对照同步 | 外部评审（针对 v10）第 1–5 条 |
| 2026-12-19（v14：第三方评审对 v13 意见 1–5 修复） | **新增 F571–F575**（断言 466→471）：`code/a_endpoint_sens_analysis.py` 新增判定翻转计数与按规则分层的 rho–precision 相关（ruleB+ruleC n=12、ruleA n=6、三条非聚类规则 n=18，Pearson/Spearman），`results/a12_sens/endpoint_sens_summary.csv` 33→38 数据行（Table S14 同步 38 行、`a_suppl_pack.py` 自检表同步）；摘要 Results 增补敏感性终点 COL4A1 一句（16 个单元过线、14 个判定翻转）并等量压词，`cleared it` → `cleared 0.85`；§2.1/§2.5/§3.4 按规则分层重写 rho–precision 关联（0.54 主要由两条聚类规则承载、并非所有规则一致；COL4A1 进入 337/390 位供者的高变基因集），§2.1 末句改「a pass at the threshold is not a reliable substitute for measured precision」；全稿删除「third bound / three bounds」与「off-target purity」提法（改 R2 诊断 / off-target fraction，中文「非目标占比」），Methods 4.3 补 D2 合并调用比读数口径（合并比对照哨兵、供者中位并列报出），Fig. 5b 竖条改为端点抽样分布 2.5–97.5 百分位（每队列 2,000 次抽签），图注与脚本同步；重绘 A2（b 图例移左下空白区）、A5（b 阈值标签与说明框右移避让）、A6（术语与 R2 诊断）；中文对照、cover letter、`figures/README.md` 同步 | 第三方 AI 对 v13 的 8 条审评（`manuscript_review/External_review_v13_points_analysis_2026-12-19.md` §7） |
| 2026-12-20（v15：第三方评审对 v14 意见 1–5 修复） | **新增 F576–F577**（断言 471→473）：Fig. 6b 实测点改为与曲线同一合并计数口径（`code/35_figA6.py` panel_b：x = 合并调用比 `ratio_pooled`，y 按 ratio>1/<1 取 `precision_pooled`/`recall_pooled`；GSE176078 (1.58, 0.628)、GSE198732 (0.70, 0.645)，两点均在各侧精确界内），删除未用的 median-ratio/pooled-precision 混用常量，重绘 A6，图注中英/Alt 与出处表同步；摘要 `flipping 14 rho-line verdicts`（`(73 donors)`→`(73)` 抵消 1 词，仍 247/250 词）；Introduction 改「uses only the reference annotation and no external truth」；COL4A1 选取限定为 `before any COL4A1 correlation` 并注明数据依赖的敏感性分析（§2.5、Methods 4.3、S17 描述、中文同步）；Methods 4.3 状态对比分母 `d_high/d_low` 改 `n_high/n_low`（与位移 `d_i` 区分）；§2.5 `true one` 改 `reference-defined log-fold change`（中文「参考定义值」） | 第三方 AI 对 v14 的 6 条审评（`manuscript_review/External_review_v14_points_analysis_2026-12-20.md` §8；第 6 条元数据占位符未动） |
| 2026-12-21（v37：第三方审阅 P0/P1/P2 修订，qstf6617 交接） | **新增 F600–F632**（断言 473→506，+33；新增分段 F600–F699）：`code/a17_inclusion_exclusion_bounds.py`（容斥下界 `LB_TP = Σ_i max(0, called_i + author_i − N_i)`，F600–F610）、`a18_precision_line_sensitivity.py`（合并精度线 0.50/0.55/0.60/0.65/0.70，F611–F616）、`a19_rulec_exclusion_sensitivity.py`（排除 ruleC 后的 24 单元与 COL4A1 Pearson 分层，F617–F626）、`a20_non_caf_yield_abundance.py`（非 CAF 逐供者产额–丰度相关，F627–F629）；产物 `results/v37_review/{inclusion_exclusion_bounds,inclusion_exclusion_summary,precision_line_sensitivity,rulec_exclusion_sensitivity,non_caf_yield_abundance}.csv`；摘要 Conclusions 改「上界 + 仅当两个域几乎穷尽样本时才有下界 + non-CAF 未检验 rho-pass/precision-fail 格」；正文 §2.1 补 ruleC 使用作者标签与排除敏感性、§2.2 组织水平差异改 consistent with、§2.3 抽样参考定位、§2.5 精度线敏感性与双口径、§2.6 双精度口径、§2.7 ruleC 排序更正、§3.1 三队列交叉验证、§3.2 容斥下界段、§3.4 分层补值；Methods 4.3/4.5/4.7/5.1；Fig. 4b 负侧点 F630–F632 与 Fig. 5 的 label-using 图注；**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`03_methods.md`、`figures/A4_caption.md`、`figures/A5_caption.md` | 第三方 AI 对 v36 的审阅意见（落地记录见 `manuscript_review/Changelog_v37_2026-12-21.md`） |
| 2026-12-21（v37 修订：独立审核 R-1–R-6 落实） | **正文与台账修订，未新增断言**（断言仍 506）：§2.7 yield–abundance 句改「is consistent with … association」并补失效条件与共用参考计数说明（R-2，F413/F414/F627–F629）；§2.1 写明 ruleB 单用 6 单元 0.766 [F621]、ruleB+ruleC 12 单元 0.80 [F571]、排除 ruleC 的 24 单元 0.491 [F622]（R-4）；§3.2 补逐供者正条件 `called_i + author_i > N_i`，并写明 non-CAF 正下界来自目标谱系占比、CAF 逐供者下界最高 0.235 [F602]（R-6；摘要受 250 词上限未改，仍 246/249）；`a19_rulec_exclusion_sensitivity.py` 的 `rulec_units_passing_rho` 由字面量 5 改为按 `decision_table.csv` 推导（R-5，结果表数值未变）；`claims.json` 增 C10–C13（R-3）；上一条为 v37 本身的变更登记（R-1）；**受影响文档**：`01_main_body.md`、`claims.json`、`code/a19_rulec_exclusion_sensitivity.py`，以及由同源重建的 v38 交付物 | 独立审核报告 `manuscript_review/Independent_audit_v37_2026-12-21.md` R-1–R-6 |
| 2026-12-21（v39：第三方对 v38 的审阅 M1–M4/P1/P2 修订） | **新增 F633–F639**（断言 506→513，+7；新脚本 `code/a21_review_v38_support.py`，新产物 `results/v37_review/review_v38_support.csv`）：F633/F634 kidney ruleA 两域占全部细胞 0.5054/0.7495、F635 过供者总数供者数 63、F636/F637 SFRP4 排除 ruleC 后 Pearson 0.1951/Spearman 0.0609、F638/F639 PBMC ruleC 两域占比 0.9443/0.7075。M1：`code/35_figA6.py` 面板 a 注记删除绝对「no lower bound」，改为两计数上界 + 以每供者 N_i 为第三计数的容斥下界；D2 框与 `figures/A6_caption.md` 的 R0 纳入 N_i 与绝对计数；§3.3 R0 同步（R0 可算 §3.2 下界、不需逐细胞标签）。M2：`code/31_coupling_sim.py` 面板 a–d 的 true→reference 改为 reference-defined / reference，面板 d 标题收窄为「State bias depends on error mode」，面板 f 四个格子限定为同质情形的 |beta|=0.35，橙点只保留 GSE176078（GSE198732 为 5/26 过判的混合情形，不放入 state unchanged 格，改注 +0.39）；图注首句与面板 d/f、Alt text、中文对照同步。M3：摘要 Conclusions 与 §3.2 末句的下界正性条件改为「同一供者内 called 与 reference 计数之和超过其总细胞数」，§3.2 补 kidney ruleA 两域占比反例（F633–F635）与 pooled/逐供者正部区分。M4：摘要 Results 五规则处写明 four label-free, one label-using；§2.1 补 SFRP4 排除 ruleC 后 0.195 [F636]/0.061 [F637]。P2：§2.3 errors→error patterns、§2.5 首句改为「biases the state contrast only when…; the abundance contrast is compressed whenever beta is nonzero」、§3.3 four quantities→four items；Methods 4.3 指向 a21；`claims.json` 更新 C10 并增 C14；`02_main_body_zh.md` 同步。**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`03_methods.md`、`02_main_body_zh.md`、`figures/A4_caption.md`、`figures/A6_caption.md`、`figures/A4_coupling.png/.pdf`、`figures/A6_workflow.png/.pdf`、`claims.json`，以及 v39 交付物 | 第三方 AI 对 v38 的审阅 `PaperA_v38_review_zh.md`（落地记录见 `manuscript_review/Changelog_v39_2026-12-21.md`） |
| 2026-12-21（v40：第三方对 v39 的复审 R1–R4 修订） | **未新增断言**（断言仍 513），**未改任何 results 表**；改动为正文、图内标签、图注与模板字段：R1：§2.5 首句改为两种对比分开表述——丰度对比乘以 exp(2β)（β<0 压缩、两个实测队列皆是；β>0 放大），状态对比取决于失效方向（过判使其偏向与丰度偏倚相反的方向，漏检仅在全部样本都低于 parity 时接近零，一旦产额跨过 parity 偏倚回来）；撤回 v39 的「only when … across parity; compressed whenever beta is nonzero」总述（与 §2.5 前文及 Fig. 4d/f 相抵）；`02_main_body_zh.md` 同步。R2：`code/35_figA6.py` D3 框首行「R0 + R2 only」改为「R2 only (no reference counts, no N_i, no lower bound)」，与扩大后的 R0 定义及图注一致；`figures/A6_caption.md` 的 D3 句与 Alt text 补「无参考计数、绝对参考计数与下界不可得」，来源行补 B4；重生成 `figures/A6_workflow.png/.pdf`。R3：摘要 Results 改为「two [F261] missed the 0.60 [F253] pooled-precision line; of 10 [F257] below 0.85 [F252], seven [F262] reached 0.60 [F253]」，并把 (73)/(975) 补成 (n=73)/(n=975)；摘要词数 246/249→245/248。R4：`code/governance/build/build_review.py` 审阅版首页横幅由硬编码 v37 改为读版本参数 VER（v39 审阅版内容为 v39 但横幅仍写 v37）。**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、`figures/A6_caption.md`、`figures/A6_workflow.png/.pdf`、`05_title_page.md` 与 v40 交付物 | 第三方 AI 对 v39 的复审 `PaperA_v39_review_zh.md`（落地记录见 `manuscript_review/Changelog_v40_2026-12-21.md`） |
| 2026-12-21（v41：第三方对 v40 的审阅 M1–M4 与次要意见修订） | **新增 F640–F671**（断言 513→545，+32；F600–F699 段内顺延，新脚本 `code/a22_review_v40_support.py`，新产物 `results/v37_review/review_v40_support.csv` 41 行）：F640/F641 GSE176078 `COL1A1` 的 pooled rho 0.9071 / precision 0.5393；F642/F643 median 判据 `pass_fail` 3 / `pass_pass` 17；F644–F647 median 判据下 3 个 `pass_fail` 单元的 precision 与 rho（GSE176078 ruleB 0.5929/0.8864、CZI_TNBC101 COL1A1 0.5918/0.8695）；F648 两判据分类不同单元数 5；F649–F652 留一敏感性（去 ruleB、去 COL1A1、两者都去下的 pooled `pass_fail` 1/1/0，median 1）；F653–F658 肺/结肠/胰腺 CellTypist pooled recall 与 ruleA 对照（0.8216/0.9747、0.965/0.7327/0.9511、0.7743）；F659–F666 成人/胎儿模型配对 recall/precision/rho 与 Muraro 调用数 254（Fasolino 0.3744、Tosti 0.9306/0.7361、Muraro 0.1092/0.9152、combined 0.9964、fetal 0.743）；F667–F671 各成人模型与胎儿模型的配对供者数（15/15/12/15/14）。M1：§2.6 整节重写并新增 Table 3（10 行逐模型逐数据集全表：配对数、pooled precision、pooled recall、rho）与来源段——三个成人单研究模型训练研究与靶队列重叠、combined 近同源天花板、fetal 发育阶段不匹配、人群内无独立成人含 stromal 类的胰腺模型；补 recall 对比与「not every CellTypist model passes」（肺 CellTypist rho 0.804 低于 0.85 线）；0.262 明确为基线 ruleA 而非 CellTypist 模型；Methods 4.4 同步「pooled precision/recall 用全部已评估供者、rho 用两端均有定义的配对供者」。M2：§2.1 补 pooled 主判据四格（`pass_fail` 2 个单元均为非基线规则：胰腺 ruleB、GSE176078 `COL1A1`，无 ruleA）、GSE176078 ruleA pooled 0.628 在线上而 median 0.582 在线下，以及 median 判据 3 单元 `pass_fail`/17 `pass_pass`、5 单元两判据不同、留一敏感性（去 ruleB/COL1A1/两者都去后 pooled `pass_fail` 1/1/0，median 1）；§3.1 同步「限制的是充分性，不是普遍解离」；摘要 Results「2 [F261] (non-baseline)」；§2.3 补双口径说明；Fig. 1a 与 Fig. 2 图注标出 hollow=pooled、filled=median；claims C2 scope/falsifier 更新并新增 C15。M3：Fig. 6a 标题、D1/D3 框与底注、`figures/A6_caption.md`、§3.3 标题与正文、§3.4、Methods 4.3、`A_REPORTING_STANDARD.md` 头部与 §10 把阈值降级为暂定内部标定值与检查清单（非验证过的标准/决策规则）；只有 §3.2 的计数上界与容斥下界为无需标定的精确陈述；D2/D3 边界措辞统一为「at or above 0.15 and below 0.5」。M4：Fig. 6a D3 框与图注改为「无参考计数（无完整 R0、调用比、绝对参考计数与下界；N_i 与供者数仍可报告）」，不再写「no N_i」；`code/35_figA6.py` 重绘 `A6_workflow.png/.pdf`。次要意见：§2.7「applied the five rule templates … exploratory extension」并写明 ruleD/ruleE 在 kidney 与 PBMC 的标记；§3.3 标题「A proposed reporting checklist, with provisional cutoffs」；§3.4 限定为「limited to these five rule templates and three target lineages」；Methods 4.7 标题与两处 validation 改为 second-lineage extension / exploratory extension（与 §2.7 的探索性扩展措辞一致）；`claims.json` 新增 C16；`02_main_body_zh.md` 全文同步；`00_abstract_v1.md`、`01_main_body.md`、`03_methods.md`、`05_title_page.md`、`07_cover_letter.md` 与图表编号（原 Table 3→Table 4）同步；Fig. 1a 标题「same rho verdict, opposite error modes」、ratio 标注 median；重生成 `figures/A1_*.png/.pdf`。**未做（审阅体验类，非科学结论）**：正文精简把敏感性移补充、审阅版 `[Fxxx]` 残留与 Alt text 版面、色觉友好性；`⟨…⟩` 占位 5 处不变（待 commit hash / Zenodo DOI）。**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、`03_methods.md`、`05_title_page.md`、`07_cover_letter.md`、`figures/A1_caption.md`、`figures/A2_caption.md`、`figures/A6_caption.md`、`figures/A7_caption.md`、`figures/A1_dissociation.png/.pdf`、`figures/A6_workflow.png/.pdf`、`claims.json`、`A_REPORTING_STANDARD.md`，以及 v41 交付物 | 第三方 AI 对 v40 的审阅 `PaperA_v40_review_zh.md`（落地记录见 `manuscript_review/Changelog_v41_2026-12-21.md`） |
| 2026-12-21（v42：第三方对 v41 的小修审阅，Minor Revision） | **未新增断言**（断言仍 545）、**未改任何 results 表**；改动为文字、图内标签、图注与台账措辞：① §2.6 三项单研究成人模型与合并模型的 rho 范围句改写为「Across the three single-study adult models rho ranged from 0.866 [F175] to 0.982 [F176] (Muraro 0.915 [F665]); the combined model gave 1.000 [F177]」，消除「0.866–0.982」与随后 1.000 的范围矛盾；中文同步。② D2 的 0.15 等号边界统一为「at or above 0.15」：`code/35_figA6.py` D2 框 `off-target fraction > 0.15`→`>= 0.15`；Methods 4.3「a reading above 0.15」→「at or above 0.15」；`figures/A6_caption.md` EN/ZH 与 Alt text 同步；`A_REPORTING_STANDARD.md` D2 行 `purity_out > 0.15`→`≥ 0.15`、总述 above→at or above；重绘 `figures/A6_workflow.png/.pdf`。③ §2.1/§2.3/§2.5 残留的 dissociation 强词改为中性（「changes the counts but not the insufficiency」「The same insufficiency is visible within single organs」「The insufficiency itself does not depend on the choice」「The strength of the association in §2.1 is specific to SFRP4」「a pass at the rho threshold does not substitute for measured precision」）；中文同步。④ Table 4 末列由 `Decision (endpoint)`/`pass_pass`/`fail_pass` 改为 `Endpoint-rho cell`/`above / above`/`below / above`，表注写明仅按精度判定、不是可用性结论；中文表 4 同步；`code/36_figA7.py` 面板 b 图例与注记改为中性（「both lines met」「rho below line, precision at or above」「no unit below the precision line in any bar」），重绘 `figures/A7_second_lineage.png/.pdf`；`figures/A7_caption.md` 注记行同步。**受影响文档**：`01_main_body.md`、`02_main_body_zh.md`、`03_methods.md`、`05_title_page.md`、`figures/A6_caption.md`、`figures/A7_caption.md`、`figures/A6_workflow.png/.pdf`、`figures/A7_second_lineage.png/.pdf`、`code/35_figA6.py`、`code/36_figA7.py`、`A_REPORTING_STANDARD.md`，以及 v42 交付物 | 第三方 AI 对 v41 的小修审阅 `PaperA_v41_review_zh.md`（落地记录见 `manuscript_review/Changelog_v42_2026-12-21.md`） |
| 2026-12-21（v43：第三方对 v42 的 Major Revision 审阅——只做 P0 正确性与 P1 数字更新，保持现有结构） | **更新 2 条断言、新增 F700–F706 与 F709**（断言 545→553）：F423（KPMP ruleC 区室占比 rho 0.3878→0.2304，73 位保留供者含 13 位零调用）、F450（PBMC ruleB 区室占比 rho 0.8407→0.8411）；F700–F703（肺 ruleB 0.9464、结肠 ruleB 0.7526、结肠 ruleC 0.9640、胰腺 ruleB 0.5569 的区室占比 rho，均重算）、F704（胰腺 ruleB n_donors_comp 12）、F705/F706（KPMP ruleC 73、OneK1K ruleB 975 进入区室占比 rho 的供者数）、F709（共同 12 供者集 Muraro pooled recall 0.121）。**分析脚本**：`code/a6_rho_comp.py` 区室占比 rho 改为 `status==ok` 且 `N>0` 的全部保留供者（新增 `n_donors_comp` 列，endpoint 口径不变）；`code/a14_lineage2_summary.py` 同口径（新增 `n_donors_rho_comp` 与自检 `comp_rho_uses_all_pooled`）；重跑 `a8_decision_table.py`、`a19_rulec_exclusion_sensitivity.py`、`a22_review_v40_support.py`、`a_endpoint_sens_analysis.py`、`36_figA7.py`（`A7_second_lineage.png/.pdf` 重绘，仅 rho_comp 数值变化）；过线计数不变（CAF 17/30、非 CAF 1/10，无翻转）。**P0 正确性**：§2.3 GSE176078 n=26 敏感性改写为 rho 0.935→0.867（仍在 0.85 线上）、pooled precision 0.628→0.573（跌破 0.60 线，rho 判定不变而 pooled-precision 判定翻转）；抽样参考措辞软化为 measurement-error 模型（不能分离位移端点与抽样波动、恢复的是分辨力而非正确性、低 rho 只表示排序扰动）；§2.4 `k` 明确为每个参考细胞的假阳数而非调用份额、rho 由 1.00 变为 0.995（非「不动」）、位移与排序相关的错误概括改为成对顺序反转 `(p_i−p_j)(p̃_i−p̃_j)<0`（反例 `p̃=0.5p`、15 单元经验关联 −0.67/R² 0.81）；§2.5 连续斜率补共享分母耦合（`ln μ=Y−X`，斜率=Y on X 斜率−1，只作描述性弹性）、状态偏差改写为一般分解与方向依赖条件；§2.6 Tosti「keeps recall」改为 raises recall（0.931 对 0.774）、胎儿精度 0.909→0.910 [F120]、补共同 12 供者集敏感性（F665/F177/F709/F662）；§2.7「第二谱系」改「两个非 CAF 目标谱系」、kidney ruleC 句补 73 供者区室占比口径（0.230 [F423]）、Table 4 表题/表注/行值同步；§3.1 低 rho 与相关机制措辞、§3.2 call ratio「高于/低于 1」、§3.3 R3 补 `p_tp`/漏检项与一般分解、`low readings cannot establish low contamination`、§3.4 压缩倍数改相对参照诊断量（非界）并补共享分母与窄参考未评估/未制表的说明；Methods 4.1 分辨力由供者数与目标细胞数共同决定、参考集为操作定义含 stellate/pericyte/mesenchymal/stromal；4.2「same reference labels」明确；4.3 补一般分解与 pooled/median 说明；4.4 指向共同供者敏感性；4.5「zero by construction」→「zero in expectation」；4.6 md5 句改写；4.7 零调用供者纳入区室占比；删除原独立 §6 并入 4.3（Methods 编号 §4–§5）。**P1 数字/术语/图注**：参考术语统一为 fibroblast/CAF-like stromal compartment（摘要、正文、Methods、图注、标题页、cover letter、`A_REPORTING_STANDARD.md`）；`figures/A2_caption.md` 模拟曲线仅过判支穿过精度线、两支都在 rho 线上方；`figures/A3_caption.md` 面板 c 改为漏检支保持 rho=1、过判支 0.995 [F11]；`figures/A4_caption.md` 面板 d/f 限定为同质模拟；`figures/A7_caption.md` 标题改两个非 CAF 目标谱系、零调用供者纳入区室占比；`06_declarations.md` Ethics 补 Methods 4.7 与 refs [40][41]；`claims.json` 更新 C3/C6 scope、新增 C17；`02_main_body_zh.md` 全文同步。**未做（P2，留作独立编辑轮）**：阈值定位重排、题目/摘要改写、Results 七节结构重排、25–35% 压缩、Fig. 5→Fig. 1、Fig. 4e 移补充、图注大幅缩短、编程术语替换；参考标签逐标签构成表与较窄仅 fibroblast/CAF 参考的敏感性未做（需重读原始 h5ad）。**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、`03_methods.md`、`05_title_page.md`、`06_declarations.md`、`07_cover_letter.md`、`figures/A2_caption.md`、`figures/A3_caption.md`、`figures/A4_caption.md`、`figures/A7_caption.md`、`A_REPORTING_STANDARD.md`、`claims.json`、`results/a6/*`、`results/lineage2/*`、`results/a7_adult/a7b_model_comparison.csv`、`results/a8/*`、`results/v37_review/*`、`results/a12_sens/*`、`figures/A7_second_lineage.png/.pdf`，以及 v43 交付物 | 第三方 AI 对 v42 的 Major Revision 审阅 `Manuscript_review_draft_v42.docx`（分析见 `manuscript_review/Review_analysis_v42_2026-12-21.md`，落地见 `manuscript_review/Changelog_v43_2026-12-21.md`） |
| 2026-12-21（v44：P2 Results 七节重排——只动结构与节号交叉引用，未改任何数值或断言） | **未新增断言（断言仍 553）、未改任何 results 表**；只重排 Results 与随之迁入的两节（原 §3.2 → Results 2.3、原 §3.3 → Results 2.7），Discussion 缩为 3.1 与 3.2（原 §3.4 Boundaries）；更新节号引用并刷新受影响图注文件的 md5（`--audit` 同步 manifest）。**Results 新结构**：2.1 强秩相关可与大量注释误差并存（30 单元主矩阵、四格分类与阈值线敏感性、单元依赖、单 marker 三器官 precision/recall）；2.2 一致性取决于被排序的量（终点 vs 区室占比 + Table 2、COL4A1 第二端点、两个非 CAF 目标谱系 + Table 4 与零调用供者）；2.3 细胞计数边界（容斥上下界与示例）；2.4 注释误差为何能保持供者排序（位移混合分解、均匀稀释、供者排序反转、经验离散关联、有限细胞抽样参考）；2.5 注释差异传到定量对比（GSE176078/GSE198732、bootstrap、状态偏差模拟）；2.6 注释方法与参考依赖敏感性（用标签的 ruleC 与排除敏感性、CellTypist 对照 + Table 3、训练来源重叠、供者纳入口径）；2.7 报告框架（R0–R3、Fig. 6、探索性标定与局限）。**文本搬移**：原 Results §2.1/2.2 → 2.1；原 §2.3 抽样段 → 2.4、双口径段 → 2.2；原 §2.5 四格/线敏感性/单元依赖 → 2.1、第二端点 → 2.2；原 §2.6 → 2.6；原 §2.7 → 2.2；原 §3.2 → 2.3；原 §3.3 → 2.7；原 §3.4 → Discussion 3.2。旧 §2.5 末的阈值不一致句随四格分类段移入 2.1（F160/F161 保留在正文与断言表）。**受影响文档**：`01_main_body.md`、`02_main_body_zh.md`（全文同步）、`03_methods.md`（节号引用映射）、`07_cover_letter.md`、`figures/A2_caption.md`、`figures/A6_caption.md`、`figures/A7_caption.md`（节号引用与 md5）、`05_title_page.md`（词数 Main 8,761 / Methods 5,491 / 摘要 246–249）。图号、表号与 `[Fn]` 编号均不变，冻结断言 553 全部通过。未做（其余 P2）：题目/摘要改写、25–35% 压缩、Fig. 5→Fig. 1、Fig. 4e 移补充、图注缩短、编程术语替换、阈值定位改写。 | v44 编辑轮（基于 v43；第三方对 v42 的 P2 结构建议，分析见 `manuscript_review/Review_analysis_v42_2026-12-21.md`；变更见 `manuscript_review/Changelog_v44_2026-12-21.md`） |
| 2026-12-21（v45：P2 图序重排 Fig. 5→Fig. 1、旧 Fig. 1–4 顺延为 Fig. 2–5，以及旧 Fig. 4e 移入补充 Fig. S1） | **未新增/修改断言（仍 553）、未改任何 results 表**；改动为显示图号、图件、图注与构建映射：
**图序映射**：`FIG_ORDER = [5,1,2,3,4,6,7]`（A5→Fig. 1、A1→Fig. 2、A2→Fig. 3、A3→Fig. 4、A4→Fig. 5、A6→Fig. 6、A7→Fig. 7），文件资源名与脚本名不变；`40_clean_submission.py`（图注抽取顺序、`s05` 标题、`s06` 声明）、`sync_inputs.py`（`legends_raw.json` 键序）、`build_review.py`（`figfiles`）、`build_docx.py`（`fig_names`、标题元数据）同步。
**Fig. 4e → Fig. S1**：`31_coupling_sim.py` 删旧 e 面板绘制、旧 f 改绘为 e（`axes[2,0]`、关闭 `axes[2,1]`、`get_position()` 重设水平居中），重绘 `figures/A4_coupling.png/.pdf` 为 5 面板；新增 `code/31b_figS1.py`（读 `results/coupling/null_fpr.csv`，只读）生成 `figures/S1_null_cohorts.png/.pdf`、`figures/S1_caption.md` 与 `supplementary/Additional_file_7.pdf`（图 + 图注两页）。
**文本同步**：`01_main_body.md`/`02_main_body_zh.md` 共 16 处图号；`03_methods.md` 4.4/5.1 图号与 5.1 新增 Additional file 7 段；`00_abstract_v1.md` 文末内部注记；`06_declarations.md` Availability 改 Additional files 1–7；`05_title_page.md` Additional files 6→7；`figures/A1–A7_caption.md` 标题/图号/交叉引用（A4 改 Five-panel、Alt text 与数字出处表随 e/f→e 调整）；`figures/README.md`；`supplementary/README.md`（`a_suppl_pack.py` 模板）；`A_REPORTING_STANDARD.md` 无需改（仅引 Fig. 6）。
**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、`03_methods.md`、`05_title_page.md`、`06_declarations.md`、`figures/A1–A7_caption.md`、`figures/S1_caption.md`、`figures/A4_coupling.png/.pdf`、`figures/S1_null_cohorts.png/.pdf`、`supplementary/Additional_file_7.pdf`、`supplementary/README.md`、`figures/README.md`、`code/31_coupling_sim.py`、`code/31b_figS1.py`、`code/governance/build/{40_clean_submission,sync_inputs,build_review,build_docx,a_suppl_pack}.py`，以及 v45 交付物。
未做（其余 P2）：题目/摘要改写、25–35% 压缩、图注缩短、编程术语替换、阈值定位改写。 | v45 编辑轮（基于 v44；按用户指令「现在做 Fig. 5→Fig. 1、Fig. 4e 移补充」；变更见 `manuscript_review/Changelog_v45_2026-12-21.md`） |
| 2026-12-21（v46：第三方对 v42 审阅的剩余 P2 与 P1 第 4 项——题目/摘要改写、25–35% 压缩、图注缩短、编程术语替换、阈值定位、参考标签构成表与更窄参考敏感性） | **新增 F800–F841**（断言 553→595，+42；新分段 F800–F899，`results/v46_narrow/`）：F800–F810 参考区室逐标签构成与窄参考保留比例；F811–F816 窄参考各队列筛查/保留供者数；F817–F830 结肠窄参考五规则 endpoint/compartment-share rho、pooled precision 与 ruleB 零调用供者数；F831–F837 窄参考 2×2 判定计数；F838–F840 肺窄参考三值；F841 结肠 ruleB pooled recall。新增产物 `results/v46_narrow/{reference_label_composition,reference_composition_summary,narrow_units,narrow_vs_broad,narrow_cohort_status,narrow_summary,gate_per_donor}.csv`（`gate_per_donor.csv` 为 626 行合并表：小队列 38 行 + 结肠六分片 588 行；`results/v46_narrow_shard/s0–s5/` 为远端分片副本）。
**稿件与构建**：题目改为 *High donor-level rank concordance can conceal annotation error and quantitative bias in single-cell compartments*（同步 `05_title_page.md`、`40_clean_submission.py`、`build_docx.py`、`07_cover_letter.md`、`CITATION.cff`）；摘要按「定量保真度」主线改写（构建口径 238 词不含节标签 / 241 含节标签，≤250；`A_REPORTING_STANDARD.md` §10 同步）；Main 压缩（见 `05_title_page.md` 统计行）并新增 §2.6 参考构成与更窄参考段、§3.2 参考相对性边界；图注 A1–A7、S1 大幅缩短；正文与 Methods 的规则名替换为 cell-level score rule / cluster-level score rule / reference-informed cluster rule / single-marker rules（图表短名保留并首次定义）；阈值 0.85 定位为内部工作线、与 0.60 precision 线分开表述；`03_methods.md` 4.1 增补构成表与窄参考方法、4.5/4.6/5.1 术语与 Additional file 6（S9–S23）说明更新；`02_main_body_zh.md` 全文同步；`a_suppl_pack.py` 新增 S20–S23（`narrow_units`、`narrow_vs_broad`、`narrow_cohort_status`、`narrow_summary`）并更新 README 与自检。
**受影响文档**：`00_abstract_v1.md`、`01_main_body.md`、`02_main_body_zh.md`、`03_methods.md`、`05_title_page.md`、`07_cover_letter.md`、`A_REPORTING_STANDARD.md`、`CITATION.cff`、`figures/A1–A7_caption.md`、`figures/S1_caption.md`、`figures/README.md`、`supplementary/{Additional_file_6.xlsx,README.md,Table_S18–S23_*.csv}`、`code/a23_ref_label_composition.py`、`code/a24_v46_narrow_analysis.py`、`code/a5_gate.py`、`code/governance/build/{40_clean_submission,a_suppl_pack}.py`，以及 v46 交付物。 | v46 编辑轮（基于 v45；按用户指令「现在进行：题目/摘要改写、25–35% 压缩、图注大幅缩短、编程术语替换、阈值定位讨论，以及参考标签构成表与更窄参考敏感性分析」；变更见 `manuscript_review/Changelog_v46_2026-12-21.md`） |
| 2026-12-21（v46b：DeepSeek harness 对 v46 审阅后的事实更正与编辑项） | **新增 F842–F846**（断言 595→600，+5；F800–F899 段）：F842/F843 共同 12 供者集上 combined 1.000、Tosti 0.986（仍居前二）；F844 Fasolino pooled recall 0.378；F845/F846 Fasolino endpoint rho 0.937 高于 Muraro 0.915（名次互换）。**更正**：§2.6 共同 12 供者句由「model ordering is unchanged」改为「主要差异仍在、个别模型名次互换」（combined/Tosti 仍居前，Muraro recall 仍 0.121、Fasolino 0.378）；§2.6 结肠窄参考 cluster-level precision 0.582→**0.581**（由 127374/219047 全精度直接舍入，非 0.5815 二次舍入；判定仍低于 0.60）、§2.1 胰腺 `COL1A1` recall 0.308→**0.309**（676/2191 全精度直接舍入）；断言 F136/F823 期望值不变（四位小数 0.3085/0.5815 容差覆盖）；§2.7 R3 分量补列 `r_i`、`p_{fn,i}`；Background「A common check」→「An inexpensive check」（并删去 appeal 句中重复的 inexpensive）；§2.6 结肠参考构成删去「and other compatible labels」（结肠参考仅 fibroblast 与 pericyte 两类）；Methods 4.7 末句「Results 2.5」→「Results 2.1–2.2」；Methods 4.1 修复截断词「donors ag [F182] [F183]ed」→「donors aged」（F182/F183 断言值不变，仍在 F180 区内）；`02_main_body_zh.md`、`07_cover_letter.md` 同步。**未改**：`⟨…⟩` 归档占位 5 处（待 commit hash / Zenodo DOI）；标题页旧 DOI 10.5281/zenodo.25313950 为 v1.1.0 当前归档版本引用，保留至新 DOI 生成。 | DeepSeek harness 对 `Manuscript_review_draft_v46.docx` 的审阅意见（2026-12-21） |
| 2026-12-21（v47：制图与投稿版清理——图内措辞、图注 Alt text、标题页与审稿版版本号） | **未新增断言**（仍 600；仍无 results 表改动）。① `code/33_figA5.py` 面板 b 标题 `resolution at the donor counts in use` → `resolving power at the donor counts in use`（图题与正文统一），重绘 `figures/A5_benchmark.png/.pdf`（Fig. 1）；`figures/A2_caption.md` 的 Alt text 补全为与图一致的描述（含 F02/F47/F152/F153/F252/F253），删去重复的 n=26 样本数而保留「低于 20 细胞门槛的样本画为空心」；`manuscript/07_cover_letter.md` 的 little resolution → little resolving power。② `manuscript/05_title_page.md` 统计表与说明行去掉 v10–v46 版本史与「审阅 §11」措辞，只保留当前值（Abstract 238/241、Main 6,020、Methods 5,913、Figures/Tables/References/Additional files）；`code/governance/build/build_review.py` 审稿版页眉去掉版本号（`MANUSCRIPT DRAFT FOR REVIEW | 21 December 2026`），`build_docx.py` core_properties.comments 去掉版本号；`manuscript/06_declarations.md` 顶部 v36 说明改中性（投稿前补 commit hash / Zenodo DOI）。**注**：内部版本史仍在 `manuscript_review/Changelog_v*.md`、`FREEZE.md`、`05_title_page.md` 的 git 历史中，投稿正文与标题页不含版本号；审稿版文件名仍带 v47（内部标识）。 | 用户指令「制图措辞/A2 Alt text/标题页版本号」清理轮（2026-12-21） |

## 本表**没有**覆盖的数字（正文引用前必须补断言）

> 共 **5** 类未覆盖（见 `freeze.py` 的 `PENDING` 常量）。每次 `--audit` 都会重列，无法靠遗忘绕开。

| 类别 | 例子 | 处置 |
|---|---|---|
| 模拟的 95%CI 端点 | `dilution_curves.csv` 的 `*_lo` / `*_hi` 列 | 引用区间时补断言 |
| 逐供者级统计 | `P_min`/`P_max`、分位数 | 引用范围时补断言 |
| A-4 的状态终点偏差 | `coupling_curves.csv` 的 `ep_bias` | 引用 §3 状态段时补断言 |
| A-6 的 FP 构成 | `summary_pooled_plus.csv` 的 `fp_share` | 引用失效方向时补断言 |
| 二项比例 | `null_fpr.csv` 的 `fpr_comp` | 引用时补断言（rho_pass/fpr_ep 已有 F316–F320） |
| 地板表 | `A5_BATCH_REPORT` §4.4 的归一化地板值 | 正文若引地板，需从 `rho_floor_*.csv` 补断言 |

> 这张表是**待补清单**，不是免责声明。正文每出现一个未编号的数字，要么补断言，要么不写。`--verify` 只能查已登记的，查不到没登记的。

## 冻结后允许改什么

| 允许 | 不允许 |
|---|---|
| 图件排版、字体、配色、面板顺序 | 任何 `results/` 下的 csv 内容 |
| 正文措辞（在 §三句必答的边界内） | 任何断言行的期望值 |
| 新增断言（编号顺延） | 删除或注释掉已有断言 |
| 补充 limitation | 悄悄把某条断言放宽容差 |
