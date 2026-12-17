# FREEZE　数字冻结清单

> 冻结时间：2026-12-17 12:43　|　断言总数：**248**　|　通过：**248**　|　失败：**0**
> 校验工具：`python code/freeze.py --verify`（失败即非零退出）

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
| **F26** | 0.967 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `rho_pass_and_sig` | 摘要最反直觉一条 | 零效应队列同时拿到 rho≥0.85 与 p<0.05 的比例（n=300） | ✅ |
| **F27** | 0.94 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `cert_lo` | C4 | 上述比例的 Wilson 95%CI 下界 | ✅ |
| **F28** | 0.982 | `coupling/null_fpr.csv`<br>cohort=GSE198732、beta=-0.35 · `cert_hi` | C4 | 上述比例的 Wilson 95%CI 上界 | ✅ |
| **F29** | 0.00 | `coupling/null_fpr.csv`<br>cohort=GSE176078、beta=-0.35 · `rho_pass_and_sig` | C4 | 同 β 下过判结构的假证书率（对照，应为 0） | ✅ |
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
| **F157** | 924.00 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=worst_called · `value` | Fig.1b | 最极端一例判出细胞数（配 worst_reference 12 一起写） | ✅ |
| **F158** | 12.00 | `coupling/reporting_standard/sample_precision_summary.csv`<br>metric=worst_reference · `value` | Fig.1b | 最极端一例的作者参考细胞数（= 真阳，不是作者 CAF 总数） | ✅ |
| **F159** | 18.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_pass · `n_units` | Fig.5a | rho≥0.85 且 precision≥0.60（可用线）：18 个单元 | ✅ |
| **F160** | 2.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_fail · `n_units` | Fig.5a | **rho 过线但 precision 低于可用线 0.60**：2 个单元（假通过） | ✅ |
| **F161** | 7.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_pass · `n_units` | Fig.5a | rho 未过线但 precision ≥0.60：7 个单元（反向） | ✅ |
| **F162** | 3.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_fail · `n_units` | Fig.5a | 两边都不达标：3 个单元 | ✅ |
| **F163** | 0.748 | `dilution/A2_points.csv`<br>cohort=CZI/ARTEMIS · `precision_median` | Fig.2a | CZI/ARTEMIS 逐供者 precision 中位（图 2a 标注「P 0.75」；合并口径见 F51） | ✅ |
| **F164** | 1.332 | `dilution/A2_points.csv`<br>cohort=CZI/ARTEMIS · `ratio_median` | Fig.2a | CZI/ARTEMIS 逐供者调用比中位（过判侧） | ✅ |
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

---

## 产物清单（md5，共 247 个文件）

完整清单见 `freeze_manifest.json`。以下是 results/ 下的关键表：

| 文件 | md5 前 12 位 |
|---|---|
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
| `results/a6/rho_comp_plus.csv` | `5171ce5c2bd0` |
| `results/a6/rho_comp_summary.csv` | `cc3ad9cf216a` |
| `results/a6/rho_endpoint_plus.csv` | `749b38dff66a` |
| `results/a6/rho_precision_pearson.csv` | `1ca2347bd66b` |
| `results/a6/summary_medians_plus.csv` | `1043462d0e22` |
| `results/a6/summary_pooled_plus.csv` | `be2ea9f6de90` |
| `results/a7/A7_REPORT.md` | `33efbb1b9294` |
| `results/a7/a7_domains.csv` | `94863be696cb` |
| `results/a7/a7_rho_compare.csv` | `be38d1cdb613` |
| `results/a7/a7_summary.csv` | `acc24ac0357f` |
| `results/a7/celltypist_01ff5cf0.csv` | `8a14179f944c` |
| `results/a7/celltypist_01ff5cf0_meta.json` | `f21343084ac5` |
| `results/a7/celltypist_05a8c945.csv` | `ff941cf1effd` |
| `results/a7/celltypist_05a8c945_meta.json` | `1b2cc6ad9a61` |
| `results/a7/celltypist_31f657dc.csv` | `6134be05cf63` |
| `results/a7/celltypist_31f657dc_meta.json` | `4cd077782a55` |
| `results/a7_adult/A7B_ADULT_REPORT.md` | `c69e65f74145` |
| `results/a7_adult/Fasolino/A7_REPORT.md` | `6f5645f0ff86` |
| `results/a7_adult/Fasolino/a7_domains.csv` | `94c99a01ffba` |
| `results/a7_adult/Fasolino/a7_rho_compare.csv` | `8f2b26d79fbe` |
| `results/a7_adult/Fasolino/a7_summary.csv` | `68daf4400a26` |
| `results/a7_adult/Fasolino/celltypist_31f657dc.csv` | `af2fea42db79` |
| `results/a7_adult/Fasolino/celltypist_31f657dc_meta.json` | `cb9a90e1a306` |
| `results/a7_adult/Muraro/A7_REPORT.md` | `2d79e1a068e4` |
| `results/a7_adult/Muraro/a7_domains.csv` | `03bfa65f0f6d` |
| `results/a7_adult/Muraro/a7_rho_compare.csv` | `88f15831b147` |
| `results/a7_adult/Muraro/a7_summary.csv` | `a40c500794a5` |
| `results/a7_adult/Muraro/celltypist_31f657dc.csv` | `6ff43a7e5e6c` |
| `results/a7_adult/Muraro/celltypist_31f657dc_meta.json` | `fedba89cf87e` |
| `results/a7_adult/Tosti/A7_REPORT.md` | `467755b28caf` |
| `results/a7_adult/Tosti/a7_domains.csv` | `9ae3bb6ca10c` |
| `results/a7_adult/Tosti/a7_rho_compare.csv` | `f13fd2e5cb38` |
| `results/a7_adult/Tosti/a7_summary.csv` | `0f900c2b4c69` |
| `results/a7_adult/Tosti/celltypist_31f657dc.csv` | `c535a6bc3702` |
| `results/a7_adult/Tosti/celltypist_31f657dc_meta.json` | `dfb178f18665` |
| `results/a7_adult/a7b_model_comparison.csv` | `21e03f5f45a8` |
| `results/a7_adult/combined/A7_REPORT.md` | `b67080100529` |
| `results/a7_adult/combined/a7_domains.csv` | `63fda4c0f87c` |
| `results/a7_adult/combined/a7_rho_compare.csv` | `a45a172d16c9` |
| `results/a7_adult/combined/a7_summary.csv` | `56d6c65b02e6` |
| `results/a7_adult/combined/celltypist_31f657dc.csv` | `34470ea8ab41` |
| `results/a7_adult/combined/celltypist_31f657dc_meta.json` | `71430846e251` |
| `results/a7_adult/curated_agreement.csv` | `083f4116cc08` |
| `results/a7_adult/pancreas_metadata.csv` | `ef84b0802ab0` |
| `results/a8/decision_metrics.csv` | `6c529018adc6` |
| `results/a8/decision_table.csv` | `4f55e3ba938e` |
| `results/coupling/A4_REPORT.md` | `57b522da55b6` |
| `results/coupling/benchmark/A5_RECOMMENDED_MATRIX.csv` | `eeed4d2e48bb` |
| `results/coupling/benchmark/A5_SHORTLIST.csv` | `4a4bcdafed19` |
| `results/coupling/benchmark/A5_cellxgene_candidates.csv` | `56ca8c0e7769` |
| `results/coupling/benchmark/A5_discover_breast.csv` | `1fa36b385045` |
| `results/coupling/benchmark/A5_discover_colorectal.csv` | `cfe203caa4b0` |
| `results/coupling/benchmark/A5_discover_lung.csv` | `f503419e9e36` |
| `results/coupling/benchmark/A5_discover_pancreas.csv` | `faf7cfb6d413` |
| `results/coupling/benchmark/A5_local_pool.csv` | `0e63bb3df7a1` |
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
| `results/coupling/coupling_curves.csv` | `0bc772bbb4de` |
| `results/coupling/coupling_input_per_sample.csv` | `5e13c9f12201` |
| `results/coupling/empirical_coupling.csv` | `9d27c6b7b468` |
| `results/coupling/figA4_coupling.png` | `1c63d93c7031` |
| `results/coupling/lfc_as_fold.csv` | `55ef5a05941a` |
| `results/coupling/null_fpr.csv` | `eb931bb3cbce` |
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
| `results/coupling/r2_calib/r2_operational.csv` | `0e0c3d04d77d` |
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
| `results/coupling/reporting_standard/sample_precision_summary.csv` | `84c7032b2d71` |
| `results/coupling/reporting_standard/support_metrics.csv` | `e93678ad9dd3` |
| `results/dilution/A2_points.csv` | `1e3d789c5927` |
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
| `results/natural/176078_per_sample_precision.csv` | `445e4b7dded0` |
| `results/natural/198732_per_sample_metrics.csv` | `fbe4588bf3a0` |
| `results/natural/README.md` | `0583fc30491c` |

---

## 变更记录

| 日期 | 变更 | 原因 |
|---|---|---|
| 2026-12-14 | 新增 **F163 / F164**（图 2 图注：CZI/ARTEMIS 的 precision 中位 0.748、调用比中位 1.332，产物 `dilution/A2_points.csv`）；摘要改 v4（Genome Biology 结构） | 补写图 2–4 图注时，图 2a 上标注的第三个队列数值只有合并口径的断言（F51），按 R2「先加断言再引用」补齐。**受影响文档**：`figures/A2_caption.md` |
| 2026-12-14 | 首次冻结（248 条断言） | 分析侧 blocking 清零（序 1–2、乳腺并表、CellTypist 对照全部完成），进入写作/出图期，需固定数字防止再动 |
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

## 本表**没有**覆盖的数字（正文引用前必须补断言）

> 共 **5** 类未覆盖（见 `freeze.py` 的 `PENDING` 常量）。每次 `--audit` 都会重列，无法靠遗忘绕开。

| 类别 | 例子 | 处置 |
|---|---|---|
| 模拟的 95%CI 端点 | `dilution_curves.csv` 的 `*_lo` / `*_hi` 列 | 引用区间时补断言 |
| 逐供者级统计 | `P_min`/`P_max`、分位数 | 引用范围时补断言 |
| A-4 的状态终点偏差 | `coupling_curves.csv` 的 `ep_bias` | 引用 §3 状态段时补断言 |
| A-6 的 FP 构成 | `summary_pooled_plus.csv` 的 `fp_share` | 引用失效方向时补断言 |
| 假通过率等二项比例 | `null_fpr.csv` 的 `rho_pass` | 引用时补断言 |
| 地板表 | `A5_BATCH_REPORT` §4.4 的归一化地板值 | 正文若引地板，需从 `rho_floor_*.csv` 补断言 |

> 这张表是**待补清单**，不是免责声明。正文每出现一个未编号的数字，要么补断言，要么不写。`--verify` 只能查已登记的，查不到没登记的。

## 冻结后允许改什么

| 允许 | 不允许 |
|---|---|
| 图件排版、字体、配色、面板顺序 | 任何 `results/` 下的 csv 内容 |
| 正文措辞（在 §三句必答的边界内） | 任何断言行的期望值 |
| 新增断言（编号顺延） | 删除或注释掉已有断言 |
| 补充 limitation | 悄悄把某条断言放宽容差 |
