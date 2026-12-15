# FREEZE　数字冻结清单

> 冻结时间：2026-12-15 22:21　|　断言总数：**146**　|　通过：**146**　|　失败：**0**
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
| **F108** | 0.8042 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=31f657dc · `ceil_med` | 摘要/§1 | 胰腺 n=12：**零错判**门控的 rho 中位（v2 误称「floor」；它低于 0.85，故正确门控反而多半不通过） | ✅ |
| **F109** | 0.9677 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=05a8c945 · `ceil_med` | 摘要/§1 | 结肠 n=285：零错判门控的 rho 中位（大样本下天花板才收窄） | ✅ |
| **F110** | 0.8821 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=01ff5cf0 · `ceil_med` | 摘要/§1 | 肺 n=15：零错判门控的 rho 中位 | ✅ |
| **F111** | 15.00 | `a6/summary_pooled_plus.csv`<br>dataset=01ff5cf0、rule=ruleA · `n_donors` | 摘要/§5 | 肺 ruleA 进主矩阵的供者数（a7 对照为 12 个可配对供者，口径不同） | ✅ |
| **F112** | 12.00 | `a6/summary_pooled_plus.csv`<br>dataset=31f657dc、rule=ruleA · `n_donors` | 摘要/§5 | 胰腺 ruleA 进主矩阵的供者数（a7 对照为 19 个可配对供者） | ✅ |
| **F113** | 285.00 | `a6/summary_pooled_plus.csv`<br>dataset=05a8c945、rule=ruleA · `n_donors` | 摘要/§5 | 结肠 ruleA 进主矩阵的供者数（a7 对照为 533 个可配对供者） | ✅ |
| **F116** | 0.8855 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_ruleA` | 摘要/结果 | 胰腺：ruleA 的 rho（a7 口径，n=19 供者/14 可配对）——与 F60/F61 同一批供者 | ✅ |
| **F117** | 0.9383 | `a7/a7_summary.csv`<br>dataset=31f657dc · `rho_author_celltypist` | 摘要/结果 | 胰腺：CellTypist 的 rho（同一批供者）；与 F116 一起构成「两种实现都过 0.85」 | ✅ |
| **F114** | 0.1996 | `a6/cross_unit_spearman.csv`<br>scope=30 单元（6 数据集 × 5 规则）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | rho 与 precision 的秩相关（Pearson 见 F103）；摘要「come apart」的正面依据 | ✅ |
| **F115** | -0.4286 | `a6/cross_unit_spearman.csv`<br>scope=分规则：ruleB（6 数据集）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | 分规则后符号翻转（min；max 为 PDGFRA +0.657，见产物末行），故不能写「同向」 | ✅ |
| **F118** | 0.6571 | `a6/cross_unit_spearman.csv`<br>scope=分规则：markerPDGFRA（6 数据集）、metric=rho 原值 vs P · `spearman` | 摘要/结果 | F115 的另一端（max）；两者符号相反，是「符号随规则翻转」的完整证据 | ✅ |
| **F119** | 0.2618 | `a7/a7_summary.csv`<br>dataset=31f657dc · `precision_ruleA_pooled` | 摘要/结果 | 胰腺 ruleA 合并 precision（= F61 的未舍入值；与 F116 同一批供者） | ✅ |
| **F120** | 0.9095 | `a7/a7_summary.csv`<br>dataset=31f657dc · `precision_celltypist_pooled` | 摘要/结果 | 胰腺 CellTypist 合并 precision（= F60 的未舍入值；与 F117 同一批供者） | ✅ |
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
| **F144** | 0.0152 | `coupling/reporting_standard/floor_gate_correct.csv`<br>dataset=05a8c945、rule=ruleA · `rho_minus_ceil` | §Results 2.3 | 结肠 ruleA：实测 rho 减零错判中位（全文唯一为正的单元） | ✅ |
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
| **F159** | 15.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_pass · `n_units` | Fig.5a | rho 过线且 precision 达标：15 个单元 | ✅ |
| **F160** | 5.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=pass_fail · `n_units` | Fig.5a | **rho 过线但 precision 不达标**：5 个单元（假通过） | ✅ |
| **F161** | 6.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_pass · `n_units` | Fig.5a | rho 未过线但 precision 达标：6 个单元（反向） | ✅ |
| **F162** | 4.00 | `coupling/reporting_standard/quadrants.csv`<br>cell=fail_fail · `n_units` | Fig.5a | 两边都不达标：4 个单元 | ✅ |
| **F163** | 0.748 | `dilution/A2_points.csv`<br>cohort=CZI/ARTEMIS · `precision_median` | Fig.2a | CZI/ARTEMIS 逐供者 precision 中位（图 2a 标注「P 0.75」；合并口径见 F51） | ✅ |
| **F164** | 1.332 | `dilution/A2_points.csv`<br>cohort=CZI/ARTEMIS · `ratio_median` | Fig.2a | CZI/ARTEMIS 逐供者调用比中位（过判侧） | ✅ |
| **F165** | 0.3629 | `coupling/reporting_standard/parity_bound.csv`<br>metric=parity_bound_beta · `value` | §2.5 | 状态偏差为 0 的耦合区间 |beta| <= ln(1/mu_bar)（正文写 0.36） | ✅ |
| **F166** | 0.6956 | `coupling/reporting_standard/parity_bound.csv`<br>metric=parity_mu_bar · `value` | §2.5 | GSE198732 合并产额 mu_bar（F165 的底数） | ✅ |
| **F167** | 325.50 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=GSE198732 · `target_cells_median` | Table 1 | GSE198732 每供者目标细胞中位（Table 1；正文写 326） | ✅ |
| **F168** | 222.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=CZI_TNBC101 · `target_cells_median` | Table 1 | CZI_TNBC101 每供者目标细胞中位（Table 1） | ✅ |
| **F169** | 185.00 | `coupling/reporting_standard/corpus_cohort.csv`<br>dataset=GSE176078 · `target_cells_median` | Table 1 | GSE176078 每供者目标细胞中位（Table 1） | ✅ |
| **F170** | 0.867 | `dilution/n_sensitivity.csv`<br>subset=n=26  全部样本（含作者 CAF<20 的 3 例） · `rho_endpoint` | §2.3 / Fig.2b | GSE176078 全部 26 个测序样本的 rho（与主口径 n=23 的 F01 对照） | ✅ |
| **F171** | 0.573 | `dilution/n_sensitivity.csv`<br>subset=n=26  全部样本（含作者 CAF<20 的 3 例） · `precision_pooled` | §2.3 / Fig.2b | GSE176078 全部 26 个测序样本的合并 precision（与主口径 F47 对照） | ✅ |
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

---

## 产物清单（md5，共 174 个文件）

完整清单见 `freeze_manifest.json`。以下是 results/ 下的关键表：

| 文件 | md5 前 12 位 |
|---|---|
| `results/a5/gate_per_donor_all.csv` | `e35a20095c65` |
| `results/a6/A6_MERGE_REPORT.md` | `5899dd4b0273` |
| `results/a6/breast_crosscheck.csv` | `f652dec41472` |
| `results/a6/cross_unit_spearman.csv` | `a8cca98ac935` |
| `results/a6/gate_czi.csv` | `77269e9d1f9e` |
| `results/a6/gate_czi_meta.json` | `3b90c00393e4` |
| `results/a6/gate_gse176078.csv` | `f21a09575f33` |
| `results/a6/gate_gse176078_meta.json` | `b5a781e95a54` |
| `results/a6/gate_gse198732.csv` | `609d4042c59b` |
| `results/a6/gate_gse198732_meta.json` | `b324a49a1ac9` |
| `results/a6/gate_per_donor_all_plus.csv` | `26e82b4ec461` |
| `results/a6/rho_endpoint_plus.csv` | `749b38dff66a` |
| `results/a6/rho_precision_pearson.csv` | `1ca2347bd66b` |
| `results/a6/summary_medians_plus.csv` | `1043462d0e22` |
| `results/a6/summary_pooled_plus.csv` | `be2ea9f6de90` |
| `results/a7/A7_REPORT.md` | `290285d9a84c` |
| `results/a7/a7_domains.csv` | `260c797511a4` |
| `results/a7/a7_rho_compare.csv` | `be38d1cdb613` |
| `results/a7/a7_summary.csv` | `0d2de3913d5f` |
| `results/a7/celltypist_01ff5cf0.csv` | `d080beebac23` |
| `results/a7/celltypist_01ff5cf0_meta.json` | `78b342859673` |
| `results/a7/celltypist_05a8c945.csv` | `75dbffa98c58` |
| `results/a7/celltypist_05a8c945_meta.json` | `5f2d0839427d` |
| `results/a7/celltypist_31f657dc.csv` | `8839bca452d6` |
| `results/a7/celltypist_31f657dc_meta.json` | `3c7d959ef73f` |
| `results/coupling/A4_REPORT.md` | `57b522da55b6` |
| `results/coupling/benchmark/a5_batch/gate_per_donor_all.csv` | `2df56d2eadee` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_dispersion.csv` | `fbf3d27c8604` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv` | `c7fa3195d2ef` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_rule_summary.csv` | `fe3f32ecb95d` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_shuffle.csv` | `f728e2f5fae2` |
| `results/coupling/benchmark/a5_batch/q_analysis_all/q_term_dominance.csv` | `3a5fb48e1c38` |
| `results/coupling/benchmark/a5_batch/summary_medians.csv` | `11ccdd13adbe` |
| `results/coupling/benchmark/a5_batch/summary_pooled.csv` | `7d37515514a2` |
| `results/coupling/coupling_curves.csv` | `0bc772bbb4de` |
| `results/coupling/coupling_input_per_sample.csv` | `5e13c9f12201` |
| `results/coupling/empirical_coupling.csv` | `9d27c6b7b468` |
| `results/coupling/lfc_as_fold.csv` | `55ef5a05941a` |
| `results/coupling/null_fpr.csv` | `eb931bb3cbce` |
| `results/coupling/r2_calib/fp_composition.csv` | `48f9c81b6e1e` |
| `results/coupling/r2_calib/gate_lung_panc.csv` | `43455e4b1a3a` |
| `results/coupling/r2_calib/r2_by_dataset.csv` | `3f45c080c43e` |
| `results/coupling/r2_calib/r2_donors.csv` | `dda0b0efb31d` |
| `results/coupling/r2_calib/r2_floor.csv` | `b4c4b53cda65` |
| `results/coupling/r2_calib/r2_operational.csv` | `0e0c3d04d77d` |
| `results/coupling/r2_calib/r2_sweep.csv` | `8e9777c360dc` |
| `results/coupling/r2_calib/r2_tolerance.csv` | `963867441ec5` |
| `results/coupling/r2_calib/r2_units.csv` | `eb657f7384fd` |
| `results/coupling/reporting_standard/corpus_cohort.csv` | `c9ad54f79bd0` |
| `results/coupling/reporting_standard/discrepancy.csv` | `29012082f738` |
| `results/coupling/reporting_standard/error_composition.csv` | `4bfc79ab3466` |
| `results/coupling/reporting_standard/floor_gate_correct.csv` | `65abb9fa5e8b` |
| `results/coupling/reporting_standard/mechanism.csv` | `322b3a8f47fd` |
| `results/coupling/reporting_standard/parity_bound.csv` | `d6e2861fcfef` |
| `results/coupling/reporting_standard/precision_moments.csv` | `a304e99c367a` |
| `results/coupling/reporting_standard/quadrants.csv` | `fd2dff5841ed` |
| `results/coupling/reporting_standard/rho_floor_observed_p.csv` | `7dc408fa030a` |
| `results/coupling/reporting_standard/rho_floor_observed_p_meta.json` | `5bf48dec6605` |
| `results/coupling/reporting_standard/rho_sd_fit.csv` | `7af9afbd833a` |
| `results/coupling/reporting_standard/sample_precision_summary.csv` | `84c7032b2d71` |
| `results/dilution/A2_points.csv` | `1e3d789c5927` |
| `results/dilution/A3_REPORT.md` | `4ec31ed3e179` |
| `results/dilution/dilution_curves.csv` | `e4589b87598b` |
| `results/dilution/k_dispersion.csv` | `c5042a27f66a` |
| `results/dilution/k_dispersion_noise.csv` | `4c2fe7a0febb` |
| `results/dilution/k_sigma_fitted.csv` | `210f8e9b4a6a` |
| `results/dilution/k_sigma_fitted_noise.csv` | `80c0eebbf381` |
| `results/dilution/n_sensitivity.csv` | `909e15eb868a` |
| `results/dilution/real_points.csv` | `fae89640c446` |
| `results/dilution/sim_input_all26.csv` | `4a33ed884645` |
| `results/dilution/sim_input_per_sample.csv` | `0980886f37e1` |
| `results/dilution/tp_noise_check.csv` | `32ce376c8975` |
| `results/gate_per_donor.csv` | `e35a20095c65` |
| `results/gate_run_meta.json` | `32bd13c1caf0` |
| `results/natural/176078_per_sample_precision.csv` | `445e4b7dded0` |
| `results/natural/198732_per_sample_metrics.csv` | `fbe4588bf3a0` |
| `results/q_analysis/q_crosscell.csv` | `e185ab48e48b` |
| `results/q_analysis/q_donor_level.csv` | `67d158e9a32a` |
| `results/q_analysis/q_identity_residual.csv` | `c7fa3195d2ef` |
| `results/q_analysis/q_null_rho.csv` | `53b0bc9cca11` |
| `results/q_analysis/q_rule_summary.csv` | `fe3f32ecb95d` |
| `results/week3/gse161529/per_sample_metrics.csv` | `57b7589eba73` |
| `results/week3/gse161529/run_info.json` | `5865f6540933` |
| `results/week3/gse176078/results/per_sample_metrics.csv` | `99c87337babc` |
| `results/week3/gse176078/results/run_info.json` | `2df425960b76` |
| `results/week3/gse176078/results_author/failures.csv` | `39e8d93161c5` |
| `results/week3/gse176078/results_author/per_sample_metrics.csv` | `b479fd8e46ff` |
| `results/week3/gse176078/results_author/run_info.json` | `5d1149f8756c` |
| `results/week3/gse176078/results_author_smallcaf/per_sample_metrics.csv` | `dfb270f73dcd` |
| `results/week3/gse176078/results_author_smallcaf/run_info.json` | `c4a31848c120` |
| `results/week3/gse176078/results_cross/annotation_check.csv` | `445e4b7dded0` |
| `results/week3/gse176078/results_cross/cross_stats.csv` | `912c78c81a5f` |
| `results/week3/gse176078/results_cross/expand_report.md` | `914c10f62f39` |
| `results/week3/gse176078/results_cross/fig_expand_cohort.pdf` | `c6c78c4a9461` |
| `results/week3/gse176078/results_cross/fig_expand_cohort.png` | `fc41189c07a7` |
| `results/week3/gse176078/results_cross/meta.csv` | `630406fa4ff2` |
| `results/week3/gse176078/results_cross/run_info.json` | `390e78885929` |
| `results/week3/logs/01_gse161529.log` | `a7e150da4cca` |
| `results/week3/logs/02.log` | `c07360956ca6` |
| `results/week3/logs/02_gse161529.log` | `60d84dcd996f` |
| `results/week3/logs/11.log` | `3e7a4c863586` |
| `results/week3/logs/11_localref.log` | `63ae82ef9a07` |
| `results/week3/logs/12_author.log` | `0fbc9d35ce83` |
| `results/week3/logs/12_smallcaf.log` | `cb7d30a63d2d` |
| `results/week3/logs/21.log` | `f94c60256328` |
| `results/week3/logs/30.log` | `33c3f1995ebc` |
| `results/week3/logs/31.log` | `ab05f2f6307c` |
| `results/week3/logs/32.log` | `ccaa1bb20fa6` |
| `results/week3/logs/41.log` | `f7d2f50e0a48` |
| `results/week3/normal198732/results/failures.csv` | `ce179e4935c5` |
| `results/week3/normal198732/results/per_sample_metrics.csv` | `fbe4588bf3a0` |
| `results/week3/normal198732/results/run_info.json` | `e53029b9c1f2` |
| `results/week3/tnbc101/results_tnbc101/per_donor_metrics.csv` | `f4fce2cf0e11` |
| `results/week3/tnbc101/results_tnbc101/run_info.json` | `6a9904102308` |

---

## 变更记录

| 日期 | 变更 | 原因 |
|---|---|---|
| 2026-12-14 | 新增 **F163 / F164**（图 2 图注：CZI/ARTEMIS 的 precision 中位 0.748、调用比中位 1.332，产物 `dilution/A2_points.csv`）；摘要改 v4（Genome Biology 结构） | 补写图 2–4 图注时，图 2a 上标注的第三个队列数值只有合并口径的断言（F51），按 R2「先加断言再引用」补齐。**受影响文档**：`figures/A2_caption.md` |
| 2026-12-14 | 首次冻结（146 条断言） | 分析侧 blocking 清零（序 1–2、乳腺并表、CellTypist 对照全部完成），进入写作/出图期，需固定数字防止再动 |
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

## 本表**没有**覆盖的数字（正文引用前必须补断言）

> 共 **6** 类未覆盖（见 `freeze.py` 的 `PENDING` 常量）。每次 `--audit` 都会重列，无法靠遗忘绕开。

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
