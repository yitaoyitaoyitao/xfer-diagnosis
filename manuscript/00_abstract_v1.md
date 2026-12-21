# 摘要草稿 v4（主轴 A：秩相关不证明域可定量使用）

> 目标期刊：Genome Biology（Research 类型）；被拒后转 GigaScience
> 结构：Background → Results → Conclusions（Genome Biology 要求摘要分这三节，且摘要内不引参考文献）
> **v6 摘要（2026-12-18 并入第二谱系验证）：英文实测 249 词（不含节标题）**（实测口径同 `40_clean_submission.py`，已去 `[Fn]`、按空白切分）；`[Fn]` 为内部校验编号，投稿时删除。本次修订：Results 新增第二谱系一句（两非 CAF 数据集：肾上皮 73 位供者、T 细胞 975 位供者；合并精度保持在 0.749 [F485] 及以上，终点 rho 在 10 个单元中 7 个过线 [F478]，区室占比 rho 为 1 个 [F481]），为压词数删去基线六单元范围句与「秩关联随规则变符号」句（二者仍在正文 §2.1 / §2.5），「全部 30 单元」句保留；v4 定稿摘要见文末变更记录
> 上限依据：Genome Biology *Research* 投稿指南官方页面（2026-12-17 核对）：摘要不超过 250 词，Background / Results / Conclusions 三节，摘要内不引参考文献
> 本版已并入 `manuscript_review/GB_enquiry_abstract_250w.md` 的 250 词摘要（含 a8 决策表的漏放/误排数），英文与中文对照同步；变更记录见文末「本次改动（v4 定稿补入）」
> **v15 摘要（2026-12-20）：英文实测 247 词（不含节标签）、250 词（含节标签）**；Results 的 `flipping 14 [F575] verdicts` 改为 `flipping 14 [F575] rho-line verdicts`，同段 `(73 donors)` 改为 `(73)` 抵消 1 词；中文对照「判定翻转」改为「rho 线判定翻转」。
> **v14 摘要（2026-12-19）：英文实测 247 词（不含节标签）、250 词（含节标签）**；Results 新增敏感性终点 COL4A1 一句（16 [F552] 个单元过线、14 [F575] 个判定翻转）并等量压词；`cleared it` → `cleared 0.85 [F252]`；Conclusions `off-target purity` → `off-target fraction`；中文对照同步。
> **v13 摘要（2026-12-19）：英文实测 246 词（不含节标签）、249 词（含节标签）**；Results 的丰度对比例改用证据较强的 GSE198732（参考定义 2.87 → 报出 1.76 倍，F569–F570）；Conclusions 的终点位移改「with per-cell labels」，报告集措辞改为「warning signals for further checks」；中文对照同步。
> **v12 摘要（2026-12-19）：英文实测 247 词（不含节标签）、250 词（含节标签）**；Background 点名终点基因 SFRP4（SFRP4 阳性成纤维/CAF 区室），中文对照同步；其余数字与断言编号未变。
> **v10 摘要（2026-12-19）：英文实测 246 词（不含节标签）、249 词（含节标签）**；为把含节标签词数压到 250 词以内，删去 5 个词（five fibroblast/CAF rules→five gating rules、of 10 not reaching it→of the other 10、cleared the line→cleared it、three target lineages→three lineages、an unusable transfer→unusable transfers），数字与断言编号未变；中文对照同步。

**v46（2026-12-21）**：按第三方对 v42 审阅 §12 的建议，摘要整篇改写为「定量保真度」主线，不再以工作线作主要动机；英文按 `40_clean_submission.py` 口径实测 238 词（不含节标签）/ 241 词（含节标签；源文去 `[Fn]` 前为 245 / 248 词），≤250；Results 保留全矩阵范围、四格计数、COL4A1 判定翻转、GSE198732 的 rho/合并精度与丰度压缩、第二谱系过线数；Conclusions 按审阅 §13 改为排序保持 vs 定量保真度的综合句；中文对照同步。

**v39（2026-12-21）**：按第三方审阅改写 Results 首句（five rules 后注 four label-free, one label-using）与 Conclusions 的下界条件（called and reference counts sum past a donor's cell total），并压缩四处表述，词数不变；中文对照同步。

**v40（2026-12-21）**：按 v39 复审（R3）消除 "of 10 below it" 的代词歧义（改为 "of 10 [F257] below 0.85 [F252]"），并把「(73)/(975)」补成「(n=73)/(n=975)」；实测英文 245 词（不含节标签）/ 248 词（含节标签）。中文对照原已写明「rho 未过线的 10 个中」，无需改动。

**v41（2026-12-21）**：按第三方对 v40 的审阅（M1–M4）把 Results 的 `two [F261]` 改为 `2 [F261] (non-baseline)`（两单元均为非基线规则）；正文区分 pooled 主判据与 median 判据、§2.6 补全表的 recall 与训练来源重叠、§3.3 阈值降级为暂定内部值；中文对照同步。

**v43（2026-12-21）**：按第三方对 v42 的审阅（P1 术语），Background 的 `fibroblast/CAF compartment` 改为 `fibroblast/CAF-like stromal compartment`（参考集含 stellate、pericyte、mesenchymal、stromal 标签）；实测英文 246 词（不含节标签）/ 249 词（含节标签），词数未变；中文对照同步。

---

## 英文稿

**Background.** Single-cell annotations define the compartments used for downstream comparisons of abundance and cell state. Strong agreement between donor-level summaries may nevertheless conceal errors in compartment membership. We investigated whether cross-donor rank concordance constrains annotation error or distortion of downstream quantitative comparisons.

**Results.** We evaluated five annotation rules across six single-cell cohorts of 390 [F219] donors from four organs, using original annotations as a reference, not truth. Across 30 [F255] cohort–rule combinations, Spearman correlations between reference and computed within-compartment SFRP4-positive fractions ranged from −0.231 [F312] to 0.998 [F313]. Of 20 [F256] combinations with rho at or above 0.85 [F252], 2 [F261] had pooled precision below 0.60 [F253], including one with rho 0.939 [F43] and precision 0.135 [F42]. Conversely, 7 [F262] of 10 [F257] below the threshold reached the 0.60 [F253] precision line. Replacing SFRP4 with COL4A1 changed the threshold classification in 14 [F575] of 30 [F255] combinations. In GSE198732, endpoint rho was 0.899 [F04] and pooled precision 0.928 [F49], yet the reference-defined abundance contrast of 2.87-fold [F569] was reduced to 1.76-fold [F570]. In exploratory analyses of kidney epithelium and blood T cells, endpoint rho reached the threshold in 7 [F478] units while compartment-share rho did in 1 [F481]. Count-based inequalities constrained precision and recall but generally identified neither quantity.

**Conclusions.** Strong donor-level rank concordance does not establish cell-level annotation accuracy or preservation of downstream quantitative contrasts. We propose reporting donor-level cell counts, call ratios, reference-relative precision and recall where available, and endpoint displacement. These quantities distinguish preservation of donor ordering from quantitative fidelity and identify limitations that rank correlation alone cannot resolve.

**Keywords:** cell type annotation; label transfer; rank correlation; single-cell atlas; annotation error; reporting checklist
---

## 引用

v4 起摘要不引参考文献（Genome Biology 要求摘要内不引文献）。v3 摘要引过的三篇仍是正文文献表的第 1–3 条
（scGate、popV、RNA-content 审计框架），题录见 `04_references.md`。

---

## 中文对照

**背景**：单细胞注释界定用于下游丰度与细胞状态比较的区室。供者层面的汇总量即使高度一致，也可能掩盖区室归属错误。我们考察跨供者秩相关能否约束注释误差或下游定量比较的失真。

**结果**：我们在来自 4 个器官的 6 个单细胞队列（390 [F219] 位供者）上评估 5 条注释规则，以原始注释为参照而非真值。在 30 [F255] 个队列×规则组合中，参考注释与计算所得区室内 SFRP4 阳性比例的 Spearman 相关从 −0.231 [F312] 到 0.998 [F313]。rho 达到 0.85 [F252] 的 20 [F256] 个组合中，2 [F261] 个合并精度低于 0.60 [F253]，其中一个 rho 为 0.939 [F43]、精度为 0.135 [F42]。相反，rho 低于该阈值的 10 [F257] 个组合中，7 [F262] 个达到 0.60 [F253] 精度线。以 COL4A1 替换 SFRP4 使 30 [F255] 个组合中的 14 [F575] 个改变阈值分类。在 GSE198732 中，终点 rho 为 0.899 [F04]、合并精度为 0.928 [F49]，但参考定义的 2.87 倍 [F569] 丰度对比被压缩为 1.76 倍 [F570]。在肾上皮与外周血 T 细胞的探索性分析中，终点 rho 在 7 [F478] 个单元过线，区室占比 rho 在 1 [F481] 个单元过线。基于计数的容斥不等式约束了精度与召回，但通常无法确定其中任一量。

**结论**：强供者层秩相关不能证明逐细胞注释准确，也不能证明下游定量对比被保住。我们建议报告供者层细胞计数、调用比、可得的相对参考精度与召回，以及终点位移。这些量区分供者排序的保持与定量保真度，并揭示单靠秩相关无法解决的局限。

**关键词**：细胞类型注释；标签迁移；秩相关；单细胞图谱；注释误差；报告检查清单
---

## 写作自检（按 AGENTS.md §6）

- [x] `freeze.py --verify` 退出码 0（248 条全过，2026-12-17）
- [x] `check_writing.py --dir manuscript` 退出码 0（紧邻规则）
- [x] 每个机制句都带失效条件或边界
- [x] 每个队列结论都写了"在哪几个队列上"
- [x] 未出现 §3 禁止表述（逐条对照过 7 项）
- [x] 新增数字（F107–F120）已补断言；两张新产物有生成脚本与六项自检
- [x] `test_writing_rules.py` 18 例全过（改检查器必跑）

## 本次改动（v2 → v3）

| # | 审核意见 | v2 | v3 | 依据 |
|---|---|---|---|---|
| 1 | 96.7% 句与模拟不符、只在 β=−0.35 成立 | "different rules … still passes rho>=0.85 and p<0.05 in 96.7%" | **整句删除**，改为「零错判门控的 rho 中位只有 0.804（n=12）」 | `31_coupling_sim.py` 的 null 分支是单门控配对置换，无「不同规则排序」，p 为丰度组间 Mann–Whitney |
| 2 | 「floor」是误称 | "resampling floor" | "a gate with zero classification error still returns a median rho"；结论段"the rho that a zero-error gate would attain" | 原表 `position=below` 有 9 个单元，中位数不是下界；新建 `floor_gate_correct.csv`（改名 `ceil_med`） |
| 3 | a5/a7 同单元两套数 | 混引 0.468 与 0.600/0.804 | CellTypist 句**只用胰腺**（0.885/0.938 对 0.262/0.909），完全避开肺的两套数；F111–F113 记录 n | 主矩阵要求作者成纤维细胞≥20，对照只要求≥300 细胞 |
| 4 | CellTypist 例选错、rho "stays" 不准 | "raises precision to 0.878 from 0.744 … rho stays at 0.804 and 0.600" | "rho of 0.885 and 0.938 go with precisions of 0.262 and 0.909"；补「在作者标签上训练、非独立参照」 | 肺两种实现 rho 均 <0.85，说明不了假通过 |
| 5 | 「precision tracks its mean」无产物 | "precision tracks its mean" | 撤回：改为"we could not show that precision tracks a different moment … report as dissociable" | 15 单元 P~mean_d R²=0.204（t=1.83，不显著），P~sd_p 0.354；新产物 `precision_moments.csv` |
| 6 | 未写出门控对象与端点 | 只有 "endpoint"、"domain" | Question 段补 SFRP4⁺ CAF、四区室、端点为供者内 SFRP4⁺ 比例、以作者标签为参照而非真值 | — |
| 7 | "under-calls 0.603-fold" 不通 | "under-calls 0.603-fold" | "calls only 60% of the true domain in fetal pancreas" | 胰腺数据集实为胎胰 |
| 8 | 3.97 组未说队列 | "The bias is directional:" | "in GSE176078 (n = 23)" | `empirical_coupling.csv` |
| 9 | 中文病句 / 中英不对应 | "故只能用固定系数的说法不成立"；"可估计的偏差" vs "The bias is directional" | "即便这条经验关系也不能用固定系数迁移"；中英均改为「偏差还会传到对比量上」 | — |
| 10 | 引用 [3] 不支持现在那句 | 明引 [3] 说"注释是结构性混杂" | 改为不加引用的弱化表述（"arguably"），[3] 仅保留在文献表 | PubMed 43122276 摘要讲的是 RNA-content 与基因集打分 |
| 11 | [3] 占位题名 | "RNA-content auditing framework for gene-set scoring" | Fu J. *Scoring cell types by RNA content…* | 已核 PubMed 题名页 |
| 12 | 排版 | R2 / >= / rho | 同上（投稿前全局替换为 R² / ≥ / ρ；编号投稿时删） | — |
| 13 | **审稿后自查发现**：CellTypist 句的 precision 用 "respectively" 隐式配对 | "0.262 [F61] and 0.909 [F60] for local gating and CellTypist respectively" | 改为带标签明写「local gating … CellTypist …」，并把两个 precision 各钉一条本数据集断言 F119/F120 | 英文 respectively 默认「前者对前者」，读者会把 0.262 派给 CellTypist；数值靠语序配对本就该避免 |

## 未解决的

**仍待办**

1. **[2] 卷页**：作者列表已核，卷页需按 DOI 在投稿系统拉取。[1] 本轮未复核。
2. **正文参考文献量**：摘要只需 3 条，正文若投 BMP 需补到 25 条以上（现有候选约 12 条）。
3. **「注释是结构性混杂」缺直接文献**：若要保留实证口吻，需补一篇单细胞注释误差 / 标签噪声的原始方法学论文。
4. **词数**：v3 为 521 词（v2 为 396）。BMP 投稿须知页本次抓取失败，摘要上限未确认；
   [3] 自身摘要约 330 词可作旁证但不能替代规定。若转投 250 词上限刊物需大砍。
5. **β 未跑的中间点**：GSE198732 实测 β̂ = −0.246，介于模拟网格 −0.2 与 −0.35 之间。
   （注：原「−0.2 时 0.3%、−0.35 时 96.7%」是旧 null 实现下的假证书率，2026-12-18 重跑后已撤回，
   重做后的零效应家族见 Methods 4.5 与 Fig. S1（Additional file 7）。）

## 本次改动（v3 → v4，改投 Genome Biology）

| # | 改动 | v3 | v4 | 依据 |
|---|---|---|---|---|
| 1 | 结构 | Background / Question / Approach / Results / Conclusion 五节 | Background / Results / Conclusions 三节 | Genome Biology 的 Research 摘要分三节 |
| 2 | 引用 | 摘要内引 [1] [2] | 摘要内不引文献 | 同出版社官方页面要求摘要不引参考文献 |
| 3 | 词数 | 521 词 | 见文首实测值 | 同出版社其他期刊官方页面为 350 词上限（Genome Biology 自身页面未打开，属旁证） |
| 4 | 删去的数字 | COL1A1 三器官；结肠零错判门控中位；胰腺半宽 0.279；状态位移 1.07→1.52 与两个比值；分规则 +0.60；拟合 R2 与两条斜率 | 保留肺/胰腺零错判门控中位 | 压词数；删去的数字全部仍在正文与图注中 |
| 5 | 新增 | — | 关键词 6 个；结论段写明"只能得到上界、只排除不证明" | 关键词为该刊必填项；结论与正文 §3.2 对齐 |
| 6 | 保留的限定 | — | 作者标签为参照非真值；自动注释器非独立参照；拟合斜率随器官变化 | 第六轮审核确定的边界句，不因压词数而删 |

## 本次改动（v1 → v2，2026-12-16）

| # | 改动 | v1 | v2 | 依据 |
|---|---|---|---|---|
| 1 | 胰腺队列发育阶段标签 | Table 1 / Table S8 写 `fetal normal` | `normal (adult)`；Methods 4.1 补元数据（20 供者、22–77 岁、disease 全 normal、4 项原始研究、3 种 assay；F181–F186） | 公开 h5ad obs 的 `development_stage`/`disease` 无 fetal 字样；旧标签来自 CellTypist 模型名 `Fetal_Human_Pancreas`（N1） |
| 2 | 胰腺 Cohort 来源引用 | [16]（肺图谱） | [10]（Xu et al. 2023 胰腺整合） | 参考文献 10 为 CELLxGENE 胰腺整合；[16] 为肺图谱 |
| 3 | CellTypist 对照（胰腺） | 单模型 `Fetal_Human_Pancreas`：precision 0.262→0.909，rho 0.885→0.938 | 成人模型网格：三个单研究模型 precision 0.734–0.949（F172/F173）、rho 0.866–0.982（F175/F176），合并模型 0.998/1.000（F174/F177，同源天花板）；旧值降为敏感性 | 成人队列配成人模型；合并模型标签集与参考相同，不是独立验证；F178–F180 逐细胞一致率 0.971/0.984/0.974 |
| 4 | §2.2 归因 | "只能归到组织层面" | 组织差异叠加研究/assay 构成差异（四项研究、三种 assay） | 同一阈值在胰腺内部随研究/建库方式不同（Tosti/Fasolino/Muraro），不能全归因于组织 |
| 5 | 摘要词数 | 354 词（超 350） | 348 词 | 40_clean_submission.py 断言 ≤350（A1 增补后重新压词） |

| 6 | rho 口径（评审 A1） | Abstract/§1 描述成「作者注释的区室」而全篇用终点 rho | 主指标仍为 endpoint；§1 同时定义两个每样本比例；§2.3 + Table 2 并列两口径 rho，主动交代 GSE198732 在区室占比口径 0.748 跌破 0.85；Methods 4.3 定义两口径与主次理由；§3.4 补定义边界 | `results/dilution/real_points.csv` 的 `rho_comp`、`n_sensitivity.csv`；F187–F189 |

> 更正：上文「本次改动 v2 → v3」第 4 行依据里「胰腺数据集实为胎胰」一句是错的——该队列为成人正常胰腺，fetal 来自模型名。旧行保留作历史记录，以本表为准。

## 本次改动（v4 → v5，2026-12-17，回应 DSH 数据核对）

| # | 核对意见 | v4 | v5 | 依据 |
|---|---|---|---|---|
| 1 | 「error-free / zero-error gate」不是端点重抽的性质 | "an error-free gate, resampled from observed counts … so a correct gate more often fails than passes" | 改为 finite-cell endpoint-sampling reference：固定作者比例、按 n_i 细胞重估端点；删去「正确门控更常失败」 | `a_rho_floor_obs.py` 为 k=0 均值无位移的端点抽样分布；真零错判时 rho=1；胰腺中位 0.804 [F108] 是该抽样参考，不是门控结局 |
| 2 | GEO 乳腺两队列的区间在旧表中不存在 | 区间陈述覆盖两 GEO 队列 | 表扩展到 6 队列×5 规则 = 30 单元（S6 30 行）；观测 in/below/above = 9/19/2；基线 ruleA 为 2/3/1 | 30 单元 `floor_gate_correct.csv`；F199–F212 |
| 3 | 「编码方向」与 parity 条件 | — | 摘要未涉；正文改为 amplified；parity 句限定为同质模拟并写出实测 5/26 过 parity、+0.39 | F213–F217 |

## 本次改动（v4 定稿补入，2026-12-17：并入 250 词摘要与 a8 决策表）

| # | 改动 | 改前 | 改后 | 依据 |
|---|---|---|---|---|
| 1 | 摘要长度 | 345 词（≤350 的 BMC 口径） | **246 词**（不含节标题）/ 249 词（含节标题），≤250 词 | Genome Biology *Research* 指南（2026-12-17 核对）：摘要不超过 250 词；文本取自 `manuscript_review/GB_enquiry_abstract_250w.md`，补 `[Fn]` 后入稿 |
| 2 | 摘要新增的量化收益 | 无 | 20 个 ρ 过线单元中 2 个 precision<0.60（漏放），10 个未过线中 7 个 precision≥0.60（误排除） | `results/a8/decision_metrics.csv`；F256/F261/F257/F262/F253 |
| 3 | 摘要删去/合并 | 胰腺半宽 0.279、肺队列冻结污染/误判阳性率对照、自动注释器句、两个 GEO 乳腺 0.910/0.748 并列 | half-width、机制句、注释器句仍在正文与图注；乳腺句只保留 GSE198732 0.899/0.748；数值与断言未变 | 压至 250 词；保留 `a reference, not truth` 与 `cannot certify a usable one` 两条边界句 |
| 4 | 正文 §2.5 新增决策表一段 | 只有 2/7 两个方向句 | 补 25/5、18/3、漏放率 0.400、误排除率 0.280、不一致率 0.300，以及区室占比口径敏感性 17/1/9/4 及 0.200/0.360/0.333 | `results/a8/decision_table.csv`、`decision_metrics.csv`；F255–F273 |
| 5 | Methods 4.3 | 只定义两条线 | 补一句说明 a8 决策表由 `code/a8_decision_table.py` 从冻结表生成 | 复现路径 |
| 6 | `40_clean_submission.py` 摘要断言 | ≤350 词 | ≤250 词（与目标刊上限一致） | 防回归；`freeze.py --audit` 更新其 md5 |
| 7 | 中文对照与标题页词数 | 345 词记录、旧中文摘要 | 同步为 246 词版与新的中英对照 | `05_title_page.md` 两项词数 |

## 本次改动（v6 → v9，2026-12-19：外部评审后的定向修订）

| # | 改动 | v6 | v9 | 依据 |
|---|---|---|---|---|
| 1 | 结论段写明受试范围 | 泛称「秩相关超过阈值只说明排序被保住」 | 「Across five gating rules and three target lineages」；并写明两个非 CAF 数据集没有检验 pass-fail 这一臂（The non-CAF datasets did not test the pass-fail arm） | 标题按作者决定不加谱系限定；范围限定只写进摘要与结论（正文 §3.4 已有限定） |
| 2 | 压词至 250 词上限 | 249 词 | 250 词（`40_clean_submission.py` 断言通过） | 新增范围句后删去 Results 的冗余短语（At common donor counts、two、all 等），未删任何数字与断言引用 |
| 3 | 结果句措辞 | two non-CAF datasets (kidney epithelium, 73 donors; T cells, 975 donors) | non-CAF kidney epithelium (73 donors) and T cells (975 donors) | 压词；数值与 F478/F481/F485 未变 |
| 4 | 中文对照同步 | — | 结论、结果句同步 | 与英文一一对应 |

## 本次改动（v5 → v6，2026-12-18：并入第二谱系验证）

| # | 改动 | v5 | v6 | 依据 |
|---|---|---|---|---|
| 1 | Results 新增句 | — | 两非 CAF 数据集（肾上皮 73 位供者；T 细胞 975 位供者）：合并精度保持在 0.749 [F485] 及以上、终点 rho 在 10 个单元中 7 个过线 [F478]、区室占比 rho 为 1 个 [F481] | `results/lineage2/summary_lineage2_overview.csv`；F478、F481、F485 |
| 2 | 删去的句子 | 基线六单元 rho / pooled precision 范围句（0.468–0.983、0.270–0.928）；「秩关联随规则变符号」句 | 只保留全部 30 单元范围（−0.231 至 0.998、0.135 至 0.988） | 压词数；删去的数字仍在正文 §2.1 与 §2.5 |
| 3 | 词数 | 244 词 | 249 词（≤250，`40_clean_submission.py` 断言） | Genome Biology Research 摘要上限 |

## 本次改动（v9 → v10，2026-12-19：外部评审回应）

| # | 改动 | v9 | v10 | 依据 |
|---|---|---|---|---|
| 1 | 标题加最小范围限定 | an annotated compartment | an annotated fibroblast/CAF compartment（题名页、README、CITATION.cff、cover letter、`40_clean_submission.py` 同步） | 外部评审：标题的范围限定应与正文 §3.4 的三谱系/五规则限定一致；作者确认执行 |
| 2 | 摘要词数 | 250 词（不含标签）/ 253 词（含标签） | 246 词（不含标签）/ 249 词（含标签）；压词未改任何数字与断言 | Genome Biology ≤250 词上限按含节标签口径也满足 |
| 3 | 结论措辞 | three target lineages / an unusable transfer | three lineages / unusable transfers | 同为压词 |
