#!/usr/bin/env python
"""
FREEZE 工具：把「进正文的每个数字」绑定到产物 + 字段 + 期望值，并校验未被篡改。

两种模式
--------
  python freeze.py --audit   生成/刷新 FREEZE.md 与 freeze_manifest.json，并当场跑一遍断言
  python freeze.py --verify  只跑断言 + 校验所有产物 md5（冻结后每次改代码/重跑都用这个）

为什么这样设计（而不是把数字抄进一个 md 就完事）
------------------------------------------------
抄数字的冻结只是「当时对」，一周后重跑一次脚本就失效且无人知道。
这里的每条断言都写成「文件 · 行选择 · 字段 · 期望值」，脚本能真的去读产物比对。
任何一条不符，`--verify` 直接非零退出 —— 这样"数字动过"这件事无法被静默忽略。

纪律
----
1. **断言只增不删**：删断言等于删证据。要改数，先改产物、再改断言，且必须在 FREEZE.md 的
   「变更记录」里写明日期与原因。
2. **正文只能引用带 `[Fn]` 号的断言**。没有编号的数字不许进正文。
3. `--audit` 会同时写 `freeze_manifest.json`（产物 md5）。`--verify` 会比对 md5，
   产物被改过即报错，即使数值恰好没变（防止"改了算法但结果碰巧一样"被当成没改）。

用法：
    python code/freeze.py --audit      # 在当前目录（paperA_xfer_diagnosis/）执行
    python code/freeze.py --verify
"""

import argparse
import csv
import hashlib
import json
import math
import os
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
MANIFEST = ROOT / "freeze_manifest.json"
FREEZE_MD = ROOT / "FREEZE.md"

TOL = 5e-4   # 断言容差：正文一律报 3 位小数或 2 位百分，5e-4 足以覆盖四舍五入

# ---------------------------------------------------------------- 编号分段（AGENTS.md R3b）
# 编号一旦分配永久占用：某条断言被废弃也留空号，避免历史文档里的 [F23] 指向另一个数字。
BANDS = [
    ("F01", "F09", "自然实验（三队列 rho / precision / ratio）", "results/dilution/real_points.csv"),
    ("F10", "F19", "稀释模拟 A-3（含 TP 噪声地板）", "results/dilution/"),
    ("F20", "F39", "方向耦合 A-4（β̂ / 恒等式 / 假证书）", "results/coupling/"),
    ("F40", "F59", "主矩阵 30 单元 A-6", "results/a6/"),
    ("F60", "F69", "自动注释器对照 A-7", "results/a7/"),
    ("F70", "F79", "跨单元秩相关（C2 承重）", "results/a6/cross_unit_spearman.csv"),
    ("F80", "F99", "新增分析（按报告顺延）", "—"),
    ("F100", "F199", "写作期补充（摘要/正文引用时按需补，2026-12-14 起）", "—"),
]


def audit_bands(ids):
    """检查编号是否落在声明的分段内，且无重复。返回问题列表。"""
    probs = []
    seen = {}
    for aid in ids:
        num = int(aid[1:])
        hit = [b for b in BANDS if int(b[0][1:]) <= num <= int(b[1][1:])]
        if not hit:
            probs.append(f"{aid} 不在任何分段内（见 AGENTS.md R3b）")
        if aid in seen:
            probs.append(f"{aid} 重复出现")
        seen[aid] = True
    # 检查断言表里是否有重复 id（ids 是 set，需从 A 里查）
    from collections import Counter
    c = Counter(a[0] for a in A)
    for k, v in c.items():
        if v > 1:
            probs.append(f"{k} 在断言表中重复 {v} 次")
    return probs


# ---------------------------------------------------------------- 断言表
# 每条: (编号, 文件, 行选择 dict, 字段, 期望值, 说明, 正文出处)
# 期望值用「正文实际会写的精度」写，避免 0.9348 与 0.935 之争。
A = [
    # ===== §1 三队列自然实验（同一条规则、同一端点）=====
    ("F01", "dilution/real_points.csv", {"cohort": "GSE176078"}, "rho_endpoint", 0.935,
     "176078 终点 rho（n=23）", "摘要/§1 表"),
    ("F02", "dilution/real_points.csv", {"cohort": "GSE176078"}, "precision_median", 0.582,
     "176078 实测 precision 中位（TP/called）", "摘要/§1 表"),
    ("F03", "dilution/real_points.csv", {"cohort": "GSE176078"}, "ratio_median", 1.719,
     "176078 判出/作者比（过判 1.72 倍）", "§1 表"),
    ("F04", "dilution/real_points.csv", {"cohort": "GSE198732"}, "rho_endpoint", 0.899,
     "198732 终点 rho（n=26）", "§1 表"),
    ("F05", "dilution/real_points.csv", {"cohort": "GSE198732"}, "precision_median", 0.950,
     "198732 实测 precision 中位", "§1 表"),
    ("F06", "dilution/real_points.csv", {"cohort": "GSE198732"}, "ratio_median", 0.781,
     "198732 判出/作者比（漏检 0.78）", "§1 表"),

    # ===== §2 A-3 稀释模拟（P1）=====
    ("F10", "dilution/dilution_curves.csv", {"cohort": "GSE176078", "model": "over", "level": 0.0},
     "rho_endpoint_median", 1.000, "k=0 时 rho（解析包络，无 TP 噪声）", "§2 表"),
    ("F11", "dilution/dilution_curves.csv", {"cohort": "GSE176078", "model": "over", "level": 0.95},
     "rho_endpoint_median", 0.995, "k=0.95 时 rho", "§2 表"),
    ("F12", "dilution/dilution_curves.csv", {"cohort": "GSE176078", "model": "over", "level": 0.95},
     "precision_median", 0.512, "k=0.95 时 precision", "§2 表"),
    ("F13", "dilution/dilution_curves.csv", {"cohort": "GSE176078", "model": "over", "level": 0.50},
     "precision_median", 0.668, "k=0.50 时 precision", "§2 表"),
    ("F14", "dilution/tp_noise_check.csv", {"model": "over_noise", "level": 0.0},
     "rho_endpoint_median", 0.980, "含 TP 噪声时 k=0 的抽样地板", "§2 关键句"),
    ("F15", "dilution/k_sigma_fitted_noise.csv", {"level": 0.0}, "rho_endpoint_median", 0.979,
     "含噪 σ 拟合曲线在 k=0 处的截距（= 地板）", "§2 反解段"),

    # ===== §3 A-4 方向耦合（P2，C4）=====
    ("F20", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "beta_hat", -0.158,
     "176078 耦合系数 β̂", "摘要/C4"),
    ("F21", "coupling/empirical_coupling.csv", {"cohort": "GSE198732"}, "beta_hat", -0.246,
     "198732 耦合系数 β̂", "摘要/C4"),
    ("F22", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "comp_inflate", 0.730,
     "176078 丰度对比压缩倍数 exp(2β)", "摘要/C4"),
    ("F23", "coupling/empirical_coupling.csv", {"cohort": "GSE198732"}, "comp_inflate", 0.612,
     "198732 丰度对比压缩倍数", "摘要/C4"),
    ("F24", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "rho_mu_comp", -0.405,
     "176078 ρ(μ, 真实占比)（p=0.055 边缘）", "C4"),
    ("F25", "coupling/empirical_coupling.csv", {"cohort": "GSE198732"}, "rho_mu_comp", -0.895,
     "198732 ρ(μ, 真实占比)（p=6.6e-10）", "C4"),
    ("F26", "coupling/null_fpr.csv", {"cohort": "GSE198732", "beta": -0.35},
     "rho_pass_and_sig", 0.967, "零效应队列同时拿到 rho≥0.85 与 p<0.05 的比例（n=300）", "摘要最反直觉一条"),
    ("F27", "coupling/null_fpr.csv", {"cohort": "GSE198732", "beta": -0.35}, "cert_lo", 0.940,
     "上述比例的 Wilson 95%CI 下界", "C4"),
    ("F28", "coupling/null_fpr.csv", {"cohort": "GSE198732", "beta": -0.35}, "cert_hi", 0.982,
     "上述比例的 Wilson 95%CI 上界", "C4"),
    ("F29", "coupling/null_fpr.csv", {"cohort": "GSE176078", "beta": -0.35},
     "rho_pass_and_sig", 0.000, "同 β 下过判结构的假证书率（对照，应为 0）", "C4"),
    ("F30", "coupling/coupling_curves.csv", {"cohort": "GSE176078", "beta": 0.0},
     "rho_ep_median", 0.978, "过判结构 β=0 的抽样地板（含 TP 噪声）", "§3 窗口错位段"),
    ("F31", "coupling/coupling_curves.csv", {"cohort": "GSE176078", "beta": 1.0},
     "rho_ep_median", 0.676, "过判结构 β=+1 时 rho（窗口错位的上界）", "§3 表"),
    ("F32", "coupling/coupling_curves.csv", {"cohort": "GSE176078", "beta": 0.2},
     "rho_ep_median", 0.937, "β=+0.20 的 rho（同一 rho 对应 1.49×）", "§3 表"),

    # ===== §4 A-6 主矩阵（30 单元）ruleA 一行 =====
    ("F40", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "ruleA"},
     "precision_pooled", 0.753, "肺 ruleA 合并 precision", "§4 矩阵"),
    ("F41", "a6/rho_endpoint_plus.csv", {"dataset": "01ff5cf0", "rule": "ruleA"},
     "rho", 0.468, "肺 ruleA 的 rho（**唯一低于 0.5 的 ruleA 单元**）", "§4 矩阵"),
    ("F42", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "ruleB"},
     "precision_pooled", 0.135, "胰腺 ruleB precision（假通过单元）", "§4 假通过"),
    ("F43", "a6/rho_endpoint_plus.csv", {"dataset": "31f657dc", "rule": "ruleB"},
     "rho", 0.939, "胰腺 ruleB 的 rho（假通过单元）", "§4 假通过"),
    ("F44", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "ruleB"},
     "ratio_pooled", 6.634, "胰腺 ruleB 判出/作者比（过判 6.6 倍）", "§4 假通过"),
    ("F45", "a6/summary_pooled_plus.csv", {"dataset": "05a8c945", "rule": "ruleA"},
     "precision_pooled", 0.842, "结肠 ruleA 合并 precision（n=285）", "§4 矩阵"),
    ("F46", "a6/rho_endpoint_plus.csv", {"dataset": "05a8c945", "rule": "ruleA"},
     "rho", 0.983, "结肠 ruleA 的 rho", "§4 矩阵"),
    ("F47", "a6/summary_pooled_plus.csv", {"dataset": "GSE176078", "rule": "ruleA"},
     "precision_pooled", 0.628, "176078 ruleA 合并 precision（author-anchored 口径）", "§4 矩阵"),
    ("F48", "a6/rho_endpoint_plus.csv", {"dataset": "GSE176078", "rule": "ruleA"},
     "rho", 0.935, "176078 ruleA 的 rho", "§4 矩阵"),
    ("F49", "a6/summary_pooled_plus.csv", {"dataset": "GSE198732", "rule": "ruleA"},
     "precision_pooled", 0.928, "198732 ruleA 合并 precision", "§4 矩阵"),
    ("F50", "a6/rho_endpoint_plus.csv", {"dataset": "GSE198732", "rule": "ruleA"},
     "rho", 0.899, "198732 ruleA 的 rho", "§4 矩阵"),
    ("F51", "a6/summary_pooled_plus.csv", {"dataset": "CZI_TNBC101", "rule": "ruleA"},
     "precision_pooled", 0.781, "CZI ruleA 合并 precision", "§4 矩阵"),
    ("F52", "a6/rho_endpoint_plus.csv", {"dataset": "CZI_TNBC101", "rule": "ruleA"},
     "rho", 0.929, "CZI ruleA 的 rho", "§4 矩阵"),
    ("F53", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerPDGFRA"},
     "recall_pooled", 0.117, "胰腺 PDGFRA 召回（解释 −0.231 的 rho）", "§4 PDGFRA 段"),
    ("F54", "a6/rho_endpoint_plus.csv", {"dataset": "31f657dc", "rule": "markerPDGFRA"},
     "rho", -0.231, "胰腺 PDGFRA 的 rho（全文唯一负值）", "§4 PDGFRA 段"),

    # ===== §5 A-7 CellTypist 对照 =====
    # ⚠ 2026-12-14 更正：F60/F61/F65/F66 的 precision 全变了。旧 `pooled_precision`
    #   把 `p_tp_{域} × n_{域}` 当 TP，而 `p_tp` 是「域内 SFRP4⁺ 比例」、不是「域∩作者域」。
    #   改用真交集（`n_inter_*`）后 precision 普遍上升；rho 列未受影响（不经过该函数）。
    ("F60", "a7/a7_summary.csv", {"dataset": "01ff5cf0"}, "precision_celltypist_pooled", 0.878,
     "肺 CellTypist 合并 precision（真交集 2302/2621；旧误值 0.377）", "§5"),
    ("F61", "a7/a7_summary.csv", {"dataset": "01ff5cf0"}, "precision_ruleA_pooled", 0.744,
     "肺 ruleA 合并 precision（真交集 2731/3673；旧误值 0.336）", "§5"),
    ("F62", "a7/a7_summary.csv", {"dataset": "01ff5cf0"}, "rho_author_celltypist", 0.804,
     "肺 rho(作者, CellTypist)", "§5"),
    ("F63", "a7/a7_summary.csv", {"dataset": "01ff5cf0"}, "rho_author_ruleA", 0.600,
     "肺 rho(作者, ruleA)", "§5"),
    ("F64", "a7/a7_summary.csv", {"dataset": "01ff5cf0"}, "rho_ruleA_celltypist", 0.633,
     "肺两个独立实现之间的一致性（最低值，C2 的支撑）", "§5/§6"),
    ("F65", "a7/a7_summary.csv", {"dataset": "05a8c945"}, "rho_author_celltypist", 0.973,
     "结肠 rho(作者, CellTypist)（n=533）", "§5"),
    ("F66", "a7/a7_summary.csv", {"dataset": "05a8c945"}, "rho_author_ruleA", 0.957,
     "结肠 rho(作者, ruleA)", "§5"),
    ("F67", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "rho_author_celltypist", 0.938,
     "胰腺 rho(作者, CellTypist)", "§5"),
    ("F68", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "rho_author_ruleA", 0.885,
     "胰腺 rho(作者, ruleA)", "§5"),
    # 2026-12-14 补：结肠 ruleA 的 precision（真交集 165764/205633）。
    # 与 A-6 的 0.842（F45）只差 0.036，但分母定义不同（A-6 用 gate_per_donor 的 tp/called，
    # A-7 用 a7 表的 n_inter/n，两者供者集相同、细胞集相同），差异来自 CellTypist 的 kept 对齐。
    ("F69", "a7/a7_summary.csv", {"dataset": "05a8c945"}, "precision_ruleA_pooled", 0.806,
     "结肠 ruleA 合并 precision（n=533；旧误值 0.139）", "§5"),
    # 摘要 v2 补：小样本地板（与 F81/F82/F83 配成完整一组）
    ("F100", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "31f657dc", "rule": "ruleA"}, "floor_med", 0.804,
     "胰腺 ruleA 地板中位（n=12）", "摘要/§1"),
    ("F101", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "31f657dc", "rule": "ruleA"}, "halfwidth", 0.279,
     "胰腺 ruleA 地板半宽（n=12）", "摘要/§1"),
    ("F102", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "05a8c945", "rule": "ruleA"}, "halfwidth", 0.011,
     "结肠 ruleA 地板半宽（n=285；对照肺 0.114）", "摘要/§1"),
    ("F103", "a6/rho_precision_pearson.csv",
     {"scope": "30 单元（6 数据集 × 5 规则）"}, "pearson", 0.2372,
     "rho vs pooled precision 的 Pearson（n=30；弱相关，正文写 0.24）", "摘要/§2"),
    # 摘要 v2 补：rho ≈ a + b·sd(d)/sd(p) 的拟合（旧稿只在 A5_BATCH_REPORT 里写着，没有产物）
    # ⚠ 拟合是 **15 单元（3 器官 × 5 规则）**，不是 3 个队列——此前记录有误，已更正。
    # 结论句据此改为「描述性关系、非机制」，并用分器官斜率差 10 倍作失效条件。
    ("F104", "coupling/reporting_standard/rho_sd_fit.csv",
     {"scope": "全 15 单元（3 器官 × 5 规则）"}, "r2", 0.8065,
     "rho ≈ 1.2315 − 0.6721·sd(d)/sd(p) 的 R²（摘要写 0.81）", "摘要/结论"),
    ("F105", "coupling/reporting_standard/rho_sd_fit.csv",
     {"scope": "仅 肺（5 规则）"}, "slope", -1.5881,
     "肺的斜率；结肠 −0.1451、胰腺 −0.7123，极差约 10 倍（用 F106 钉结肠那个端）", "摘要/结论"),
    ("F106", "coupling/reporting_standard/rho_sd_fit.csv",
     {"scope": "仅 结肠（5 规则）"}, "slope", -0.1451,
     "结肠的斜率（与 F105 的 −1.5881 构成 10.9 倍差）", "摘要/结论"),

    # ===== 摘要 v3 补（2026-12-14 第六轮审核后新增）=====
    # 起因：v2 写「rho 与 precision 各自跟随误差的某个矩」，但「precision 跟随均值」没有产物。
    # 15 单元上复算：P ~ mean_d 仅 R²=0.204（不显著），P ~ sd_p 反而 0.354。故该半句撤回，
    # 并在断言里双向钉住「弱」——既防再写成显著，也防被反方读成「有中等关系」。
    ("F107", "coupling/reporting_standard/rho_sd_fit.csv",
     {"scope": "全 15 单元（3 器官 × 5 规则）"}, "slope", -0.6721,
     "截距 1.2315；与 F104 的 R² 同源，摘要 v3 写「rho 跟随 sd(d)/sd(p)」时同时引两者", "摘要/结论"),
    ("F108", "coupling/reporting_standard/floor_gate_correct.csv",
     {"dataset": "31f657dc"}, "ceil_med", 0.8042,
     "胰腺 n=12：**零错判**门控的 rho 中位（v2 误称「floor」；它低于 0.85，故正确门控反而多半不通过）",
     "摘要/§1"),
    ("F109", "coupling/reporting_standard/floor_gate_correct.csv",
     {"dataset": "05a8c945"}, "ceil_med", 0.9677,
     "结肠 n=285：零错判门控的 rho 中位（大样本下天花板才收窄）", "摘要/§1"),
    ("F110", "coupling/reporting_standard/floor_gate_correct.csv",
     {"dataset": "01ff5cf0"}, "ceil_med", 0.8821,
     "肺 n=15：零错判门控的 rho 中位", "摘要/§1"),
    ("F111", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "ruleA"},
     "n_donors", 15, "肺 ruleA 进主矩阵的供者数（a7 对照为 12 个可配对供者，口径不同）", "摘要/§5"),
    ("F112", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "ruleA"},
     "n_donors", 12, "胰腺 ruleA 进主矩阵的供者数（a7 对照为 19 个可配对供者）", "摘要/§5"),
    ("F113", "a6/summary_pooled_plus.csv", {"dataset": "05a8c945", "rule": "ruleA"},
     "n_donors", 285, "结肠 ruleA 进主矩阵的供者数（a7 对照为 533 个可配对供者）", "摘要/§5"),
    # ===== 摘要 v3 的 a7 同源断言（2026-12-14）=====
    # 起因：v2 的 CellTypist 句把 a5 的 rho 与 a7 的 precision 并排放，读者会以为是同一批供者。
    # 两者供者纳入不同（主矩阵要求作者成纤维细胞≥20；对照只要求 ≥300 细胞），
    # 故摘要统一改用 a7 同一批供者上的数，需把这三个数也钉住（F60/F61 已在 F60–F69 段）。
    ("F116", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "rho_author_ruleA", 0.8855,
     "胰腺：ruleA 的 rho（a7 口径，n=19 供者/14 可配对）——与 F60/F61 同一批供者", "摘要/结果"),
    ("F117", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "rho_author_celltypist", 0.9383,
     "胰腺：CellTypist 的 rho（同一批供者）；与 F116 一起构成「两种实现都过 0.85」", "摘要/结果"),
    # 「两件事」需要正面证据，不能只靠「弱相关 + 一个强拟合」的对称性去推。
    # Spearman 原值 rho~P 只有 0.20，且**按规则拆开后符号翻转**（ruleB −0.43，PDGFRA +0.66）
    # ——这正好排除了「同向但被别的因素掩盖」这种替代解释。
    ("F114", "a6/cross_unit_spearman.csv",
     {"scope": "30 单元（6 数据集 × 5 规则）", "metric": "rho 原值 vs P"}, "spearman", 0.1996,
     "rho 与 precision 的秩相关（Pearson 见 F103）；摘要「come apart」的正面依据", "摘要/结果"),
    ("F115", "a6/cross_unit_spearman.csv",
     {"scope": "分规则：ruleB（6 数据集）", "metric": "rho 原值 vs P"}, "spearman", -0.4286,
     "分规则后符号翻转（min；max 为 PDGFRA +0.657，见产物末行），故不能写「同向」", "摘要/结果"),
    ("F118", "a6/cross_unit_spearman.csv",
     {"scope": "分规则：markerPDGFRA（6 数据集）", "metric": "rho 原值 vs P"}, "spearman", 0.6571,
     "F115 的另一端（max）；两者符号相反，是「符号随规则翻转」的完整证据", "摘要/结果"),
    # 起因：摘要「同一批供者上 rho 都过线而精度差 3 倍」那句原写 "for local gating and CellTypist
    # respectively"，读者自然按 F61→ruleA、F60→CellTypist 顺序**反向**读（英文 respectively 的
    # 默认映射是「前者对前者」），于是 0.262 被派给 CellTypist。数字源表用行标签分开存，
    # 「哪一列属于谁」在正文里只能靠语序，靠语序就迟早会错。改为带标签的写法并各钉一条。
    ("F119", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "precision_ruleA_pooled", 0.2618,
     "胰腺 ruleA 合并 precision（= F61 的未舍入值；与 F116 同一批供者）", "摘要/结果"),
    ("F120", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "precision_celltypist_pooled", 0.9095,
     "胰腺 CellTypist 合并 precision（= F60 的未舍入值；与 F117 同一批供者）", "摘要/结果"),

    # ===== 正文期补充（2026-12-14 起，写 §Methods/§Results/§Discussion 时按需补）=====
    # 产物由 `code/a_text_support.py` 生成（只读既有表，不重跑任何分析），六项自检全过。
    ("F121", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "01ff5cf0"},
     "target_cells_median", 128, "肺：每个可行供者的作者成纤维细胞数中位（R0 的「每样本目标细胞数」）", "§Methods R0"),
    ("F122", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "31f657dc"},
     "target_cells_median", 87, "胰腺：目标细胞数中位（全语料最低——0.85 线在这里最没分辨力）", "§Methods R0"),
    ("F123", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "05a8c945"},
     "target_cells_median", 250, "结肠：目标细胞数中位", "§Methods R0"),
    ("F124", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "31f657dc"},
     "n_donors_skipped", 8, "胰腺 8 个供者因作者纤维 < 20 被排除（20 个样本中 12 个可用）", "§Methods"),
    ("F125", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "05a8c945"},
     "n_donors_skipped", 303, "结肠 303 个样本因作者纤维 < 20 被排除（588 中 285 可用）", "§Methods"),
    ("F126", "coupling/reporting_standard/mechanism.csv",
     {"metric": "identity_max_abs_residual"}, "value", 9.4e-07,
     "恒等式 p̃ = w·p_tp + (1−w)·q 在 1459 个供者×规则组合上的最大复算残差", "§Discussion"),
    ("F127", "coupling/reporting_standard/mechanism.csv", {"metric": "colon_phi_min"},
     "value", 5.14, "结肠 q 的超散系数下界（真离散，不是抽样噪声）", "§Discussion"),
    ("F128", "coupling/reporting_standard/mechanism.csv", {"metric": "colon_phi_max"},
     "value", 30.03, "结肠 q 的超散系数上界", "§Discussion"),
    ("F129", "coupling/reporting_standard/mechanism.csv",
     {"metric": "colon_shuffle_margin_min"}, "value", 0.0227,
     "结肠 5/5 条规则实测 rho 高于置换 97.5% 上界，超出量的最小边际", "§Discussion"),
    ("F130", "coupling/reporting_standard/mechanism.csv",
     {"metric": "lung_ruleA_rho_if_q_const"}, "value", 0.4857,
     "肺 ruleA：把 q 冻结到合并值后 rho（实测 0.468 → 仍救不回）", "§Discussion"),
    ("F131", "coupling/reporting_standard/mechanism.csv",
     {"metric": "lung_ruleA_rho_if_k_const"}, "value", 0.9286,
     "肺 ruleA：把 k 冻结到合并值后 rho（→ 0.929，秩基本恢复）", "§Discussion"),
    ("F132", "a6/cross_unit_spearman.csv",
     {"scope": "分规则：ruleC（6 数据集）", "metric": "rho 原值 vs P"}, "spearman", 0.6,
     "分规则 ruleC：分规则后符号/量级都不稳（−0.43 / +0.60 / +0.66）", "§Results"),
    ("F133", "a7/a7_summary.csv", {"dataset": "31f657dc"}, "precision_gap_c_minus_b", 0.6477,
     "胰腺：CellTypist 减 ruleA 的 precision 差（三个数据集里最大）", "§Results"),
    # §2.1 的「同器官内反向」组合与 §2.2 的 precision/recall 分列——都是既有表的字段，只是摘要期没引用
    ("F134", "a6/rho_endpoint_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "rho", 0.7566, "胰腺 COL1A1 的 rho（ratio 0.603 的漏检单元）", "§Results 2.2"),
    ("F135", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "precision_pooled", 0.5113, "胰腺 COL1A1 的合并 precision（与肺 0.209 对照）", "§Results 2.2"),
    ("F136", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "recall_pooled", 0.3085, "胰腺 COL1A1 的合并 recall（漏检侧受损）", "§Results 2.2"),
    ("F137", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "precision_pooled", 0.2094, "肺 COL1A1 的合并 precision（过判侧受损）", "§Results 2.2"),
    ("F138", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "recall_pooled", 0.8814, "肺 COL1A1 的合并 recall（recall 反而完好）", "§Results 2.2"),
    ("F139", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "called", 1322, "胰腺 COL1A1 的判出细胞数（对照作者 2191）", "§Results 2.2"),
    ("F140", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "author", 2191, "胰腺 COL1A1 的作者参考细胞数", "§Results 2.2"),
    ("F141", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "called", 11640, "肺 COL1A1 的判出细胞数（对照作者 2765）", "§Results 2.2"),
    ("F142", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "author", 2765, "肺 COL1A1 的作者参考细胞数", "§Results 2.2"),
    ("F143", "a6/rho_endpoint_plus.csv", {"dataset": "01ff5cf0", "rule": "markerPDGFRA"},
     "rho", 0.8571, "肺 PDGFRA 的 rho（与结肠 0.879 同量级、precision 亦同，见报告标准 §2 对冲反例）", "§Results"),
    # §2.3 的「实测值 vs 零错判中位」需要逐单元的差额与百分比位置——原表只有 floor_med，
    # 差额由 a_report_corrections 落在 ceil_med 表里（rho_minus_ceil / halfwidth / position）
    ("F144", "coupling/reporting_standard/floor_gate_correct.csv",
     {"dataset": "05a8c945", "rule": "ruleA"}, "rho_minus_ceil", 0.0151,
     "结肠 ruleA：实测 rho 减零错判中位（全文唯一为正的单元）", "§Results 2.3"),
    ("F145", "dilution/real_points.csv", {"cohort": "GSE198732"}, "recall_median", 0.735,
     "198732 逐样本 recall 中位（正文「召回 0.735」；合并口径是 0.645，两个不可混）", "§Results 2.3"),
    # 肺基线单元的 rho：与 F41 同值、不同规则标签。**两条编号指向同一个数是有意的**——
    # 正文把它作为「ruleA」出现在 §2.1/§2.3，也作为「阈值下方那一个」出现在 §2.3 末。
    # 单一编号会让读者以为出现了两次不同的数。
    ("F146", "a6/rho_endpoint_plus.csv", {"dataset": "31f657dc", "rule": "ruleA"},
     "rho", 0.8462, "胰腺 ruleA 的 rho（F43 是 ruleB；两规则在此器官 rho 与 precision 同向反序）", "§Results 2.1"),
    # 哨兵两条由界推出（1/0.75 与 0.75 加余量），没有对应产物字段，故在这里显式登记为「定义值」。
    # 登记的意义：正文一旦写这两个数，就必须指向一条断言，否则改阈值时会漏改正文。
    ("F147", "coupling/reporting_standard/mechanism.csv", {"metric": "sentinel_upper"},
     "value", 1.3, "R1 的哨兵上界（= 1/0.75 的保守取整）；产物行由 a_text_support.py 写出", "§Discussion 3.3"),
    ("F148", "coupling/reporting_standard/mechanism.csv", {"metric": "sentinel_lower"},
     "value", 0.85, "R1 的哨兵下界（0.75 加 10 个点余量）；产物行由 a_text_support.py 写出", "§Discussion 3.3"),
    ("F149", "coupling/reporting_standard/mechanism.csv", {"metric": "colon_shuffle_margin_max_abs"},
     "value", 0.0474, "结肠置换检验超出量的最大边际（正值；F129 是最小边际）", "§Results 2.4"),
    # 图 5（A5 热图）图注引用的另两个字段：肺 COL1A1 的 rho、胰腺 PDGFRA 的 precision。
    # 这两格是「rho 与 precision 方向颠倒」的三处黑框之二，图注必须自带编号。
    ("F150", "a6/rho_endpoint_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "rho", 0.0393, "肺 COL1A1 的 rho（图 5 黑框之一：rho 极低而 precision 不低）", "Fig.5"),
    ("F151", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerPDGFRA"},
     "precision_pooled", 0.7493, "胰腺 PDGFRA 的合并 precision（图 5 黑框之三：rho 负而 precision 高）", "Fig.5"),
    # ===== 图 1（A1 问题图）所需：误差构成 + 逐样本汇总（2026-12-14）=====
    # 这两组数此前只在 PAPER_A_REPORT 里手写过（99.0% / 12.4% / 0.568），从未进断言表。
    ("F152", "coupling/reporting_standard/error_composition.csv", {"cohort": "GSE176078"},
     "fp_share", 0.9897, "176078：错误里假阳占比（图 1a「99% false positives」）", "Fig.1a"),
    ("F153", "coupling/reporting_standard/error_composition.csv", {"cohort": "GSE198732"},
     "fn_share", 0.8758, "198732：错误里漏检占比（图 1a「88% missed cells」）", "Fig.1a"),
    ("F154", "coupling/reporting_standard/sample_precision_summary.csv",
     {"metric": "precision_median"}, "value", 0.5682,
     "176078 逐样本精度中位（图 1b）", "Fig.1b"),
    ("F155", "coupling/reporting_standard/sample_precision_summary.csv",
     {"metric": "n_below_0.6"}, "value", 16,
     "176078 中精度 <0.6 的例数（图 1b「16 of 26」）", "Fig.1b"),
    ("F156", "coupling/reporting_standard/sample_precision_summary.csv",
     {"metric": "precision_median_without_worst"}, "value", 0.5814,
     "剔除最极端一例后的中位（图 1b「moves only to 0.581」）", "Fig.1b"),
    ("F157", "coupling/reporting_standard/sample_precision_summary.csv",
     {"metric": "worst_called"}, "value", 924,
     "最极端一例判出细胞数（配 worst_reference 12 一起写）", "Fig.1b"),
    ("F158", "coupling/reporting_standard/sample_precision_summary.csv",
     {"metric": "worst_reference"}, "value", 12,
     "最极端一例的作者参考细胞数（= 真阳，不是作者 CAF 总数）", "Fig.1b"),
    # 图 5 图注的四象限计数（此前只有文字，没有产物）
    ("F159", "coupling/reporting_standard/quadrants.csv", {"cell": "pass_pass"},
     "n_units", 15, "rho 过线且 precision 达标：15 个单元", "Fig.5a"),
    ("F160", "coupling/reporting_standard/quadrants.csv", {"cell": "pass_fail"},
     "n_units", 5, "**rho 过线但 precision 不达标**：5 个单元（假通过）", "Fig.5a"),
    ("F161", "coupling/reporting_standard/quadrants.csv", {"cell": "fail_pass"},
     "n_units", 6, "rho 未过线但 precision 达标：6 个单元（反向）", "Fig.5a"),
    ("F162", "coupling/reporting_standard/quadrants.csv", {"cell": "fail_fail"},
     "n_units", 4, "两边都不达标：4 个单元", "Fig.5a"),
    # 图 2 图注（A2）：第三个乳腺队列的队列级点，此前只有合并口径（F51）
    ("F163", "dilution/A2_points.csv", {"cohort": "CZI/ARTEMIS"},
     "precision_median", 0.748, "CZI/ARTEMIS 逐供者 precision 中位（图 2a 标注「P 0.75」；合并口径见 F51）", "Fig.2a"),
    ("F164", "dilution/A2_points.csv", {"cohort": "CZI/ARTEMIS"},
     "ratio_median", 1.332, "CZI/ARTEMIS 逐供者调用比中位（过判侧）", "Fig.2a"),
    # 状态偏差的条件：漏检结构在 |beta|<=ln(1/mu_bar) 内偏差为 0（§2.5 那句限定）
    ("F165", "coupling/reporting_standard/parity_bound.csv",
     {"metric": "parity_bound_beta"}, "value", 0.3629,
     "状态偏差为 0 的耦合区间 |beta| <= ln(1/mu_bar)（正文写 0.36）", "§2.5"),
    ("F166", "coupling/reporting_standard/parity_bound.csv",
     {"metric": "parity_mu_bar"}, "value", 0.6956,
     "GSE198732 合并产额 mu_bar（F165 的底数）", "§2.5"),
    # Table 1（队列表）中此前未冻结的三个目标细胞数中位
    ("F167", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "GSE198732"},
     "target_cells_median", 325.5,
     "GSE198732 每供者目标细胞中位（Table 1；正文写 326）", "Table 1"),
    ("F168", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "CZI_TNBC101"},
     "target_cells_median", 222, "CZI_TNBC101 每供者目标细胞中位（Table 1）", "Table 1"),
    ("F169", "coupling/reporting_standard/corpus_cohort.csv", {"dataset": "GSE176078"},
     "target_cells_median", 185, "GSE176078 每供者目标细胞中位（Table 1）", "Table 1"),
    # 26 测序样本全样本口径（不进 rho 的 3 例也计入）：Fig.1b / Fig.2b 的逐样本口径敏感性
    ("F170", "dilution/n_sensitivity.csv",
     {"subset": "n=26  全部样本（含作者 CAF<20 的 3 例）"},
     "rho_endpoint", 0.867,
     "GSE176078 全部 26 个测序样本的 rho（与主口径 n=23 的 F01 对照）", "§2.3 / Fig.2b"),
    ("F171", "dilution/n_sensitivity.csv",
     {"subset": "n=26  全部样本（含作者 CAF<20 的 3 例）"},
     "precision_pooled", 0.573,
     "GSE176078 全部 26 个测序样本的合并 precision（与主口径 F47 对照）", "§2.3 / Fig.2b"),

    # ===== §6 C2 承重：跨单元秩相关（★ 2026-12-14 更正过一次符号，见变更记录）=====
    ("F70", "a6/cross_unit_spearman.csv",
     {"scope": "30 单元（6 数据集 × 5 规则）", "metric": "rho 归一化超出量 vs P"},
     "spearman", 0.056, "30 单元：归一化后 rho 与 P 的秩相关", "§6 / C2"),
    ("F71", "a6/cross_unit_spearman.csv",
     {"scope": "30 单元（6 数据集 × 5 规则）", "metric": "rho 原值 vs P"},
     "spearman", 0.200, "30 单元：未归一化（被 n 混淆，只作对照）", "§6"),
    ("F72", "a6/cross_unit_spearman.csv",
     {"scope": "15 单元（原 3 组织）", "metric": "rho 归一化超出量 vs P"},
     "spearman", 0.061, "15 单元：归一化后（★ 旧稿误写为 −0.061）", "§6 / C2"),
    ("F73", "a6/cross_unit_spearman.csv",
     {"scope": "15 单元（原 3 组织）", "metric": "rho 原值 vs P"},
     "spearman", 0.375, "15 单元：未归一化（被 n 混淆）", "§6"),
    ("F74", "a6/cross_unit_spearman.csv", {"scope": "分规则：ruleB（6 数据集）"},
     "spearman", -0.429, "分规则 ruleB：**唯一负值**，支撑「方向不稳」", "§6"),
    ("F75", "a6/cross_unit_spearman.csv", {"scope": "分规则：markerPDGFRA（6 数据集）"},
     "spearman", 0.657, "分规则 PDGFRA：正侧最大值，与 ruleB 组成 −0.43~+0.66", "§6"),

    # ===== 摘要专用（2026-12-14 加，写摘要时缺这几条）=====
    ("F81", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "01ff5cf0", "rule": "ruleA"}, "floor_med", 0.882,
     "肺 ruleA 的抽样地板中位（n=15）", "摘要/§1"),
    ("F82", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "05a8c945", "rule": "ruleA"}, "floor_med", 0.968,
     "结肠 ruleA 的地板中位（n=285，收窄）", "摘要/§1"),
    ("F83", "coupling/reporting_standard/rho_floor_observed_p.csv",
     {"dataset": "01ff5cf0", "rule": "ruleA"}, "halfwidth", 0.114,
     "肺 ruleA 地板半宽", "§6"),
    ("F84", "a6/summary_pooled_plus.csv", {"dataset": "01ff5cf0", "rule": "markerCOL1A1"},
     "ratio_pooled", 4.210, "同一阈值 COL1A1>=1 在肺的 ratio（过判 4.2 倍）", "摘要/§2"),
    ("F85", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "markerCOL1A1"},
     "ratio_pooled", 0.603, "同一阈值在胰腺的 ratio（漏检 0.60）", "摘要/§2"),
    ("F86", "a6/summary_pooled_plus.csv", {"dataset": "05a8c945", "rule": "markerCOL1A1"},
     "ratio_pooled", 1.038, "同一阈值在结肠的 ratio（几乎无偏）", "摘要/§2"),
    # 2026-12-14 补：摘要写了「pooled precision 0.270 到 0.928」，0.270 此前未冻结。
    # 未冻结也能过闸门，是因为它的 120 字符内有相邻的 [F01] 借了过去（见检查器已知缺口 ①）。
    # 编号用 F99（F89 已被 ep_true_lfc 占用，R3b 不许复用）。
    ("F99", "a6/summary_pooled_plus.csv", {"dataset": "31f657dc", "rule": "ruleA"},
     "precision_pooled", 0.2701, "胰腺 ruleA 合并 precision（摘要区间下限，写 0.270）", "摘要/§2"),

    # ===== 方向性失效（摘要「定向失效」那句）=====
    # 正文用**倍数**，源表 `empirical_coupling.csv` 存的是 **lfc（log2）**。
    # 2026-12-14 更正：上一版断言指向 `lfc_as_fold.csv` 中间表，而那张表是对话里现算的、
    # 没有生成脚本，且底数误用 exp（应为 2**）——176078 区室丰度被虚报成 7.31×（实为 3.97×）。
    # 现在：① 中间表由 `code/a_coupling_fold.py` 生成并自检；② 断言**直接指向源表 lfc**，
    # 中间表只作换算留痕（`--verify` 仍会比对它的 md5，改一个字就报错）。
    # 期望值 = 源表 lfc 原值（log2）。正文写倍数时靠下方 `CONVERTED` 声明换算，
    # 检查器会同时核对「lfc 原值」与「2^lfc 的倍数」两种写法，不必二选一。
    ("F87", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "comp_true_lfc", 1.989,
     "176078 区室丰度 真实 log2FC（2^ = 3.97×）", "摘要/§3"),
    ("F88", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "comp_obs_lfc", 1.534,
     "176078 区室丰度 报出 log2FC（2^ = 2.90×）", "摘要/§3"),
    ("F89", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "ep_true_lfc", 0.098,
     "176078 状态终点 真实 log2FC（2^ = 1.07×）", "摘要/§3"),
    ("F90", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "ep_obs_lfc", 0.601,
     "176078 状态终点 报出 log2FC（2^ = 1.52×，被放大）", "摘要/§3"),

    # ===== 换算口径的交叉核对（2026-12-14 补）=====
    # 源表本来就有的倍数（comp_inflate = np.exp2(comp_bias)）。
    # 若有人把换算底数改回 exp，F87–F90 看不出来，但 F95 会立刻与 F88/F87 的倍数比脱节。
    ("F95", "coupling/empirical_coupling.csv", {"cohort": "GSE176078"}, "comp_inflate", 0.730,
     "176078 丰度压缩倍数 = 2^comp_bias；须等于 F88/F87 的倍数比（2.897/3.969 = 0.730）",
     "摘要/§3 交叉核对"),
    ("F96", "coupling/empirical_coupling.csv", {"cohort": "GSE198732"}, "comp_inflate", 0.612,
     "198732 丰度压缩倍数（同口径对照）", "§3 表"),
    # 比值：取两个**出栏值**相除（不是 lfc 差），分别对应 F87/F89 与 F88/F90
    ("F93", "coupling/lfc_as_fold.csv", {"cohort": "GSE176078"}, "ratio_true", 3.709,
     "176078 真实 comp/ep 比 = 3.969113/1.070035（由 a_coupling_fold.py 换算并自检）", "摘要/§3"),
    ("F94", "coupling/lfc_as_fold.csv", {"cohort": "GSE176078"}, "ratio_obs", 1.910,
     "176078 报出 comp/ep 比 = 2.896575/1.516718（被削到 1.91）", "摘要/§3"),
    ("F97", "coupling/lfc_as_fold.csv", {"cohort": "GSE198732"}, "ratio_true", 2.816,
     "198732 真实 comp/ep 比", "§3 表"),
    ("F98", "coupling/lfc_as_fold.csv", {"cohort": "GSE198732"}, "ratio_obs", 1.316,
     "198732 报出 comp/ep 比（被削到 1.32）", "§3 表"),

    # ===== §7 关键结构量 =====
    ("F80", "dilution/n_sensitivity.csv", {"subset": "n=23  作者 CAF ≥20（主口径）"},
     "rho_endpoint", 0.935, "176078 主口径 n=23 的 rho（供『n 敏感性』表）", "§1 注"),
]


def rd(rel):
    p = RES / rel
    if not p.exists():
        return None
    with open(p, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def pick(rows, sel):
    out = []
    for r in rows:
        ok = True
        for k, v in sel.items():
            cur = r.get(k)
            if cur is None:
                ok = False
                break
            try:
                if abs(float(cur) - float(v)) > 1e-9:
                    ok = False
                    break
            except (TypeError, ValueError):
                if str(cur) != str(v):
                    ok = False
                    break
        if ok:
            out.append(r)
    return out


def fnum(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


# 已声明的「暂不覆盖」区间（AGENTS.md 要求：这些是待办，不是免责）。
# 一旦要把某类数字写进正文，先在这里删除对应条目并补断言——删条目这个动作本身会出现在 diff 里。
PENDING = {
    "95%CI 端点": "dilution_curves.csv 的 *_lo/*_hi",
    "逐供者分位数": "summary_medians_plus.csv 的 P_min/P_max",
    "A-4 状态终点偏差": "coupling_curves.csv 的 ep_bias",
    "A-6 FP 构成": "summary_pooled_plus.csv 的 fp_share",
    "假通过率": "null_fpr.csv 的 rho_pass",
    "地板表归一化值": "rho_floor_observed_p.csv 的 rho_minus_floor_med",
}


def audit():
    results, fails = [], []
    # 先查分段（AGENTS.md R3b）：编号越界或重复直接算失败
    for msg in audit_bands({a[0] for a in A}):
        fails.append(("BAND", msg))
    for aid, rel, sel, field, want, desc, where in A:
        rows = rd(rel)
        if rows is None:
            fails.append((aid, f"缺文件 {rel}"))
            continue
        hit = pick(rows, sel)
        if not hit:
            fails.append((aid, f"{rel} 里找不到行 {sel}"))
            continue
        got = fnum(hit[0].get(field))
        if got is None:
            fails.append((aid, f"{rel} 字段 {field} 缺失或非有限值"))
            continue
        ok = abs(got - float(want)) <= TOL
        results.append({"id": aid, "file": rel, "sel": sel, "field": field,
                        "want": want, "got": got, "ok": ok, "desc": desc, "where": where})
        if not ok:
            fails.append((aid, f"期望 {want} 实得 {got:.6f}（差 {got - float(want):+.6f}）"))
    return results, fails


def md5_tree():
    out = {}
    for p in sorted(RES.rglob("*")):
        if p.is_file():
            out[str(p.relative_to(ROOT)).replace(os.sep, "/")] = \
                hashlib.md5(p.read_bytes()).hexdigest()
    for extra in ("figures", "code"):
        d = ROOT / extra
        if d.exists():
            for p in sorted(d.rglob("*")):
                if p.is_file() and p.suffix.lower() in (".py", ".png", ".pdf", ".md"):
                    out[str(p.relative_to(ROOT)).replace(os.sep, "/")] = \
                        hashlib.md5(p.read_bytes()).hexdigest()
    return out


def write_md(results, fails, manifest):
    ok_n = sum(1 for r in results if r["ok"])
    L = [
        "# FREEZE　数字冻结清单\n\n",
        "> 冻结时间：%s　|　断言总数：**%d**　|　通过：**%d**　|　失败：**%d**\n"
        % (time.strftime("%Y-%m-%d %H:%M"), len(results) + len(fails), ok_n, len(fails)),
        "> 校验工具：`python code/freeze.py --verify`（失败即非零退出）\n\n"
        "## 纪律（先读这三条）\n\n"
        "1. **正文只能引用带 `[Fn]` 编号的数字。** 没有编号的数字不许进正文；"
        "没进本表的数字，要么补一条断言，要么不进正文。\n"
        "2. **断言只增不删。** 要改数，先改产物、再改本表，并在 §变更记录写明日期与原因。\n"
        "3. **`--verify` 同时比对产物 md5。** 即使数值恰好没变，产物被改过也会报错——"
        "防止「改了算法但结果碰巧一样」被当成没改。\n\n"
        "---\n\n## 断言表\n\n",
        "| 编号 | 数字 | 产物 · 字段 | 正文出处 | 说明 | 状态 |\n",
        "|---|---|---|---|---|---|\n",
    ]
    def fmt(v, want):
        """按正文实际精度显示：期望值是 3 位小数的就用 3 位，避免 1 与 1.000 之争。"""
        d = len(str(want).split(".")[1]) if "." in str(want) else 0
        return f"{v:.{max(d, 2)}f}"

    for r in results:
        sel = "、".join(f"{k}={v}" for k, v in r["sel"].items())
        # 单元格内不能有换行，否则 Markdown 表格会断
        L.append("| **%s** | %s | `%s`<br>%s · `%s` | %s | %s | %s |\n"
                 % (r["id"], fmt(r["got"], r["want"]), r["file"], sel, r["field"],
                    r["where"], r["desc"], "✅" if r["ok"] else "❌"))
    for aid, msg in fails:
        L.append("| **%s** | — | — | — | %s | ❌ |\n" % (aid, msg))

    L.append("\n---\n\n## 产物清单（md5，共 %d 个文件）\n\n" % len(manifest))
    L.append("完整清单见 `freeze_manifest.json`。以下是 results/ 下的关键表：\n\n")
    L.append("| 文件 | md5 前 12 位 |\n|---|---|\n")
    for k, v in manifest.items():
        if k.startswith("results/"):
            L.append("| `%s` | `%s` |\n" % (k, v[:12]))

    L.append("\n---\n\n## 变更记录\n\n")
    L.append("| 日期 | 变更 | 原因 |\n|---|---|---|\n")
    L.append("| 2026-12-14 | 新增 **F163 / F164**（图 2 图注：CZI/ARTEMIS 的 precision 中位 0.748、调用比中位 1.332，产物 `dilution/A2_points.csv`）；摘要改 v4（Genome Biology 结构） | "
             "补写图 2–4 图注时，图 2a 上标注的第三个队列数值只有合并口径的断言（F51），按 R2「先加断言再引用」补齐。**受影响文档**：`figures/A2_caption.md` |\n")
    L.append("| 2026-12-14 | 首次冻结（%d 条断言） | 分析侧 blocking 清零（序 1–2、乳腺并表、CellTypist 对照全部完成），"
             "进入写作/出图期，需固定数字防止再动 |\n" % len(results))
    L.append("| 2026-12-14 | **改摘要「定向失效」句** + 修 5 个检查器 bug（详见下条） | "
             "原句是抽象断言无数字。查产物发现 `empirical_coupling.csv` 的 "
             "`comp_*_lfc`/`ep_*_lfc` 一直没用上：真实 7.31× 报成 4.64×、真实 1.10× 放大到 1.82×、"
             "比值 6.63 塌到 2.54。新增 `results/coupling/lfc_as_fold.csv`（exp 换算，可比对），"
             "断言 F87–F94 指向倍数而非 lfc。**不需要新数据，是原先没查** |\n")
    L.append("| 2026-12-14 | **更正「定向失效」倍数的换算底数**（F87–F90 重算，F95–F98 补） | "
             "上一版把 `pooled_lfc` 当成自然对数、用 `exp(lfc)` 换算倍数，实际函数体是 "
             "`np.log2`——176078 区室丰度被虚报为 7.31×（实 **3.97×**）。三条独立证据："
             "①函数体 `np.log2`；②恒等式 `log2FC_obs−log2FC_true = 2β̂/ln2` 精确成立"
             "（−0.45447 = −0.45447）；③同表 `comp_inflate = np.exp2(comp_bias)`。"
             "**新值（真实性→报出值）**：176078 区室 3.97→2.90×、状态终点 1.07→1.52×、"
             "比值 3.71→1.91×；198732 区室 2.87→1.76×、状态终点 1.02→1.34×、比值 2.82→1.32×。"
             "**结构性修正**：①新写 `code/a_coupling_fold.py`（上一版该表无生成脚本，"
             "等于一个无法复算的数）；②F87–F90 改为**直接指向 `empirical_coupling.csv` 的 lfc 字段**，"
             "中间表降为换算留痕；③补 F95/F96（`comp_inflate`）作换算口径的交叉核对；"
             "④F93/F94/F97/F98 钉比值（两个出栏值相除，不是 lfc 差）。"
             "**受影响文档**：摘要英文稿与中文对照（「定向失效」整句）、`lfc_as_fold.csv`。"
             "另：`ep` 是 endpoint（域内 SFRP4⁺ 比例），旧稿译作「上皮差异」亦属错译 |\n")
    L.append("| 2026-12-14 | 检查器加**换算声明** `CONVERTED`（逐编号生效） | "
             "F87–F90 断言钉 log2FC、正文写倍数，R2a 会如实报「不符」。若把这开成"
             "「倍数一律放过」，就又给「底数用回 exp」开了后门——上一版正是这么错的。"
             "故只对登记过的编号接受 2^lfc，且必须字段名以 `_lfc` 结尾。"
             "**踩到一次**：首版按「组」加换算值，`[F87–F92]` 里 2^1.534=2.90 与正文 2.54 "
             "凑巧相邻，把真错放过了；已改为逐编号。回归：正确的 3.97/2.90/1.07/1.52 放行，"
             "旧 exp 值 7.31/4.64 被拦 |\n")
    L.append("| 2026-12-14 | 检查器**距离规则改为「紧邻」**，删除「覆盖比例」 | "
             "旧规则是「120 字符内有**任意**编号」，未冻结的 0.270 借相邻 `[F01]` 过关。"
             "现要求编号紧跟数字，间隔只允许标点/单位/空白且 ≤12 字符。"
             "回归：三类正确（单值紧跟、多值各自紧跟、倍数）放行；三类错误"
             "（远距离借编号、`0.468 and 0.270 [F41]` 二数一标、`0.468 to 0.983 [F41]`）全拦。"
             "**代价**：一个编号只能管它前面那一个数字，区间写法必须两头各标。"
             "摘要因此从 10 处增到 13 处——**新增的 3 处是旧规则漏掉的，不是新错误** |\n")
    L.append("| 2026-12-14 | **更正 A-7 全部 precision（F60/F61/F69，附 rho 不变）** | "
             "`a7_summarize.pooled_precision` 把 `p_tp_{域} × n_{域}` 当 TP，而 `p_tp` 的定义是"
             "「域内 **SFRP4⁺** 比例」（`pos[m & truth].mean()`），不是「域 ∩ 作者域」。"
             "真交集本来就在 `_jac()` 里算过、只是没落盘。**新值**：肺 ruleA 0.336→**0.744**"
             "（2731/3673）、肺 CellTypist 0.377→**0.878**（2302/2621）；结肠 ruleA 0.139→**0.806**"
             "（165764/205633）、CellTypist 0.170→**0.965**；胰腺 ruleA 0.027→**0.262**"
             "（1708/6524）、CellTypist 0.032→**0.909**（1639/1802）。"
             "**修复**：`a7_celltypist.py` 落 `n_inter_ruleA`/`n_inter_celltypist`；"
             "`a7_summarize.pooled_precision` 改用交集列并**缺列即 SystemExit**（不再静默退回旧算法）。"
             "**连带影响**：①旧论断「CellTypist 与 ruleA 同量级、换实现修不好精度」**作废**——"
             "实际差 0.135/0.159/0.648，换实现确实把精度做上去了；②摘要那句"
             "「Swapping our gate for CellTypist does not repair precision (0.377 vs 0.336)」不能再用；"
             "③`a7_summarize.py` 末尾 `pA` 未定义（2026-12-13 删判据时漏改）导致的 NameError 一并修复。"
             "**rho 列未受影响**（不经过该函数），F62–F68 数值不变 |\n")
    L.append("| 2026-12-14 | 摘要 v2 收尾三项（补引用 / 写实组织构成 / 结论句改弱） | "
             "①**首句补 3 篇**：scGate（PMID 35258562，门控术语与做法来源）、popV（PMID 39567746，"
             "label transfer 现状）、RNA-content 审计框架（PMID 43122276，"
             "「注释是结构性混杂而非中性测量误差」几乎就是本文前提，不引会被指漏引同思潮）；"
             "三篇均取自 `A1_SCOPING_REPORT.md` 已核实条目。"
             "②**「4 tissues」改为写实**：「4 organs (lung, colon, pancreas, breast) and 3 tumour plus "
             "3 non-tumour samples」——原写法易被读成 4 器官各 1 队列，实际乳腺占 3 个（1 肿瘤 + 2 正常）。"
             "③**结论句由「governed by different moments」改为经验关系 + 失效条件**："
             "原句是机制断言，而支撑它的只有 15 单元的经验拟合；现改为「descriptive, not a mechanism」"
             "并以「斜率在器官间从 −1.59 到 −0.15」作证伪条件。"
             "**顺带更正一处我自己的误记**：该拟合是 **15 单元（3 器官 × 5 规则）**，"
             "此前在摘要自检里写成「n=3 队列」是错的。"
             "新增 F104（R²=0.8065）、F105（肺斜率 −1.5881）、F106（结肠斜率 −0.1451），"
             "产物 `results/coupling/reporting_standard/rho_sd_fit.csv`（本次新建，含分器官斜率）| \n")
    L.append("| 2026-12-14 | 检查器加 **DOI 豁免** | 参考文献里的 `10.1093/…` 被当成统计数字，"
             "三篇引用各报一处假错。DOI 不是统计量，按格式整段剥离 |\n")
    L.append("| 2026-12-14 | **摘要 v2**（+8 条断言 F100–F103 与 F69/F99；新增分段 F100–F199） | "
             "相对 v1 改了九处：①倍数底数（7.31→**3.97** 等）；②`epithelial`→**endpoint**；"
             "③CellTypist 句由「does not repair precision (0.377 vs 0.336)」改为"
             "「raises precision without repairing this (0.878 vs 0.744)」（a7 修正后）；"
             "④「analytically」→「by resampling」（实为蒙特卡洛）；"
             "⑤小样本断言改为引地板与半宽（旧句「neither falsifiable nor informative」被肺 rho 0.468 反驳）；"
             "⑥precision 统一用 pooled 口径（旧稿混用 median）；⑦96.7% 补条件；"
             "⑧宽区间编号改逐个；⑨期刊由 BIB 改为 Biology Methods and Protocols。"
             "新增断言：F99（胰腺 ruleA precision 0.270）、F100/F101（胰腺地板 0.804/半宽 0.279）、"
             "F102（结肠半宽 0.011）、F103（30 单元 rho vs precision 的 Pearson 0.2372，"
             "产物 `results/a6/rho_precision_pearson.csv` 本次新建）| \n")
    L.append("| 2026-12-14 | **检查器归属规则定稿**（紧邻 + 三个必要例外） | "
             "核心：编号必须紧跟它自己的数字，中间只允许标点/空白 + 词形后缀（-fold/倍/%）"
             "+ 至多 2 个纯字母词。三个例外各有实测理由："
             "①**CI 组**——`96.7% [F26] of runs (95% CI 94.0-98.2%) [F27] [F28]` 里 F28 前面没有数字，"
             "接受同串编号的值；②**元信息区**——`## 写作自检` 之后（变更记录、未解决清单）不参与判定，"
             "否则「v1→v2」对照表里的旧数字会被当正文；③**阈值作定语**——"
             "「the 0.85 cut-off」与「rho≥0.85」同类，只是语序不同。"
             "同时把数值检查的 ±60 字符窗口改为「本编号之前、中间无其它编号的最近数字」，"
             "修掉 `[F86]` 拿 F85 的 0.603 比对报假错。"
             "回归：5 类正确全放行（含中文倍数、CI 三元组、log2→倍数换算），"
             "4 类错误全拦（远距借号、二数一标、中文二数一标、编号对调）| \n")
    L.append("| 2026-12-14 | 补 **F99**（胰腺 ruleA 合并 precision 0.270） | "
             "摘要写「pooled precision 0.270 到 0.928」，下限一直未冻结。它此前能过闸门，"
             "是因为 120 字符内有相邻的 `[F01]` 借了过去——这正是检查器已知缺口 ①。"
             "按 R3d「只进 markdown 不进断言表的数字视为未冻结」补断言 |\n")
    L.append("| 2026-12-14 | 摘要压到 298 词（BIB 上限 250–300） | 加「定向失效」数字后涨到 325 词，"
             "删掉冗余从句与重复限定语 |\n")
    L.append("| 2026-12-14 | **摘要 v3：撤回 3 处无据/错称句，补 3 处缺失定义**（+7 条断言 F107–F113，"
             "新增产物 2 张） | 第六轮审核回溯源表后发现："
             "①**「96.7%」描述不符**——载荷分支是「按真实丰度配对、对内随机分组」的**单门控**模拟，"
             "没有「用不同规则排序供者」这一步；`p<0.05` 是**丰度组间 Mann–Whitney** 的 p，"
             "不是 rho 的 p；且该值只在 GSE198732、β=−0.35 成立（同队列 β=−0.2 为 0.3%，"
             "176078 同 β 为 0%），实测 β̂=−0.246 落在两点之间**未跑**。"
             "改为「即便门控零错判，rho 仍≥0.85 的比例」并写明是模拟、哪个结构。"
             "②**「floor」是误称**——`floor_med` 是 k=0（零错判门控）的 rho **中位**，"
             "表内本有 9 个单元位于其下；改称 `ceil_med` 并新建 `floor_gate_correct.csv`"
             "（原名产物按 R7 不动）。摘要改用更强的表述：**胰腺 n=12 时零错判门控的 rho 中位只有 0.804**，"
             "正确门控反而多半不通过——这比「不可证伪」更硬。"
             "③**a5/a7 同单元两套数**（肺 ruleA rho 0.468 vs 0.600，precision 0.753 vs 0.744）"
             "源于供者纳入不同（主矩阵要求作者成纤维细胞 ≥20，对照只要求 ≥300 细胞）；"
             "摘要补 F111–F113 写明 n。"
             "④**CellTypist 例改选胰腺**——肺两种实现 rho 均 <0.85（0.804/0.600），说明不了「假通过」；"
             "胰腺 precision 0.262→0.909 而 rho 0.885→0.938 均过线，才是干净例子。"
             "⑤**撤回「precision tracks its mean」**——15 单元复算 P~mean_d 仅 R²=0.204（t=1.83，不显著），"
             "P~sd_p 反而 0.354；R²=0.81 只属于 rho 那条。新产物 `precision_moments.csv` 留证，"
             "断言 F107 钉拟合斜率、F108–F110 钉三器官零错判门控中位 |\n")
    L.append("| 2026-12-14 | 检查器四处修正（均为「误拦真写法」，非放水） + 新增回归测试 | "
             "①**词串边界**：原「至多 2 个纯字母词」是全局计数，`calls only 60% of the true domain "
             "in fetal pancreas [F85]` 因短语 7 个词被判「未紧邻」——规则与英文习惯冲突，"
             "只会逼出反英语写法。改为**连续词串 ≤40 字符**，词串内出现数字仍立即判违规"
             "（那才是本规则真要防的「一标多值」）。同时把循环边界 `MAX_GAP+24`（36）统一为 "
             "`MAX_RUN = MAX_GAP + MAX_WORDS_RUN`——原边界比规则本身更紧，自相矛盾。"
             "②**PVAL 误吞正文**：原先统计量前缀无左界（p/α/rho/r/P 后面跟比较符），"
             "`R2 = 0.81` 的 `r` 被当成统计量、把后面的 `2 = 0.81 … 0.67` 一起吞掉，"
             "导致「结论段数字无编号」。加负向后视 `(?<![A-Za-z])` 并把数值改为必须含小数点。"
             "③**全角负号**：中文稿用 U+2212 等三个 Unicode 负号，STAT 只认 ASCII 正负号，"
             "「−0.43」被切成 `0.43` 与断言 −0.4286 对不上。改为扫描前 1:1 映射（位置不变）。"
             "④**显示精度**：正文写「−1.59」、断言存 −1.5881，两位小数舍入上限 0.005 与旧容差 "
             "0.006 擦边；改为「按正文显示位数取整后相等的视为一致」。"
             "**回归**：新增 `code/test_writing_rules.py`（18 例：7 拦 / 11 放），"
             "每次改检查器必须跑，非零不许提交 |\n")
    L.append("| 2026-12-14 | 检查器修 5 处：①`expand_tag` 的 `int(hi[1:])` 把 \"92\" 切成 \"2\" → "
             "区间编号静默变空集；②同一 bug 在 `scan_file` 里还有一份**内联拷贝**（修一处漏一处），"
             "已收拢为单一函数；③百分比等价（96.7% ↔ 0.967）；④有序列表项单独成段 + 续行并入；"
             "⑤CRLF 统一。回归测试：6 类错误全拦、8 类正确全放行 |\n")
    L.append("| 2026-12-14 | 新增 **R2a 编号↔数值一致性检查**（`scan_file` 增加 "
             "`POS_ALL`/`expand_tag`/`TOL_MATCH`）与**模拟参数豁免**（`PARAM`），"
             "并限定规则一致性检查只扫 R3b 分段表 | 上一版只查「有没有编号」，"
             "把 0.582 标成 [F01] 也放行。加检查后**立刻抓到摘要自检段一处错标**"
             "（β=−0.35 误标 [F26]，F26 实为 0.967）。参数豁免覆盖 β=/k=/n= 这类"
             "「怎么设的」而非「测到什么」。边界复测：单值错标✅拦、区间内无该值✅拦、"
             "参数行✅放行 |\n")
    L.append("| 2026-12-14 | 检查器连修 4 个 bug + 加 2 条新约束 | 见下：① `TAG` 正则未被替换"
             "（replace 静默失败，区间编号 `[F26–F28]` 报假错）；② 修完又出双前缀 `FF02`；"
             "③ 段落级判定会放过「多数字共 1 编号」，加**覆盖比例**约束；"
             "④ 加**距离 ≤120 字符**约束（防数字在段首、编号在段尾）。"
             "边界用例已复测：覆盖不足✅拦、表格无编号✅拦、区间编号✅通过 |\n")
    L.append("| 2026-12-14 | 补 F81–F86（摘要所需：地板、阈值三器官摆幅） | 写摘要时发现这几个数"
             "不在断言表里，按 R2 先补断言再引用 |\n")
    L.append("| 2026-12-14 | 检查器改为**段落级**判定 + 阈值豁免 | "
             "逐行判定会因编辑器软换行误报（编号被折到下一行）；阈值型数值"
             "（rho≥0.85 / p<0.05）不是观测值，应豁免。实测三类错误仍全部拦住 |\n")
    L.append("| 2026-12-14 | 检查器加 R5 机制句扫描（`MECH`/`LIMIT_WORDS`） | "
             "AGENTS.md §2 要求机制句必须跟失效条件；机器只能查「有无限定语」，"
             "限定是否恰当仍需人工复核（AGENTS.md §7 已列为已知局限） |\n")
    L.append("| 2026-12-14 | 建立写作期闸门：`code/check_writing.py`（正文数字必须有 `[Fn]`）"
             "与 `code/gate.sh`（一条命令跑完两项检查） | 四次推翻中第 4 次是「数字与产物脱钩」，"
             "需机器断言而非人脑记忆。规则见 `WRITING_RULES.md` |\n")
    L.append("| 2026-12-14 | **更正一处符号**：15 单元 `Spearman(超出量, P)` 由 **−0.061 改为 +0.061**（p=0.83） | "
             "冻结时复算发现原值是 +0.0612，旧稿把符号抄反。该错误从 `A5_BATCH_REPORT` §4.4 传到 "
             "`A5_Q_ADDENDUM`、`A6_BREAST_MERGE`、`A_SUBMISSION_ASSESSMENT` 共 4 处，已全部更正。"
             "**连带影响**：原来写的「15 单元为负、30 单元变正 → 符号翻转」是假结论，"
             "真实情况是「两个口径都接近零且不显著」 |\n")

    L.append("\n## 本表**没有**覆盖的数字（正文引用前必须补断言）\n\n")
    L.append("> 共 **%d** 类未覆盖（见 `freeze.py` 的 `PENDING` 常量）。"
             "每次 `--audit` 都会重列，无法靠遗忘绕开。\n\n" % len(PENDING))
    L.append("| 类别 | 例子 | 处置 |\n|---|---|---|\n")
    L.append("| 模拟的 95%CI 端点 | `dilution_curves.csv` 的 `*_lo` / `*_hi` 列 | 引用区间时补断言 |\n")
    L.append("| 逐供者级统计 | `P_min`/`P_max`、分位数 | 引用范围时补断言 |\n")
    L.append("| A-4 的状态终点偏差 | `coupling_curves.csv` 的 `ep_bias` | 引用 §3 状态段时补断言 |\n")
    L.append("| A-6 的 FP 构成 | `summary_pooled_plus.csv` 的 `fp_share` | 引用失效方向时补断言 |\n")
    L.append("| 假通过率等二项比例 | `null_fpr.csv` 的 `rho_pass` | 引用时补断言 |\n")
    L.append("| 地板表 | `A5_BATCH_REPORT` §4.4 的归一化地板值 | 正文若引地板，需从 `rho_floor_*.csv` 补断言 |\n")
    L.append("\n> 这张表是**待补清单**，不是免责声明。正文每出现一个未编号的数字，要么补断言，"
             "要么不写。`--verify` 只能查已登记的，查不到没登记的。\n")
    L.append("\n## 冻结后允许改什么\n\n"
             "| 允许 | 不允许 |\n|---|---|\n"
             "| 图件排版、字体、配色、面板顺序 | 任何 `results/` 下的 csv 内容 |\n"
             "| 正文措辞（在 §三句必答的边界内） | 任何断言行的期望值 |\n"
             "| 新增断言（编号顺延） | 删除或注释掉已有断言 |\n"
             "| 补充 limitation | 悄悄把某条断言放宽容差 |\n")
    FREEZE_MD.write_text("".join(L), encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--audit", action="store_true")
    ap.add_argument("--verify", action="store_true")
    args = ap.parse_args()
    if not (args.audit or args.verify):
        ap.print_help()
        return 2

    results, fails = audit()

    if args.verify:
        # 1) md5 比对
        if not MANIFEST.exists():
            print("!! 缺 freeze_manifest.json，先跑 --audit")
            return 2
        old = json.loads(MANIFEST.read_text(encoding="utf-8"))["files"]
        cur = md5_tree()
        changed = [k for k in old if k in cur and old[k] != cur[k]]
        added = [k for k in cur if k not in old]
        removed = [k for k in old if k not in cur]
        # 新增的**脚本/文档**不算破坏冻结（写作期会不断加 check 工具）；
        # 新增的 **results 下的表**要报——它意味着有人跑了新的分析没登记。
        added_code = [k for k in added if not k.startswith("results/")]
        added_res = [k for k in added if k.startswith("results/")]
        print(f"[verify] 断言 {len(results)} 通过 / {len(fails)} 失败")
        for aid, msg in fails:
            print(f"  ❌ {aid}: {msg}")
        print(f"[verify] 产物 md5：变更 {len(changed)}、新增 {len(added)}"
              f"（其中 results/ 下 {len(added_res)}）、缺失 {len(removed)}")
        for k in added_res[:10]:
            print(f"  + {k}  ← 新增的结果表，若非本次有意重跑请在 FREEZE.md 变更记录登记")
        for k in changed[:10]:
            print(f"  ≠ {k}")
        for k in removed[:10]:
            print(f"  − {k}")
        bad = bool(fails) or bool(changed) or bool(removed) or bool(added_res)
        print("[verify]", "❌ 未通过（数字或产物已变动）" if bad else "✅ 全部一致，冻结有效")
        return 1 if bad else 0

    # --audit
    manifest = md5_tree()
    MANIFEST.write_text(json.dumps({
        "frozen_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "n_assertions": len(results) + len(fails),
        "n_pass": sum(1 for r in results if r["ok"]),
        "n_fail": len(fails),
        "files": manifest,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    write_md(results, fails, manifest)
    print(f"[audit] 断言 {len(results)} 通过 / {len(fails)} 失败；产物 {len(manifest)} 个已记录 md5")
    for aid, msg in fails:
        print(f"  ❌ {aid}: {msg}")
    print(f"[audit] 写出 {FREEZE_MD.name}、{MANIFEST.name}")
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
