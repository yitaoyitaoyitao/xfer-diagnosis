#!/usr/bin/env python
"""
正文所需、但摘要期未冻结的派生量（2026-12-14 起，进正文时逐节补）。

为什么单独一个脚本
------------------
`FREEZE.md` 的断言必须指向**产物字段**。正文要写的一些量是「产物字段的简单组合」
（计数相加、比值、秩相关），既不该手算进 markdown（违反 R1），也不该为了它去改既有产物
（违反 R7「不改产物，只加断言」）。所以：**只用现有产物算，落成新表，再加断言**。

本脚本只做四件事：
  1. corpus_cohort.csv —— 六数据集的供者数、目标细胞中位/范围、细胞总数（正文 §Methods R0）
  2. mechanism.csv     —— 恒等式残差、q 超散、置换检验、逐步加约束的 rho（正文 §Discussion）
  3. discrepancy.csv   —— a5（主矩阵，作者纤维≥20）与 a7（CellTypist 对照，≥300 细胞）的供者口径差
  4. 逐项自检，任一不过即非零退出

⚠ 不做的事：不重跑门控、不重算 rho、不改 `results/` 下任何既有表。
所有输入表只读，输出前缀统一 `reporting_standard/`。

用法：python code/a_text_support.py
"""

import csv
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"
OUT = RES / "coupling" / "reporting_standard"


def read(p):
    with open(RES / p, encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh))


def write(name, rows):
    with open(OUT / name, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)


def f(x):
    return float(x)


# ---------------------------------------------------------------- 1 语料
LABEL = {
    "01ff5cf0": ("lung", "adjacent normal (tumour-adjacent lung)", "CELLxGENE"),
    "05a8c945": ("colon", "tumour (primary colorectal cancer)", "CELLxGENE"),
    "31f657dc": ("pancreas", "fetal normal", "CELLxGENE"),
    "CZI_TNBC101": ("breast", "tumour (TNBC)", "CELLxGENE"),
    "GSE176078": ("breast", "tumour", "GEO"),
    "GSE198732": ("breast", "normal (reduction mammoplasty)", "GEO"),
}


def corpus():
    rows = read("a6/gate_per_donor_all_plus.csv")
    by = defaultdict(list)
    cells = defaultdict(int)
    skipped = defaultdict(int)
    for r in rows:
        cells[r["dataset"]] += int(float(r["n_cells"]))
        if r.get("status") != "ok":
            skipped[r["dataset"]] += 1
            continue
        by[r["dataset"]].append(int(float(r["n_fib_author"])))
    out = []
    for ds, v in by.items():
        v.sort()
        organ, cond, src = LABEL[ds]
        out.append({
            "dataset": ds, "organ": organ, "condition": cond, "source": src,
            "n_donors_ok": len(v),
            "n_donors_skipped": skipped[ds],
            "target_cells_median": "%.1f" % st.median(v),
            "target_cells_min": v[0], "target_cells_max": v[-1],
            "cells_total": cells[ds],
        })
    out.sort(key=lambda r: -r["n_donors_ok"])
    write("corpus_cohort.csv", out)

    # 自检 A：可行供者总数必须等于摘要写的 390
    tot = sum(r["n_donors_ok"] for r in out)
    assert tot == 390, "可行供者 %d ≠ 390" % tot
    # 自检 B：目标细胞中位必须与 A_REPORTING_STANDARD §5.1 的四行一致（口径交叉核对）
    ref = {"GSE176078": 180, "GSE198732": 326, "01ff5cf0": 128, "31f657dc": 87}
    for r in out:
        if r["dataset"] in ref:
            assert abs(float(r["target_cells_median"]) - ref[r["dataset"]]) <= 6, \
                "%s 中位 %s 与报告标准 %s 差 >6" % (r["dataset"], r["target_cells_median"], ref[r["dataset"]])
    return out


# ---------------------------------------------------------------- 2 机制
def mechanism():
    rows = []

    # 2a 恒等式残差：逐供者 p̃ = w·p_tp + (1−w)·q 的复算误差
    ident = read("coupling/benchmark/a5_batch/q_analysis_all/q_identity_residual.csv")
    err = max(abs(f(x["abs_err"])) for x in ident)
    rows.append({"metric": "identity_max_abs_residual", "scope": "1459 个供者×规则组合",
                 "value": "%.2e" % err, "note": "p̃ = w·p_tp + (1−w)·q 的复算残差上限"})

    # 2b 结肠 q 超散（真离散）
    disp = [x for x in read("coupling/benchmark/a5_batch/q_analysis_all/q_dispersion.csv")
            if x["dataset"] == "05a8c945"]
    phis = [f(x["phi"]) for x in disp]
    rows.append({"metric": "colon_phi_min", "scope": "结肠 5 条规则", "value": "%.2f" % min(phis),
                 "note": "q 的超散系数下界"})
    rows.append({"metric": "colon_phi_max", "scope": "结肠 5 条规则", "value": "%.2f" % max(phis),
                 "note": "q 的超散系数上界"})
    n_reject = sum(1 for x in disp if f(x["p_excess"]) < 5e-4)
    rows.append({"metric": "colon_dispersion_reject", "scope": "结肠 5 条规则",
                 "value": "%d/5" % n_reject, "note": "零模型下 q 无超散的拒绝数（p<5e-4）"})

    # 2c 置换检验：只打乱 q 与 p 的配对
    shuf = [x for x in read("coupling/benchmark/a5_batch/q_analysis_all/q_shuffle.csv")
            if x["dataset"] == "05a8c945"]
    ok = sum(1 for x in shuf if x["verdict"] == "alignment_protects")
    d = [f(x["obs_minus_perm_med"]) for x in shuf]
    rows.append({"metric": "colon_shuffle_above_p975", "scope": "结肠 5 条规则",
                 "value": "%d/5" % ok, "note": "实测 rho 高于置换 97.5% 上界的条数"})
    rows.append({"metric": "colon_shuffle_margin_min", "scope": "结肠 5 条规则",
                 "value": "%+.4f" % min(d), "note": "实测 − 置换中位（最小）"})
    rows.append({"metric": "colon_shuffle_margin_max", "scope": "结肠 5 条规则",
                 "value": "%+.4f" % max(d), "note": "实测 − 置换中位（最大）"})
    # 正值的绝对值并列一行：正文写「到 +0.047」时指向它，避免把 "%+.4f" 的 + 号当符号争议
    rows.append({"metric": "colon_shuffle_margin_max_abs", "scope": "结肠 5 条规则",
                 "value": "%.4f" % max(d), "note": "同上，去符号（正文写 +0.047）"})

    # 2d 逐步加约束：肺 ruleA（q 恒定 vs k 恒定）
    q = [x for x in read("coupling/benchmark/a5_batch/q_analysis_all/q_rule_summary.csv")
         if x["dataset"] == "01ff5cf0" and x["rule"] == "ruleA"][0]
    rows.append({"metric": "lung_ruleA_rho_obs", "scope": "肺 ruleA（n=15）",
                 "value": "%.4f" % f(q["rho_obs"]), "note": "实测"})
    rows.append({"metric": "lung_ruleA_rho_if_q_const", "scope": "肺 ruleA（n=15）",
                 "value": "%.4f" % f(q["rho_if_q_const"]), "note": "把 q 冻结到合并值后"})
    rows.append({"metric": "lung_ruleA_rho_if_k_const", "scope": "肺 ruleA（n=15）",
                 "value": "%.4f" % f(q["rho_if_k_const"]), "note": "把 k 冻结到合并值后"})

    # 2e 哨兵两条：由 §3.2 的两条界推出，不是实测值。写进表是为了让正文引用时有断言可指。
    rows.append({"metric": "sentinel_upper", "scope": "R1 调用比哨兵",
                 "value": "1.30", "note": "= 1/0.75 的保守取整（precision≥0.75 的必要条件）"})
    rows.append({"metric": "sentinel_lower", "scope": "R1 调用比哨兵",
                 "value": "0.85", "note": "0.75 加 10 个点余量（recall≥0.75 的必要条件）"})

    write("mechanism.csv", rows)
    # 自检 F：置换检验必须 5/5（已在上方断言），这里额外确认哨兵两行存在
    assert {"sentinel_upper", "sentinel_lower"} <= {r["metric"] for r in rows}, "缺哨兵行"

    # 自检 C：残差必须是「数值零」量级（1e-6），否则恒等式没被复现
    assert err < 1e-5, "恒等式残差 %.2e 过大，产物与公式不一致" % err
    # 自检 D：置换检验必须 5/5，否则摘要/正文不能写「同向保护秩」
    assert ok == 5, "置换检验只有 %d/5 通过" % ok
    # 自检 E：k 恒定必须救回 rho、q 恒定必须救不回——这是「三元条件」的核心证据
    r_obs, r_q, r_k = f(q["rho_obs"]), f(q["rho_if_q_const"]), f(q["rho_if_k_const"])
    assert abs(r_q - r_obs) < 0.05 < (r_k - r_obs), \
        "加约束的效果与论断不符：obs %.3f q %.3f k %.3f" % (r_obs, r_q, r_k)
    return rows


# ---------------------------------------------------------------- 3 口径差
def discrepancy():
    a5 = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    a5r = {(r["dataset"], r["rule"]): r for r in read("a6/rho_endpoint_plus.csv")}
    a7 = {r["dataset"]: r for r in read("a7/a7_summary.csv")}
    out = []
    for ds, r7 in a7.items():
        k = (ds, "ruleA")
        out.append({
            "dataset": ds,
            "n_a5_main": a5[k]["n_donors"],
            "n_a7_paired": r7["n_donors"],
            "rho_a5": "%.4f" % f(a5r[k]["rho"]),
            "rho_a7": "%.4f" % f(r7["rho_author_ruleA"]),
            "prec_a5": "%.4f" % f(a5[k]["precision_pooled"]),
            "prec_a7": "%.4f" % f(r7["precision_ruleA_pooled"]),
            "note": "a5 要求作者纤维≥20；a7 只要求 ≥300 细胞且能配对",
        })
    write("discrepancy.csv", out)

    # 自检 F：两套口径必须确实不同，否则正文那句「口径不同」是假的
    diffs = [abs(f(r["rho_a5"]) - f(r["rho_a7"])) for r in out]
    assert max(diffs) > 0.05, "两套口径 rho 最大差 %.4f，不足以支撑「口径不同」" % max(diffs)
    return out


# ---------------------------------------------------------------- 4 误差构成（图 1a / §2.1）
def error_composition():
    """假阳/漏检占比：图 1a 与正文 §2.1 共用，此前只在报告里手写过。"""
    rows = []
    for r in read("dilution/real_points.csv"):
        fp, fn = float(r["fp_sum"]), float(r["fn_sum"])
        tot = fp + fn
        rows.append({
            "cohort": r["cohort"], "n": r["n_samples"],
            "fp": "%.0f" % fp, "fn": "%.0f" % fn,
            "fp_share": "%.4f" % (fp / tot),
            "fn_share": "%.4f" % (fn / tot),
            "direction": "over-calling" if fp > fn else "under-calling",
        })
    write("error_composition.csv", rows)

    # 自检 G：两队列方向必须相反——这是图 1a 的全部内容，若同向则图无意义
    by = {r["cohort"]: r for r in rows}
    assert by["GSE176078"]["direction"] == "over-calling", "176078 应过判"
    assert by["GSE198732"]["direction"] == "under-calling", "198732 应漏检"
    return rows


# ---------------------------------------------------------------- 5 逐样本精度汇总（图 1b）
def sample_precision():
    """176078 的 26 个逐样本精度只做「汇总」冻结，不逐行冻结。

    理由：逐样本值属于附材（`results/natural/` 的上游副本），正文与图 1b 只用四个汇总数——
    中位、低于 0.6 的例数、最极端一例的调用/参考、以及剔除该例后的中位。
    把这四个数钉住，既能校验图，又不必维护 26 条断言。
    """
    rows = read("natural/176078_per_sample_precision.csv")
    p = sorted(float(r["frac_author_fibro"]) for r in rows)
    n = len(p)
    med = st.median(p)
    low = sum(1 for v in p if v < 0.6)
    worst = min(rows, key=lambda r: float(r["frac_author_fibro"]))
    med_no_worst = st.median([float(r["frac_author_fibro"]) for r in rows if r is not worst])
    out = [
        {"metric": "n_samples", "value": "%d" % n, "note": "GSE176078 逐样本表行数"},
        {"metric": "precision_median", "value": "%.4f" % med, "note": "逐样本精度中位"},
        {"metric": "n_below_0.6", "value": "%d" % low, "note": "精度 < 0.6 的例数"},
        {"metric": "worst_called", "value": worst["n_my_fib"], "note": "最极端一例的判出细胞数"},
        {"metric": "worst_reference", "value": worst["n_author_caf"],
         "note": "最极端一例的作者参考细胞数（= 真阳）"},
        {"metric": "precision_median_without_worst", "value": "%.4f" % med_no_worst,
         "note": "剔除最极端一例后的中位"},
    ]
    write("sample_precision_summary.csv", out)

    # 自检 H：剔除极端例后中位变化应很小，否则「系统性过判」这句话不成立
    assert abs(med_no_worst - med) < 0.03, \
        "剔除极端例后中位变化 %.4f，与「系统性而非单例」不符" % abs(med_no_worst - med)
    assert low > n / 2, "低于 0.6 的例数 %d 未过半，不能写「多数样本过判」" % low
    return out


# ---------------------------------------------------------------- 6 四象限计数（图 5 图注 / §2.1）
def quadrants():
    """按 rho 的约定线与 precision 的可用线分四格。

    图 5 图注此前只写「15 / 5 / 6 / 4」，没有产物，也从未进断言。补上以免图注与正文各数一遍。
    两条线都用定义值，不读正文（正文写 0.85，这里也写 0.85，改的时候两处一起改）。
    """
    rho = {(r["dataset"], r["rule"]): r for r in read("a6/rho_endpoint_plus.csv")}
    pooled = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    cells = {"pass_pass": 0, "pass_fail": 0, "fail_pass": 0, "fail_fail": 0}
    for k, r in rho.items():
        rv, pv = float(r["rho"]), float(pooled[k]["precision_pooled"])
        cells[("pass" if rv >= 0.85 else "fail") + "_" + ("pass" if pv >= 0.75 else "fail")] += 1
    out = [{"cell": k, "n_units": v, "note": ""} for k, v in cells.items()]
    tot = sum(cells.values())
    out.append({"cell": "total", "n_units": tot, "note": "应等于 30"})
    write("quadrants.csv", out)

    assert tot == 30, "四格合计 %d != 30" % tot
    # 自检 I：「rho 过线而精度不足」与「rho 未过线而精度达标」两格都必须非空，否则「解离」无从谈起
    assert cells["pass_fail"] > 0 and cells["fail_pass"] > 0, "解离的两格有一格为空：%s" % cells
    return out


# ---------------------------------------------------------------- 7 parity 边界（正文 §2.5 的状态偏差条件）
def parity_bound():
    """漏检结构下「状态偏差为 0」的耦合区间：|beta| <= ln(1/mu_bar)。

    推导：漏检时逐样本 mu_i = mu_bar*exp(beta*(2g_i-1))；等比例抽稀不改变域内阳性率之比，
    故只要**每组内所有样本** mu<=1，状态终点偏差严格为 0。
    两个方向都会越界：beta 为负时低丰度组（mu_i=mu_bar*exp(-beta)）升高，为正时高丰度组
    （mu_i=mu_bar*exp(+beta)）升高；又因为两组 mu 的极端值不同，对称的 ln(1/mu_bar) 是保守包络。
    越过这条线后样本翻成过判，偏差重新出现——那是模型切换，不是漏检本身的偏差。
    """
    inp = [r for r in read("coupling/coupling_input_per_sample.csv") if r["cohort"] == "GSE198732"]
    assert inp, "coupling_input_per_sample.csv 缺 GSE198732"
    a = [f(r["a"]) for r in inp]
    called = [f(r["called"]) for r in inp]
    mu_bar = sum(called) / sum(a)
    bound = math.log(1.0 / mu_bar)

    comp = [f(r["a"]) / f(r["N"]) for r in inp]
    th = st.median(comp)
    g = [1 if c > th else 0 for c in comp]

    def max_mu(beta):
        return max(mu_bar * math.exp(beta * (2 * gi - 1)) for gi in g)

    # 自检 I：边界内侧全部样本 mu<=1；外侧（两个方向）都有样本翻成过判
    assert max_mu(0.99 * bound) <= 1.0 + 1e-12, "边界内侧仍有样本 mu>1"
    assert max_mu(-1.01 * bound) > 1.0, "负侧边界外未翻成过判"
    assert max_mu(+1.01 * bound) > 1.0, "正侧边界外未翻成过判"

    # 自检 II：与耦合仿真表对账——|beta|<=bound 的档位，ep_bias 绝对值必须 < 0.05
    cur = [r for r in read("coupling/coupling_curves.csv") if r["cohort"] == "GSE198732"]
    inside = [abs(f(r["ep_bias"])) for r in cur if abs(f(r["beta"])) <= bound]
    assert inside and max(inside) < 0.05, "边界内 ep_bias 不为零：%s" % inside

    rows = [
        {"metric": "parity_mu_bar", "scope": "GSE198732（n=26）",
         "value": "%.4f" % mu_bar, "note": "合并产额 mu_bar = sum(called)/sum(author)"},
        {"metric": "parity_bound_beta", "scope": "GSE198732（n=26）",
         "value": "%.4f" % bound, "note": "状态偏差为 0 的耦合区间 |beta| <= 该值（= ln(1/mu_bar)，正文写 0.36）"},
        {"metric": "ep_bias_inside_max_abs", "scope": "GSE198732，|beta|<=bound 的档位",
         "value": "%.4f" % max(inside), "note": "边界内 ep_bias 绝对值最大（应接近 0）"},
    ]
    write("parity_bound.csv", rows)
    return rows


if __name__ == "__main__":
    c = corpus()
    print("[1] corpus_cohort.csv  六数据集 %d 个可行供者（2 项自检通过）" % sum(r["n_donors_ok"] for r in c))
    m = mechanism()
    print("[2] mechanism.csv      %d 个派生量（3 项自检通过）" % len(m))
    d = discrepancy()
    print("[3] discrepancy.csv    %d 个数据集的 a5/a7 口径差（1 项自检通过）" % len(d))
    e = error_composition()
    print("[4] error_composition.csv  %d 个队列（1 项自检通过）" % len(e))
    sp = sample_precision()
    print("[5] sample_precision_summary.csv  %d 个汇总量（2 项自检通过）" % len(sp))
    q = quadrants()
    print("[6] quadrants.csv  %d 格（2 项自检通过）" % len(q))
    pb = parity_bound()
    print("[7] parity_bound.csv  %d 个派生量（2 项自检通过）" % len(pb))
    print("DONE ->", OUT)
