#!/usr/bin/env python
"""
a_endpoint_sens_analysis.py — 主谱系终点敏感性分析（COL4A1 替换 SFRP4）的汇总（只读汇总，不重跑门控）

输入
----
  results/a12_sens/raw/sens_<队列>.csv   `a_endpoint_sens.py` 的逐供者重放结果（远端拷回）；
                                        已逐供者核对与冻结表一致（调用数 + SFRP4 终点块）。
  results/a6/gate_per_donor_all_plus.csv  冻结主表（SFRP4 主终点）
  results/a6/rho_endpoint_plus.csv       冻结的 30 单元 SFRP4 终点 rho（核对用）
  results/a6/summary_pooled_plus.csv      冻结的 pooled precision（与终点无关）
  results/a6/rho_comp_plus.csv           冻结的 compartment-share rho（与终点无关）
  results/a8/decision_metrics.csv         冻结的四格表（核对用）
  results/coupling/coupling_input_per_sample.csv  方向耦合的逐样本输入（分组 g、a、called）
  results/coupling/empirical_coupling.csv           冻结的状态对比（核对用）
  results/coupling/reporting_standard/mechanism.csv 冻结的位移机制指标（核对用）

换终点后重算的量（定义与主分析逐式相同，只换基因）
------------------------------------------------
  E1  30 单元（6 队列 × 5 规则）的终点 rho = Spearman(基因⁺比例_门控域, 基因⁺比例_作者域)，阈值 0.85
  E2  rho 与 pooled precision 的 Pearson / Spearman（30 单元，描述性）
  E2b 过线判定翻转计数（两种基因判定不同）与按规则分层（ruleB+ruleC / ruleA / 非聚类三规则）
      的 rho–precision Pearson / Spearman（子集 n=12/6/18，描述性，不做组间检验）
  E3  四格表：rho ≥ 0.85 × pooled precision ≥ 0.60
  E4  位移分解（§2.4）：p̃ = w·p_tp + (1−w)·q_fp 的恒等式残差、sd(d)/sd(p)、
      冻结 q / 冻结 k 的反事实 rho（与 a5_q.py 的 CF1 / CF2 同式）
  E5  状态对比（§2.5，ruleA，GSE176078 / GSE198732）：按参考丰度中位分组后的
      合并比 log2(基因⁺比例 高/低)，参考值 vs 观测值
不随终点变化的量（不重算）：pooled precision / recall、compartment-share rho、β̂、丰度对比
（它们只用调用数与作者计数）。

自检（全部通过才写结果）
------------------------
  用重放的 SFRP4 列重算 E1–E5，与冻结表一致：rho 差 ≤ 5e-4；四格表四格相等；
  恒等式残差组合数 = 1459；肺 ruleA 冻结 k / 冻结 q 的反事实 rho 与 mechanism.csv 一致；
  GSE176078 / GSE198732 的状态对比与 empirical_coupling.csv 一致。

用法：python code/a_endpoint_sens_analysis.py
输出：results/a12_sens/{sens_per_donor.csv, endpoint_rho_compare.csv, displacement_compare.csv,
      state_contrast.csv, endpoint_sens_summary.csv}
"""
import csv
import math
from pathlib import Path

import numpy as np
from scipy.stats import pearsonr, spearmanr

ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "results"
OUT = RES / "a12_sens"
RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
COHORTS = ["01ff5cf0", "31f657dc", "05a8c945", "GSE176078", "GSE198732", "CZI_TNBC101"]
GENES = ["sfrp4", "col4a1"]
RHO_LINE, PREC_LINE = 0.85, 0.60
ORGANS3 = ["01ff5cf0", "31f657dc", "05a8c945"]   # 冻结的位移恒等式核对所用的三个队列
STATE_COHORTS = ["GSE176078", "GSE198732"]
STATE_RULE = "ruleA"


def rd(p):
    with open(p, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def dump(name, rows):
    with open(OUT / name, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def sp(a, b):
    return float(spearmanr(a, b).statistic)


def pooled_lfc(n1, d1, n0, d0):
    """合并比 log2：log2[(Σn1/Σd1)/(Σn0/Σd0)]（与 31_coupling_sim.pooled_lfc 同式）。"""
    return float(np.log2((np.sum(n1) / np.sum(d1)) / (np.sum(n0) / np.sum(d0))))


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    # ---------- 0. 合并重放表
    sens = []
    for f in sorted((OUT / "raw").glob("sens_*.csv")):
        sens += rd(f)
    assert len(sens) == 390, f"重放表应为 390 供者，实际 {len(sens)}"
    assert all(r["status"] == "ok" and r["match_frozen"] == "1" for r in sens), "存在与冻结表不一致的供者"
    assert all(r["col4a1_in_hvg"] in ("0", "1") for r in sens), "COL4A1 在高变基因集的记录不完整"
    dump("sens_per_donor.csv", sens)

    frozen = {(r["dataset"], r["gsm"] or r["donor"]): r
              for r in rd(RES / "a6" / "gate_per_donor_all_plus.csv") if r["status"] == "ok"}
    sens_by = {(r["dataset"], r["gsm"] or r["donor"]): r for r in sens}
    assert set(frozen) == set(sens_by), "重放供者集合与冻结表不一致"
    by_c = {c: [sens_by[k] for k in sens_by if k[0] == c] for c in COHORTS}

    # ---------- 1. E1 终点 rho
    rho_fz = {(r["dataset"], r["rule"]): r for r in rd(RES / "a6" / "rho_endpoint_plus.csv")}
    prec = {(r["dataset"], r["rule"]): num(r["precision_pooled"])
            for r in rd(RES / "a6" / "summary_pooled_plus.csv")}
    comp = {(r["dataset"], r["rule"]): r for r in rd(RES / "a6" / "rho_comp_plus.csv")}
    units = []
    for ds in COHORTS:
        for rule in RULES:
            rec = {"dataset": ds, "rule": rule, "precision_pooled": prec[(ds, rule)],
                   "rho_comp": num(comp[(ds, rule)]["rho_comp"])}
            for gene in GENES:
                pairs = [(num(r[f"{gene}_frac1_author"]), num(r[f"{gene}_frac1_{rule}"]))
                         for r in by_c[ds] if r.get(f"{gene}_frac1_{rule}") not in ("", None)]
                a, g = zip(*pairs)
                rec[f"n_{gene}"] = len(pairs)
                rec[f"rho_{gene}"] = round(sp(a, g), 4)
                rec[f"medpos_author_{gene}"] = round(float(np.median(a)), 4)
                rec[f"medpos_gate_{gene}"] = round(float(np.median(g)), 4)
            rec["rho_sfrp4_frozen"] = num(rho_fz[(ds, rule)]["rho"])
            assert abs(rec["rho_sfrp4"] - rec["rho_sfrp4_frozen"]) <= 5e-4, (ds, rule)
            units.append(rec)
    assert len(units) == 30
    for rec in units:
        for gene in GENES:
            rec[f"pass_{gene}"] = int(rec[f"rho_{gene}"] >= RHO_LINE)
        rec["gene_agreement"] = ("both_pass" if rec["pass_sfrp4"] and rec["pass_col4a1"]
                                 else "both_fail" if not rec["pass_sfrp4"] and not rec["pass_col4a1"]
                                 else "sfrp4_only" if rec["pass_sfrp4"] else "col4a1_only")
    dump("endpoint_rho_compare.csv", units)

    summ = []

    def add(metric, sfrp4, col4a1, note=""):
        summ.append({"metric": metric, "sfrp4": sfrp4, "col4a1": col4a1, "note": note})

    rs = [r["rho_sfrp4"] for r in units]
    rc = [r["rho_col4a1"] for r in units]
    pr = [r["precision_pooled"] for r in units]
    add("n_units", 30, 30)
    add("rho_min", round(min(rs), 4), round(min(rc), 4))
    add("rho_max", round(max(rs), 4), round(max(rc), 4))
    add("rho_median", round(float(np.median(rs)), 4), round(float(np.median(rc)), 4))
    add("n_pass_rho_line", sum(r["pass_sfrp4"] for r in units), sum(r["pass_col4a1"] for r in units),
        f"rho >= {RHO_LINE}")
    add("pearson_rho_vs_precision_pooled", round(float(pearsonr(rs, pr).statistic), 4),
        round(float(pearsonr(rc, pr).statistic), 4), "30 单元，描述性")
    add("spearman_rho_vs_precision_pooled", round(sp(rs, pr), 4), round(sp(rc, pr), 4), "30 单元，描述性")

    # ---------- 2. E3 四格表
    tally = {}
    for gene in GENES:
        for name, rp, pp in (("pass_pass", 1, 1), ("pass_fail", 1, 0), ("fail_pass", 0, 1), ("fail_fail", 0, 0)):
            tally[(gene, name)] = sum(
                r[f"pass_{gene}"] == rp and (r["precision_pooled"] >= PREC_LINE) == bool(pp) for r in units)
    for name in ("pass_pass", "pass_fail", "fail_pass", "fail_fail"):
        add(f"tally_{name}", tally[("sfrp4", name)], tally[("col4a1", name)],
            f"rho >= {RHO_LINE} 为 pass；pooled precision >= {PREC_LINE} 为 pass")
    dm = {r["metric"]: r["value"] for r in rd(RES / "a8" / "decision_metrics.csv")}
    for name in ("pass_pass", "pass_fail", "fail_pass", "fail_fail"):
        assert tally[("sfrp4", name)] == int(dm[name + "_n"]), (name, tally, dm[name + "_n"])
    add("tally_disagreement_rate",
        round((tally[("sfrp4", "pass_fail")] + tally[("sfrp4", "fail_pass")]) / 30, 4),
        round((tally[("col4a1", "pass_fail")] + tally[("col4a1", "fail_pass")]) / 30, 4))
    assert abs(summ[-1]["sfrp4"] - float(dm["disagreement_rate"])) <= 5e-4

    # ---------- 3. 两基因之间
    for name in ("both_pass", "sfrp4_only", "col4a1_only", "both_fail"):
        add(f"gene_agreement_{name}", None, sum(r["gene_agreement"] == name for r in units),
            "30 单元中两种终点基因的过线判定")
    add("spearman_rho_sfrp4_vs_rho_col4a1", None, round(sp(rs, rc), 4), "30 单元")
    add("median_abs_rho_diff", None, round(float(np.median(np.abs(np.array(rs) - np.array(rc)))), 4))

    # ---------- 3b. 判定翻转计数与按规则分层的 rho–precision 关联（描述性；子集 n=6–18）
    # 终点基因改变后过线判定翻转 = sfrp4_only + col4a1_only（两种基因的过线判定不同）
    add("gene_agreement_verdict_flip", None,
        sum(r["gene_agreement"] in ("sfrp4_only", "col4a1_only") for r in units),
        "30 单元中随终点基因改变而翻转 rho 过线判定的单元数（sfrp4_only + col4a1_only）")
    # 分层是把 30 个单元按规则类别切开；子集很小，只作描述性报告，不做组间检验
    for tag, rules, note in (
            ("ruleBC", ("ruleB", "ruleC"),
             "两条聚类规则（ruleB+ruleC；聚类输入为每供者 2000 个高变基因）"),
            ("ruleA", ("ruleA",), "基线规则 ruleA（四区室打分）"),
            ("noncluster", ("ruleA", "markerCOL1A1", "markerPDGFRA"),
             "非聚类三规则（ruleA+两条单标记）")):
        sub = [u for u in units if u["rule"] in rules]
        pr_s = [u["precision_pooled"] for u in sub]
        rs_s = [u["rho_sfrp4"] for u in sub]
        rc_s = [u["rho_col4a1"] for u in sub]
        add(f"pearson_rho_vs_precision_{tag}",
            round(float(pearsonr(rs_s, pr_s).statistic), 4),
            round(float(pearsonr(rc_s, pr_s).statistic), 4),
            f"{note}，n={len(sub)}，描述性")
        if tag == "noncluster":
            add(f"spearman_rho_vs_precision_{tag}",
                round(sp(rs_s, pr_s), 4), round(sp(rc_s, pr_s), 4),
                f"{note}，n={len(sub)}，描述性")

    # ---------- 4. E4 位移分解（与 a5_q.py 同式）
    mech = {r["metric"]: r["value"] for r in rd(RES / "coupling" / "reporting_standard" / "mechanism.csv")}
    disp = []
    resid_max = dict.fromkeys(GENES, 0.0)
    n_combo = dict.fromkeys(GENES, 0)      # 三个 CELLxGENE 队列（与冻结的 1459 同口径）
    n_all = dict.fromkeys(GENES, 0)        # 六队列
    for ds in COHORTS:
        for rule in RULES:
            rec = {"dataset": ds, "rule": rule}
            for gene in GENES:
                P = [r for r in by_c[ds] if r.get(f"{gene}_frac1_{rule}") not in ("", None)]
                if len(P) < 4:
                    continue
                p = np.array([num(r[f"{gene}_frac1_author"]) for r in P])
                pt = np.array([num(r[f"{gene}_frac1_{rule}"]) for r in P])
                called = np.array([num(r[f"n_called_{rule}"]) for r in P], float)
                nfp = np.array([num(r[f"{gene}_n_fp_{rule}"]) for r in P], float)
                nfib = np.array([num(r["n_fib_author"]) for r in P], float)
                ptp = np.array([num(r[f"{gene}_p_tp_{rule}"]) for r in P], float)   # None → nan
                q = np.array([num(r[f"{gene}_q_fp_{rule}"]) for r in P], float)
                ok = np.isfinite(ptp) & np.isfinite(q)
                # 冻结的核对口径只含三个 CELLxGENE 队列（肺 / 胰腺 / 结肠，312 供者 × 5 规则 − 缺失对 = 1459）
                n_all[gene] += int(ok.sum())
                if ds in ORGANS3:
                    n_combo[gene] += int(ok.sum())
                    pred = ((called - nfp) * ptp + nfp * q) / called
                    resid_max[gene] = max(resid_max[gene], float(np.abs(pred - pt)[ok].max()))
                k = nfp / nfib
                ks = np.maximum(k, -0.95)
                kbar = float(nfp.sum() / nfib.sum())
                qbar = float(np.nansum(q * nfp) / nfp.sum()) if nfp.sum() else float("nan")
                qq = np.where(np.isfinite(q) & (nfp > 0), q, 0.0)
                p1 = p + ks * (qbar - p) / (1 + ks)
                p2 = p + kbar * (qq - p) / (1 + kbar)
                rec[f"n_{gene}"] = len(P)
                rec[f"rho_{gene}"] = round(sp(p, pt), 4) if np.std(pt) > 0 and np.std(p) > 0 else ""
                rec[f"sd_d_over_sd_p_{gene}"] = (round(float(np.std(pt - p, ddof=1) / p.std(ddof=1)), 4)
                                                 if p.std(ddof=1) > 0 else "")
                rec[f"mean_abs_d_{gene}"] = round(float(np.mean(np.abs(pt - p))), 4)
                rec[f"q_over_p_{gene}"] = (round(qbar / p.mean(), 4)
                                           if qbar == qbar and p.mean() > 0 else "")
                rec[f"rho_if_q_const_{gene}"] = round(sp(p, p1), 4)
                rec[f"rho_if_k_const_{gene}"] = round(sp(p, p2), 4)
            disp.append(rec)
    dump("displacement_compare.csv", disp)
    add("identity_max_abs_residual", float(f"{resid_max['sfrp4']:.2e}"),
        float(f"{resid_max['col4a1']:.2e}"), "p̃ = w·p_tp + (1−w)·q 的复算残差上限")
    add("identity_n_combinations", n_combo["sfrp4"], n_combo["col4a1"],
        "肺/胰腺/结肠三队列中有 p_tp 与 q 的供者×规则组合数（与冻结的 1459 同口径）")
    add("identity_n_combinations_all6", n_all["sfrp4"], n_all["col4a1"], "六队列同口径组合数")
    assert n_combo["sfrp4"] == 1459, n_combo
    assert abs(resid_max["sfrp4"] - float(mech["identity_max_abs_residual"])) <= 1e-8
    lung = next(r for r in disp if r["dataset"] == "01ff5cf0" and r["rule"] == "ruleA")
    add("lung_ruleA_rho_obs", lung["rho_sfrp4"], lung["rho_col4a1"])
    add("lung_ruleA_rho_if_q_const", lung["rho_if_q_const_sfrp4"], lung["rho_if_q_const_col4a1"],
        "把 q 冻结到合并值后")
    add("lung_ruleA_rho_if_k_const", lung["rho_if_k_const_sfrp4"], lung["rho_if_k_const_col4a1"],
        "把 k 冻结到合并值后")
    assert abs(lung["rho_if_q_const_sfrp4"] - float(mech["lung_ruleA_rho_if_q_const"])) <= 5e-4
    assert abs(lung["rho_if_k_const_sfrp4"] - float(mech["lung_ruleA_rho_if_k_const"])) <= 5e-4
    add("median_sd_d_over_sd_p", round(float(np.median([r["sd_d_over_sd_p_sfrp4"] for r in disp])), 4),
        round(float(np.median([r["sd_d_over_sd_p_col4a1"] for r in disp])), 4), "30 单元的中位数")

    # ---------- 4b. 敏感性基因本身在高变基因集内的供者数（仅报告，不作选取条件）
    n_hvg = sum(int(r["col4a1_in_hvg"]) for r in sens)
    add("col4a1_in_hvg_donors", None, n_hvg, "COL4A1 入选 ruleB/ruleC 高变基因集的供者数（390 中）")
    add("col4a1_in_hvg_fraction", None, round(n_hvg / len(sens), 4))

    # ---------- 5. E5 状态对比（ruleA；分组 g 取自冻结的方向耦合输入）
    coup = rd(RES / "coupling" / "coupling_input_per_sample.csv")
    emp = {r["cohort"]: r for r in rd(RES / "coupling" / "empirical_coupling.csv")}
    state = []
    for c in STATE_COHORTS:
        for gene in GENES:
            P = []
            for r in coup:
                if r["cohort"] != c:
                    continue
                rec = sens_by[(c, r["sample"])]
                a, called = num(r["a"]), num(r["called"])
                P.append((int(float(r["g"])), a, called, a * num(rec[f"{gene}_frac1_author"]),
                          called * num(rec[f"{gene}_frac1_{STATE_RULE}"])))
            m1, m0 = [x for x in P if x[0] == 1], [x for x in P if x[0] == 0]
            # n = 阳性细胞数，d = 该域细胞数（与 31_coupling_sim.empirical 同序：pos_true/a, pos_obs/called）
            t = pooled_lfc([x[3] for x in m1], [x[1] for x in m1], [x[3] for x in m0], [x[1] for x in m0])
            o = pooled_lfc([x[4] for x in m1], [x[2] for x in m1], [x[4] for x in m0], [x[2] for x in m0])
            state.append({"cohort": c, "rule": STATE_RULE, "gene": gene, "n": len(P),
                          "n_high": len(m1), "n_low": len(m0),
                          "state_lfc_reference": round(t, 4), "state_lfc_observed": round(o, 4),
                          "state_fold_reference": round(2 ** t, 4), "state_fold_observed": round(2 ** o, 4),
                          "state_bias_log2": round(o - t, 4)})
            if gene == "sfrp4":
                assert abs(t - num(emp[c]["ep_true_lfc"])) <= 5e-4, (c, t, emp[c]["ep_true_lfc"])
                assert abs(o - num(emp[c]["ep_obs_lfc"])) <= 5e-4, (c, o, emp[c]["ep_obs_lfc"])
    dump("state_contrast.csv", state)
    for c in STATE_COHORTS:
        s0 = next(s for s in state if s["cohort"] == c and s["gene"] == "sfrp4")
        s1 = next(s for s in state if s["cohort"] == c and s["gene"] == "col4a1")
        add(f"{c}_state_contrast_reference_fold", s0["state_fold_reference"], s1["state_fold_reference"])
        add(f"{c}_state_contrast_observed_fold", s0["state_fold_observed"], s1["state_fold_observed"])
        add(f"{c}_state_contrast_bias_log2", s0["state_bias_log2"], s1["state_bias_log2"])

    dump("endpoint_sens_summary.csv", summ)
    print(f"[write] {OUT.relative_to(ROOT)}: 5 tables; self-checks passed")
    print(f"{'metric':46s}{'SFRP4':>12s}{'COL4A1':>12s}")
    for x in summ:
        print(f"{x['metric']:46s}{str(x['sfrp4']):>12s}{str(x['col4a1']):>12s}")
    print("\nunit  dataset       rule           rho_SFRP4  rho_COL4A1  precision")
    for r in units:
        print(f"      {r['dataset']:13s}{r['rule']:15s}{r['rho_sfrp4']:>9.4f}{r['rho_col4a1']:>11.4f}"
              f"{r['precision_pooled']:>10.3f}  {r['gene_agreement']}")
    print("\nCOL4A1 in HVG: %d / 390 donors" % sum(int(r["col4a1_in_hvg"]) for r in sens))


if __name__ == "__main__":
    main()
