#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
A-14 第二谱系（non-CAF）门控结果的汇总：unit 级 rho（endpoint 与 compartment-share）、
pooled precision / recall、pass/fail 计数与决策四格。

输入（由 a13_gate_lineage2.py 产出，逐供者表）：
  results/lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv
  results/lineage2/OneK1K/gate_per_donor.csv
口径与 a6_rho_comp.py / a8_decision_table.py / a5_gate.py 一致：
  endpoint rho          = Spearman(end_frac1_<rule>, end_frac1_author)
  compartment-share rho = Spearman(called / N, author / N)
  pooled precision      = sum(tp) / sum(called)
  pooled recall         = sum(tp) / sum(author)
  pooled ratio          = sum(called) / sum(author)
  median precision/recall/ratio = 逐供者值的中位数（偶数取真中位）
  rho 工作线 0.85；pooled-precision 线 0.60
供者集（与 paper A 的 a5_summarize.py / a6_rho_comp.py 逐字口径一致）：
  pooled P/R/ratio：status == "ok" 且 tp/called 非空、N>0、author>0（called=0 的供者计入，
    贡献 0 个 TP、0 个 called 与全部 author 细胞；a5_summarize 的 donors_called_zero 口径）；
  endpoint rho：上述供者中该规则两列 endpoint 均有定义者（called=0 供者的 end_frac1_<rule> 为空
    → 不进 endpoint rho）；
  compartment-share rho：全部 pooled 供者（called=0 时 share=0 有定义，必须计入；
    2026-12-21 v43 修订，原实现误与 endpoint 取同一子集）。
  故单元表并列 n_donors（pooled 供者数）、n_donors_rho（endpoint rho 供者数）、
  n_donors_rho_comp（= n_donors）、donors_called_zero。

输出（results/lineage2/）：
  summary_lineage2_units.csv      10 行（2 数据集 × 5 规则）
  summary_lineage2_overview.csv   3 行（KPMP / OneK1K / ALL）
  decision_lineage2_counts.csv    数据集 × rho 口径的四格与比率
  summary_lineage2_scale.csv      2 行（数据集规模：细胞 / 基因 / 供者 / 目标细胞，读自 gate_run_meta.json）
  summary_lineage2_selfcheck.json 自检项（全部 bool，供断言引用与人工复核）

用法：python code/a14_lineage2_summary.py   （纯标准库，可本机跑）
"""
import csv
import json
import math
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results", "lineage2")
CFG = os.path.join(ROOT, "configs", "lineage2_panels_frozen.json")

RHO_PASS = 0.85
PREC_LINE = 0.60
RULES = ["ruleA", "ruleB", "ruleC", "ruleD", "ruleE"]
RULE_DESC = {
    "ruleA": "score argmax + margin 0.05",
    "ruleB": "Leiden cluster argmax",
    "ruleC": "cluster bulk Pearson r>=0.80",
    "ruleD": "single marker {gene}>=1",
    "ruleE": "single marker {gene}>=1",
}


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def median(v):
    v = sorted(v)
    n = len(v)
    if n == 0:
        return float("nan")
    return v[n // 2] if n % 2 else (v[n // 2 - 1] + v[n // 2]) / 2.0


def _rank(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def _pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def spearman(x, y):
    return _pearson(_rank(x), _rank(y))


def r4(x):
    return None if (x is None or (isinstance(x, float) and not math.isfinite(x))) else round(x, 4)


def load(tag):
    p = os.path.join(RES, tag, "gate_per_donor.csv")
    with open(p, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    meta = json.load(open(os.path.join(RES, tag, "gate_run_meta.json"), encoding="utf-8"))
    return rows, meta


def unit_stats(rows, rule, eprefix="end"):
    """返回该 rule 在一个数据集上的汇总 dict 与 rho 供者列表。"""
    ok = [r for r in rows if r.get("status") == "ok"]
    # pooled 供者集（a5_summarize.py）：tp/called 非空、N>0、author>0
    pooled = []
    for r in ok:
        N = num(r.get("n_cells"))
        c = num(r.get(f"{rule}_called"))
        a = num(r.get("n_target_author"))
        t = num(r.get(f"{rule}_tp"))
        if None in (N, c, a, t):
            continue
        if N <= 0 or a <= 0:
            continue
        pooled.append((N, c, a, t, r))
    # rho 供者集（a6_rho_comp.py）：在该集合上两列 endpoint 均有定义
    valid = []
    for N, c, a, t, r in pooled:
        ea = num(r.get(f"{eprefix}_frac1_author"))
        er = num(r.get(f"{eprefix}_frac1_{rule}"))
        if ea is None or er is None:
            continue
        valid.append((N, c, a, ea, er, r))
    n_pool = len(pooled)
    n = len(valid)
    assert n_pool >= 4 and n >= 4, (rule, n_pool, n)
    called_zero = sum(1 for _, c, _, _, _ in pooled if c == 0)
    author_ok = sum(num(r.get("n_target_author")) for r in ok
                    if num(r.get("n_target_author")) is not None)
    author_pool = sum(a for _, _, a, _, _ in pooled)
    author_dropped = int(round(author_ok - author_pool))

    re_ = spearman([v[4] for v in valid], [v[3] for v in valid])
    rc = spearman([v[1] / v[0] for v in pooled], [v[2] / v[0] for v in pooled])

    tp = sum(t for _, _, _, t, _ in pooled)
    called = sum(c for _, c, _, _, _ in pooled)
    author = author_pool
    pp = tp / called if called else float("nan")
    pr = tp / author if author else float("nan")
    pratio = called / author if author else float("nan")

    # 中位数口径（a5_summarize.py 的 medians：逐字段取全部非空）
    mp = median([num(r[f"{rule}_precision"]) for r in ok
                 if num(r.get(f"{rule}_precision")) is not None])
    mr = median([num(r[f"{rule}_recall"]) for r in ok
                 if num(r.get(f"{rule}_recall")) is not None])
    mratio = median([num(r[f"{rule}_ratio"]) for r in ok
                     if num(r.get(f"{rule}_ratio")) is not None])

    disp = [v[4] - v[3] for v in valid]
    ks = [num(r.get(f"k_{rule}")) for _, _, _, _, _, r in valid if num(r.get(f"k_{rule}")) is not None]

    # 敏感性终点（end2）的 endpoint rho（同一 rho 供者集）
    e2 = [(num(r.get(f"end2_frac1_{rule}")), num(r.get("end2_frac1_author")))
          for _, _, _, _, _, r in valid]
    e2 = [(a, b) for a, b in e2 if a is not None and b is not None]
    re2 = spearman([a for a, _ in e2], [b for _, b in e2]) if len(e2) >= 4 else float("nan")

    return {
        "n_donors": n_pool,
        "n_donors_rho": n,
        "n_donors_rho_comp": n_pool,
        "donors_called_zero": called_zero,
        "author_dropped": author_dropped,
        "tp_total": tp, "called_total": called, "author_total": author,
        "pooled_precision": r4(pp), "pooled_recall": r4(pr), "pooled_ratio": r4(pratio),
        "median_precision": r4(mp), "median_recall": r4(mr), "median_ratio": r4(mratio),
        "rho_endpoint": r4(re_), "rho_comp": r4(rc), "rho_endpoint2": r4(re2),
        "pass_rho_endpoint": int(re_ >= RHO_PASS) if math.isfinite(re_) else 0,
        "pass_rho_comp": int(rc >= RHO_PASS) if math.isfinite(rc) else 0,
        "pass_precision": int(pp >= PREC_LINE) if math.isfinite(pp) else 0,
        "median_displacement": r4(median(disp)),
        "mean_abs_displacement": r4(sum(abs(x) for x in disp) / len(disp)),
        "median_k": r4(median(ks)) if ks else None,
        "n_displacement_negative": int(sum(1 for x in disp if x < 0)),
        "n_displacement_positive": int(sum(1 for x in disp if x > 0)),
    }, valid


def main():
    cfg = json.load(open(CFG, encoding="utf-8"))
    tags = [t for t in cfg["datasets"].keys()]
    units, overviews, checks = [], [], {}

    data = {}
    for tag in tags:
        rows, meta = load(tag)
        data[tag] = (rows, meta)
        dcfg = cfg["datasets"][tag]
        per_rule = {}
        for rule in RULES:
            rs = RULE_DESC[rule]
            gene = dcfg["marker_rules"].get(rule, "")
            if "{gene}" in rs:
                rs = rs.replace("{gene}", gene)
            st, valid = unit_stats(rows, rule)
            per_rule[rule] = st
            rec = {"dataset": tag, "target_key": dcfg["target_key"], "rule": rule,
                   "rule_name": rs}
            rec.update(st)
            units.append(rec)

        # ---- 每数据集自检
        n_skipped = sum(1 for r in rows if str(r.get("status", "")).startswith("skipped"))
        n_error = sum(1 for r in rows if str(r.get("status", "")).startswith("error"))
        n_ok = sum(1 for r in rows if r.get("status") == "ok")
        checks[tag] = {
            "rows_total": len(rows),
            "n_ok": n_ok, "n_skipped": n_skipped, "n_error": n_error,
            "n_skipped_plus_ok_eq_total": (n_ok + n_skipped + n_error == len(rows)),
            "n_ok_eq_meta": n_ok == meta["n_ok"],
            "n_donors_eq_meta_n_ok": all(per_rule[r]["n_donors"] == n_ok for r in RULES),
            "rho_donors_le_ok": all(per_rule[r]["n_donors_rho"] <= n_ok for r in RULES),
            "rho_excluded_eq_called_zero": all(
                per_rule[r]["n_donors"] - per_rule[r]["n_donors_rho"] == per_rule[r]["donors_called_zero"]
                for r in RULES),
            "comp_rho_uses_all_pooled": all(
                per_rule[r]["n_donors_rho_comp"] == per_rule[r]["n_donors"] for r in RULES),
            "author_dropped_zero": all(per_rule[r]["author_dropped"] == 0 for r in RULES),
            "all_rules_4_donor_min": all(per_rule[r]["n_donors_rho"] >= 4 for r in RULES),
            "overview_ok": None,
        }

    # ---- overview（含 ALL）
    def agg(rows_units, label):
        def mm(key):
            vals = [u[key] for u in rows_units if u.get(key) is not None]
            return (min(vals), max(vals)) if vals else (None, None)
        o = {"scope": label, "n_units": len(rows_units),
             "n_pass_rho_endpoint": sum(u["pass_rho_endpoint"] for u in rows_units),
             "n_pass_rho_comp": sum(u["pass_rho_comp"] for u in rows_units),
             "n_pass_precision": sum(u["pass_precision"] for u in rows_units)}
        for key, nm in (("rho_endpoint", "rho_endpoint"), ("rho_comp", "rho_comp"),
                        ("rho_endpoint2", "rho_endpoint2"),
                        ("pooled_precision", "pooled_precision"), ("pooled_recall", "pooled_recall"),
                        ("pooled_ratio", "pooled_ratio")):
            lo, hi = mm(key)
            o[f"{nm}_min"], o[f"{nm}_max"] = lo, hi
        lo, hi = mm("n_donors")
        o["n_donors_min"], o["n_donors_max"] = lo, hi
        return o

    body = [u for u in units]
    overviews.append(agg([u for u in body if u["dataset"] == tags[0]], tags[0]))
    overviews.append(agg([u for u in body if u["dataset"] == tags[1]], tags[1]))
    overviews.append(agg(body, "ALL"))
    for tag in tags:
        o = overviews[0] if tag == tags[0] else overviews[1]
        n_ok = checks[tag]["n_ok"]
        checks[tag]["overview_ok"] = (
            o["n_units"] == 5 and o["n_donors_min"] == n_ok and o["n_donors_max"] == n_ok)

    # ---- 决策四格（rho 口径 × 数据集）
    decisions = []
    scopes = [(tags[0], [u for u in body if u["dataset"] == tags[0]]),
              (tags[1], [u for u in body if u["dataset"] == tags[1]]),
              ("ALL", body)]
    for label, us in scopes:
        for rdef, pcol, qcol in (("endpoint", "pass_rho_endpoint", "pass_precision"),
                                 ("comp", "pass_rho_comp", "pass_precision")):
            pp = sum(1 for u in us if u[pcol] == 1 and u[qcol] == 1)
            pf = sum(1 for u in us if u[pcol] == 1 and u[qcol] == 0)   # 漏放：rho 过线但 precision 低于线
            fp = sum(1 for u in us if u[pcol] == 0 and u[qcol] == 1)   # 误排除：rho 未过线但 precision 达线
            ff = sum(1 for u in us if u[pcol] == 0 and u[qcol] == 0)
            n = len(us)
            n_low = pf + ff
            n_prec = pp + fp
            rec = {
                "scope": label, "rho_def": rdef, "n_units": n,
                "rho_pass_n": pp + pf, "rho_fail_n": fp + ff,
                "precision_pass_n": pp + fp, "precision_fail_n": pf + ff,
                "pass_pass_n": pp, "pass_fail_n": pf, "fail_pass_n": fp, "fail_fail_n": ff,
                "miss_rate_among_low_precision": r4(pf / n_low) if n_low else None,
                "false_exclusion_rate_among_precise": r4(fp / n_prec) if n_prec else None,
                "disagreement_rate": r4((pf + fp) / n) if n else None,
            }
            decisions.append(rec)
            assert pp + pf + fp + ff == n

    # ---- 写文件
    def write_csv(name, rows):
        if not rows:
            return
        keys = list(rows[0].keys())
        for r in rows:
            for k in r:
                if k not in keys:
                    keys.append(k)
        with open(os.path.join(RES, name), "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=keys)
            w.writeheader()
            w.writerows(rows)

    write_csv("summary_lineage2_units.csv", units)
    write_csv("summary_lineage2_overview.csv", overviews)
    write_csv("decision_lineage2_counts.csv", decisions)

    # ---- 数据集规模（读自 gate_run_meta.json，供冻结断言引用细胞/供者/基因数）
    scales = []
    for tag in tags:
        _, meta = data[tag]
        scales.append({
            "dataset": tag, "target_key": meta.get("target_key"),
            "n_obs": meta.get("n_obs"), "n_vars": meta.get("n_vars"),
            "n_donors_total": meta.get("n_donors_total"),
            "n_target_total": meta.get("n_target_total"),
            "n_ok": meta.get("n_ok"), "n_skipped": meta.get("n_skipped"),
            "n_error": meta.get("n_error"), "workers": meta.get("workers"),
            "backed": meta.get("backed"), "elapsed_sec": meta.get("elapsed_sec"),
        })
    write_csv("summary_lineage2_scale.csv", scales)

    # ---- 全局自检（每数据集检查项中除计数列外必须全部为 True；None 视为失败）
    count_keys = {"rows_total", "n_ok", "n_skipped", "n_error"}
    all_ok = all(
        all(bool(v) for k, v in c.items() if k not in count_keys)
        for c in checks.values())
    checks["_global"] = {
        "n_units_eq_10": len(units) == 10,
        "n_overview_eq_3": len(overviews) == 3,
        "n_decisions_eq_6": len(decisions) == 6,
        "n_scale_eq_2": len(scales) == 2,
        "scale_n_ok_eq_checks": all(s["n_ok"] == checks[s["dataset"]]["n_ok"] for s in scales),
        "all_selfchecks_true": bool(all_ok),
        "all_decisions_sum_to_n": all(d["pass_pass_n"] + d["pass_fail_n"] + d["fail_pass_n"] + d["fail_fail_n"] == d["n_units"] for d in decisions),
        "pooled_precision_range_0_1": all(0 <= u["pooled_precision"] <= 1 for u in units),
        "rho_range_m1_1": all(-1 <= u["rho_endpoint"] <= 1 and -1 <= u["rho_comp"] <= 1 for u in units),
    }
    with open(os.path.join(RES, "summary_lineage2_selfcheck.json"), "w", encoding="utf-8") as fh:
        json.dump(checks, fh, ensure_ascii=False, indent=1)

    print("units:", len(units), "overview:", len(overviews), "decisions:", len(decisions))
    for u in units:
        print("  %-16s %-6s n=%-4d prec=%.4f rec=%.4f rho_end=%.4f rho_comp=%.4f rho_end2=%.4f pass(rho/prec)=%d/%d"
              % (u["dataset"], u["rule"], u["n_donors"], u["pooled_precision"], u["pooled_recall"],
                 u["rho_endpoint"], u["rho_comp"], u["rho_endpoint2"], u["pass_rho_endpoint"], u["pass_precision"]))
    for d in decisions:
        print("  %-6s %-8s n=%2d PP=%d PF=%d FP=%d FF=%d miss=%s fexcl=%s dis=%s"
              % (d["scope"], d["rho_def"], d["n_units"], d["pass_pass_n"], d["pass_fail_n"],
                 d["fail_pass_n"], d["fail_fail_n"], d["miss_rate_among_low_precision"],
                 d["false_exclusion_rate_among_precise"], d["disagreement_rate"]))
    print("selfcheck:", json.dumps(checks["_global"]))
    return 0 if checks["_global"]["all_selfchecks_true"] else 1


if __name__ == "__main__":
    sys.exit(main())
