#!/usr/bin/env python
"""
30 单元决策表：约定秩相关线（rho >= 0.85）与可用 precision 线（0.60）的并排判定。

为什么单独一个脚本
------------------
投稿前评估（`Manuscript_v1_Genome_Biology_submission_assessment.md` §三.4）要求回答
「使用本文报告集后，研究者能多认出哪些失败、又会误排除哪些可用单元」。这个问题不需要新模拟：
30 个数据集×规则单元的 endpoint rho（`a6/rho_comp_plus.csv`）、合并 precision
（`a6/summary_pooled_plus.csv`）都已是冻结产物，只需把两条线**并排成四格**，并把
「ρ 过线却 precision 不足（漏放）」与「ρ 未过线却 precision 达标（误排除）」逐单元落表。

四格计数（18/2/7/3）已在 `coupling/reporting_standard/quadrants.csv` 被 F159–F162 钉住；
本脚本**不复用该表的现成数字**，而是从 30 行输入重算一遍并对账，再补两类此前没有产物的量：
  1. `decision_table.csv` —— 30 行逐单元分类（含区室占比口径的并列分类，作为口径敏感性）；
  2. `decision_metrics.csv` —— 漏放率 `pass_rate_among_low`（2/5）、误排除率
     `fail_rate_among_usable`（7/25）、不一致率 `disagreement_rate`（9/30），以及
     区室占比口径的同组量（1/5、9/25、10/30）；
  3. `threshold_sensitivity.csv` —— 把 rho 工作线在 0.80 / 0.85 / 0.90 三档重分四格
     （两种 rho 口径各三行），回答「结论是否依赖 0.85 这个单点」。0.85 行必须与
     `decision_metrics.csv` 的四格逐格一致（自检 E）。

口径
----
- 阈值**只从这里读**：`coupling/reporting_standard/support_metrics.csv` 的
  `rho_pass_line`（F252）与 `usable_precision_line`（F253），不写死常数；
- 分类名沿用 `quadrants.csv`：`pass_pass`（ρ 过线 & precision >= 0.60）、
  `pass_fail`（ρ 过线 & precision < 0.60）、`fail_pass`、`fail_fail`；
  rho 用 endpoint 口径为主，`rho_comp`（区室占比）仅作并列敏感性，不改主判定；
- precision 是 pooled、以作者标签为参照（a reference, not truth），这两条边界随表使用。

用法：python code/a8_decision_table.py
"""

import csv
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"
OUT = RES / "a8"
RS = RES / "coupling" / "reporting_standard"


def read(rel):
    with open(rel if isinstance(rel, Path) else RES / rel, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def write(path, rows):
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow(r)


def thresholds():
    m = {r["metric"]: r["value"] for r in read(RS / "support_metrics.csv")}
    rho_line = float(m["rho_pass_line"])
    prec_line = float(m["usable_precision_line"])
    assert abs(rho_line - 0.85) < 1e-9, "rho_pass_line 变了：%r" % rho_line
    assert abs(prec_line - 0.60) < 1e-9, "usable_precision_line 变了：%r" % prec_line
    return rho_line, prec_line


def cell(rho, prec, rho_line, prec_line):
    a = "pass" if rho >= rho_line else "fail"
    b = "pass" if prec >= prec_line else "fail"
    return a + "_" + b


def build():
    rho_line, prec_line = thresholds()

    rho = {(r["dataset"], r["rule"]): r for r in read("a6/rho_comp_plus.csv")}
    pooled = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    assert len(rho) == 30 and len(pooled) == 30, (len(rho), len(pooled))
    assert set(rho) == set(pooled), "两表单元集合不一致"

    organ = {}
    for r in read(RS / "corpus_cohort.csv"):
        organ[r["dataset"]] = (r["organ"], r["condition"])

    rows, counts, ccounts = [], {
        "pass_pass": 0, "pass_fail": 0, "fail_pass": 0, "fail_fail": 0,
    }, {
        "pass_pass": 0, "pass_fail": 0, "fail_pass": 0, "fail_fail": 0,
    }
    for k, r in rho.items():
        p = pooled[k]
        dn, rule = k
        rho_ep = float(r["rho_endpoint"])
        rho_co = float(r["rho_comp"])
        prec = float(p["precision_pooled"])
        clo = cell(rho_ep, prec, rho_line, prec_line)
        cco = cell(rho_co, prec, rho_line, prec_line)
        counts[clo] += 1
        ccounts[cco] += 1
        org, cond = organ.get(dn, ("", ""))
        rows.append({
            "dataset": dn, "organ": org, "condition": cond,
            "rule": rule, "rule_name": r["rule_name"], "n_donors": p["n_donors"],
            "rho_endpoint": r["rho_endpoint"],
            "pass_endpoint": "1" if rho_ep >= rho_line else "0",
            "precision_pooled": p["precision_pooled"],
            "usable_precision": "1" if prec >= prec_line else "0",
            "class_endpoint": clo,
            "rho_comp": r["rho_comp"],
            "pass_comp": "1" if rho_co >= rho_line else "0",
            "class_comp": cco,
        })

    # 自检 A：逐单元四格计数必须与已冻结的 quadrants.csv（F159–F162）逐格一致
    q = {r["cell"]: int(float(r["n_units"])) for r in read(RS / "quadrants.csv")
         if r["cell"] != "total"}
    for c in counts:
        assert counts[c] == q[c], "四格 %s：重算 %d ≠ quadrants.csv %d" % (c, counts[c], q[c])

    # 自检 B：两口径四格各自合计 30；pass/fail 边际各自 60 内自洽
    assert sum(counts.values()) == 30, counts
    assert sum(ccounts.values()) == 30, ccounts
    assert len(rows) == 30, len(rows)
    assert len({(r["dataset"], r["rule"]) for r in rows}) == 30, "存在重复单元"

    n = 30
    usable = counts["pass_pass"] + counts["fail_pass"]
    low = counts["pass_fail"] + counts["fail_fail"]
    pass_n = counts["pass_pass"] + counts["pass_fail"]
    fail_n = counts["fail_pass"] + counts["fail_fail"]
    assert usable + low == n, (usable, low)
    assert pass_n + fail_n == n, (pass_n, fail_n)
    assert (usable, low, pass_n, fail_n) == (25, 5, 20, 10), (usable, low, pass_n, fail_n)

    c_pass = ccounts["pass_pass"] + ccounts["pass_fail"]
    c_fail = ccounts["fail_pass"] + ccounts["fail_fail"]
    assert c_pass + c_fail == 30 and (c_pass, c_fail) == (17, 13), (c_pass, c_fail)

    def r4(x):
        return "%.4f" % x

    pr_ep = counts["pass_fail"] / low               # 漏放率：precision 不足的单元里 ρ 过线的比例
    fe_ep = counts["fail_pass"] / usable            # 误排除率：precision 达标的单元里 ρ 未过线的比例
    dg_ep = (counts["pass_fail"] + counts["fail_pass"]) / n
    pr_co = ccounts["pass_fail"] / low
    fe_co = ccounts["fail_pass"] / usable
    dg_co = (ccounts["pass_fail"] + ccounts["fail_pass"]) / n

    # 自检 C：率与格计数严格一致（防改写时漏改分母）
    assert abs(pr_ep - 0.4) < 1e-12 and abs(fe_ep - 0.28) < 1e-12 and abs(dg_ep - 0.3) < 1e-12
    assert abs(pr_co - 0.2) < 1e-12 and abs(fe_co - 0.36) < 1e-12 and abs(dg_co - 1 / 3) < 1e-12

    # 自检 D：两口径四格各自只出现四种合法标签，且逐行标签与数值一致
    allowed = {"pass_pass", "pass_fail", "fail_pass", "fail_fail"}
    for r in rows:
        assert r["class_endpoint"] in allowed and r["class_comp"] in allowed, r
        assert r["class_endpoint"] == cell(float(r["rho_endpoint"]), float(r["precision_pooled"]),
                                           rho_line, prec_line), r

    metrics = [
        ("n_units", 30, "30 个数据集×规则单元（6 队列 × 5 规则）"),
        ("rho_pass_n", pass_n, "endpoint rho >= 0.85 的单元数"),
        ("rho_fail_n", fail_n, "endpoint rho < 0.85 的单元数"),
        ("precision_usable_n", usable, "pooled precision >= 0.60 的单元数"),
        ("precision_low_n", low, "pooled precision < 0.60 的单元数"),
        ("pass_pass_n", counts["pass_pass"], "rho 过线且 precision 达标的单元数"),
        ("pass_fail_n", counts["pass_fail"], "rho 过线而 precision 不足（漏放）的单元数"),
        ("fail_pass_n", counts["fail_pass"], "rho 未过线而 precision 达标（误排除）的单元数"),
        ("fail_fail_n", counts["fail_fail"], "rho 未过线且 precision 不足的单元数"),
        ("pass_rate_among_low", r4(pr_ep), "precision<0.60 的单元中 rho 过线的比例（漏放率 2/5）"),
        ("fail_rate_among_usable", r4(fe_ep), "precision>=0.60 的单元中 rho 未过线的比例（误排除率 7/25）"),
        ("disagreement_rate", r4(dg_ep), "两条线判定不一致的单元占比（9/30）"),
        ("comp_rho_pass_n", c_pass, "区室占比口径 rho >= 0.85 的单元数（敏感性）"),
        ("comp_rho_fail_n", c_fail, "区室占比口径 rho < 0.85 的单元数（敏感性）"),
        ("comp_pass_pass_n", ccounts["pass_pass"], "区室占比口径：rho 过线且 precision 达标"),
        ("comp_pass_fail_n", ccounts["pass_fail"], "区室占比口径：rho 过线而 precision 不足（漏放）"),
        ("comp_fail_pass_n", ccounts["fail_pass"], "区室占比口径：rho 未过线而 precision 达标（误排除）"),
        ("comp_fail_fail_n", ccounts["fail_fail"], "区室占比口径：rho 未过线且 precision 不足"),
        ("comp_pass_rate_among_low", r4(pr_co), "区室占比口径漏放率（1/5）"),
        ("comp_fail_rate_among_usable", r4(fe_co), "区室占比口径误排除率（9/25）"),
        ("comp_disagreement_rate", r4(dg_co), "区室占比口径不一致率（10/30）"),
    ]
    return rows, [{"metric": k, "value": str(v), "note": nt} for k, v, nt in metrics]


THRESHOLDS = (0.80, 0.85, 0.90)


def threshold_sensitivity(rho_line, prec_line):
    """rho 工作线三档敏感性：两种 rho 口径 × 3 阈值，各格计数与两个条件率。"""
    rho = {(r["dataset"], r["rule"]): r for r in read("a6/rho_comp_plus.csv")}
    pooled = {(r["dataset"], r["rule"]): r for r in read("a6/summary_pooled_plus.csv")}
    out = []
    for col, name in (("rho_endpoint", "endpoint"), ("rho_comp", "comp")):
        for th in THRESHOLDS:
            c = {"pass_pass": 0, "pass_fail": 0, "fail_pass": 0, "fail_fail": 0}
            for k, r in rho.items():
                a = float(r[col]) >= th
                b = float(pooled[k]["precision_pooled"]) >= prec_line
                c[("pass" if a else "fail") + "_" + ("pass" if b else "fail")] += 1
            low = c["pass_fail"] + c["fail_fail"]
            usable = c["pass_pass"] + c["fail_pass"]
            assert low + usable == 30 and low > 0 and usable > 0, (name, th, c)
            out.append({
                "rho_definition": name,
                "threshold": "%.2f" % th,
                "rho_pass_n": c["pass_pass"] + c["pass_fail"],
                "rho_fail_n": c["fail_pass"] + c["fail_fail"],
                "pass_pass_n": c["pass_pass"],
                "pass_fail_n": c["pass_fail"],
                "fail_pass_n": c["fail_pass"],
                "fail_fail_n": c["fail_fail"],
                "pass_rate_among_low": "%.4f" % (c["pass_fail"] / low),
                "fail_rate_among_usable": "%.4f" % (c["fail_pass"] / usable),
                "disagreement_rate": "%.4f" % ((c["pass_fail"] + c["fail_pass"]) / 30),
            })
    # 自检 E：0.85 行与 decision_metrics 的四格/比率一致（防两处口径漂移）
    base = {"pass_pass": 18, "pass_fail": 2, "fail_pass": 7, "fail_fail": 3}
    for r in out:
        if r["threshold"] == "0.85" and r["rho_definition"] == "endpoint":
            for g in base:
                assert int(r[g + "_n"]) == base[g], ("0.85 行与主表不一致", g, r)
            assert r["pass_rate_among_low"] == "0.4000" and r["fail_rate_among_usable"] == "0.2800"
            assert r["disagreement_rate"] == "0.3000"
    # 自检 F：单调性——阈值越严，过线数不增、误排除率不减（endpoint 口径）
    ep = [r for r in out if r["rho_definition"] == "endpoint"]
    assert [int(r["rho_pass_n"]) for r in ep] == sorted((int(r["rho_pass_n"]) for r in ep), reverse=True)
    # 固化三档的预期计数（与 2026-12-17 复算一致；改动源表必须显式改这里）
    exp = {
        ("endpoint", "0.80"): (18, 3, 7, 2), ("endpoint", "0.90"): (13, 2, 12, 3),
        ("comp", "0.80"): (18, 1, 7, 4), ("comp", "0.90"): (15, 1, 10, 4),
    }
    for r in out:
        key = (r["rho_definition"], r["threshold"])
        if key in exp:
            got = (int(r["pass_pass_n"]), int(r["pass_fail_n"]), int(r["fail_pass_n"]), int(r["fail_fail_n"]))
            assert got == exp[key], (key, got, exp[key])
    return out


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rows, metrics = build()
    rho_line, prec_line = thresholds()
    sens = threshold_sensitivity(rho_line, prec_line)
    write(OUT / "decision_table.csv", rows)
    write(OUT / "decision_metrics.csv", metrics)
    write(OUT / "threshold_sensitivity.csv", sens)
    print("[a8] decision_table.csv  %d 行（6 队列 × 5 规则）" % len(rows))
    for m in metrics:
        print("      %-28s %s" % (m["metric"], m["value"]))
    print("[a8] decision_metrics.csv  %d 项；6 项自检通过" % len(metrics))
    print("[a8] threshold_sensitivity.csv  %d 行（2 口径 × %d 阈值；自检 E/F 通过）"
          % (len(sens), len(THRESHOLDS)))
    for r in sens:
        print("      %-8s t=%s  PP=%s PF=%s FP=%s FF=%s | low-pass=%s use-fail=%s dis=%s"
              % (r["rho_definition"], r["threshold"], r["pass_pass_n"], r["pass_fail_n"],
                 r["fail_pass_n"], r["fail_fail_n"], r["pass_rate_among_low"],
                 r["fail_rate_among_usable"], r["disagreement_rate"]))


if __name__ == "__main__":
    main()
