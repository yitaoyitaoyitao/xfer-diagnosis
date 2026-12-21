#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Sensitivity of the main counts to removing the label-using ruleC (v37, 2026-12-21).

ruleC correlates each cluster with the donor's author-annotated profile (Methods 4.2), so it
uses the same labels against which every rule is scored.  This script recomputes the main
counts on the 24 units that exclude ruleC (30 - 6) and records the COL4A1 Pearson correlations
with and without ruleC, plus the colon values discussed in Results 2.1.

Inputs (frozen): results/a8/decision_table.csv, results/a12_sens/endpoint_rho_compare.csv,
results/a6/summary_pooled_plus.csv, results/a6/rho_endpoint_plus.csv.
Output: results/v37_review/rulec_exclusion_sensitivity.csv (metric, value, note).
Usage: python code/a19_rulec_exclusion_sensitivity.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "v37_review" / "rulec_exclusion_sensitivity.csv"


def read(rel):
    with open(RES / rel, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def pearson(x, y):
    n = len(x)
    mx = sum(x) / n
    my = sum(y) / n
    sx = sum((a - mx) ** 2 for a in x) ** 0.5
    sy = sum((b - my) ** 2 for b in y) ** 0.5
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def main():
    dt = read("a8/decision_table.csv")
    assert len(dt) == 30
    sub = [r for r in dt if r["rule"] != "ruleC"]
    assert len(sub) == 24
    # derived, not hard-coded: ruleC units removed by the sensitivity (v37-r1, audit R-5)
    rulec_pass = sum(1 for r in dt if r["rule"] == "ruleC" and float(r["rho_endpoint"]) >= 0.85)
    rho_pass = sum(1 for r in sub if float(r["rho_endpoint"]) >= 0.85)
    pp = sum(1 for r in sub if float(r["rho_endpoint"]) >= 0.85 and float(r["precision_pooled"]) >= 0.60)
    pf = sum(1 for r in sub if float(r["rho_endpoint"]) >= 0.85 and float(r["precision_pooled"]) < 0.60)
    fp = sum(1 for r in sub if float(r["rho_endpoint"]) < 0.85 and float(r["precision_pooled"]) >= 0.60)
    ff = sum(1 for r in sub if float(r["rho_endpoint"]) < 0.85 and float(r["precision_pooled"]) < 0.60)

    sens = read("a12_sens/endpoint_rho_compare.csv")
    assert len(sens) == 30
    def corr(rows):
        return pearson([float(r["rho_col4a1"]) for r in rows], [float(r["precision_pooled"]) for r in rows])
    ruleB = [r for r in sens if r["rule"] == "ruleB"]
    noC = [r for r in sens if r["rule"] != "ruleC"]
    assert len(ruleB) == 6 and len(noC) == 24

    summ = read("a6/summary_pooled_plus.csv")
    rho = read("a6/rho_endpoint_plus.csv")
    def get(tab, ds, rule, field):
        return next(float(r[field]) for r in tab if r["dataset"] == ds and r["rule"] == rule)
    colon = "05a8c945"

    rows = [
        ("n_units_without_ruleC", len(sub), "30 units minus the 6 ruleC units"),
        ("rho_pass_without_ruleC", rho_pass, "endpoint rho >= 0.85 after removing ruleC"),
        ("pass_pass_without_ruleC", pp, "rho >= 0.85 and precision >= 0.60 after removing ruleC"),
        ("pass_fail_without_ruleC", pf, "rho >= 0.85 and precision < 0.60 after removing ruleC"),
        ("fail_pass_without_ruleC", fp, "rho < 0.85 and precision >= 0.60 after removing ruleC"),
        ("fail_fail_without_ruleC", ff, "rho < 0.85 and precision < 0.60 after removing ruleC"),
        ("rulec_units_passing_rho", rulec_pass, "ruleC units with endpoint rho >= 0.85 (removed in the sensitivity)"),
        ("col4a1_pearson_ruleB", round(corr(ruleB), 4), "Pearson rho(COL4A1) vs pooled precision across the 6 ruleB units"),
        ("col4a1_pearson_without_ruleC", round(corr(noC), 4), "same across the 24 units without ruleC"),
        ("colon_ruleC_precision", round(get(summ, colon, "ruleC", "precision_pooled"), 4), "colon ruleC pooled precision"),
        ("colon_ruleC_rho", round(get(rho, colon, "ruleC", "rho"), 4), "colon ruleC endpoint rho"),
        ("colon_markerPDGFRA_precision", round(get(summ, colon, "markerPDGFRA", "precision_pooled"), 4), "colon markerPDGFRA pooled precision"),
        ("colon_markerPDGFRA_rho", round(get(rho, colon, "markerPDGFRA", "rho"), 4), "colon markerPDGFRA endpoint rho"),
    ]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value", "note"])
        for r in rows:
            w.writerow(r)
    # self-checks against the manuscript anchors
    d = dict((r[0], r[1]) for r in rows)
    assert d["pass_fail_without_ruleC"] == 2
    assert d["rho_pass_without_ruleC"] == 15
    assert rulec_pass == 5
    assert round(d["col4a1_pearson_ruleB"], 3) == 0.766
    print(f"[a19] wrote {OUT}")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
