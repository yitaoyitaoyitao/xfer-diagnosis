#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Support values for the v40 third-party review (2026-12-21).

All quantities are recomputed from frozen result tables (no results file is modified):

1. The four-cell classification of the 30-unit matrix under two precision criteria:
   pooled precision (primary, as in results/a8/decision_table.csv) and median per-donor
   precision.  Counts per cell, the units in the pass_fail cell under each criterion, and
   the number of units whose cell changes between criteria (review M2).
2. Leave-one-rule-out sensitivity of the pass_fail cell under both criteria (drop ruleB,
   drop COL1A1, drop both) (review M2).
3. Pooled recall of the local ruleA and of CellTypist in the three paired-comparison cohorts
   (lung and colon from the per-donor files; pancreas from a7b_model_comparison.csv), plus
   the adult-model recall and supporting fields (review M1).

Inputs (frozen): results/a6/{summary_pooled_plus,summary_medians_plus,rho_comp_plus}.csv,
results/a7/celltypist_{01ff5cf0,05a8c945}.csv, results/a7_adult/a7b_model_comparison.csv.
Output: results/v37_review/review_v40_support.csv (metric, value, note).
Usage: python code/a22_review_v40_support.py
"""
import csv
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "v37_review" / "review_v40_support.csv"

RHO_LINE = 0.85
PREC_LINE = 0.60


def read(rel):
    with open(RES / rel, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def keyed(rows):
    return {(r["dataset"], r["rule"]): r for r in rows}


def cell(rho, prec):
    return ("pass" if rho >= RHO_LINE else "fail") + "_" + ("pass" if prec >= PREC_LINE else "fail")


def main():
    pooled = keyed(read("a6/summary_pooled_plus.csv"))
    med = keyed(read("a6/summary_medians_plus.csv"))
    rho = keyed(read("a6/rho_comp_plus.csv"))
    keys = list(pooled)
    assert len(keys) == 30 and len(med) == 30 and len(rho) == 30

    def classify(k, criterion):
        r = float(rho[k]["rho_endpoint"])
        p = float(pooled[k]["precision_pooled"]) if criterion == "pooled" else float(med[k]["P_median"])
        return cell(r, p), r, p

    rows = []
    for crit in ("pooled", "median"):
        c = Counter(classify(k, crit)[0] for k in keys)
        for cell_name in ("pass_pass", "pass_fail", "fail_pass", "fail_fail"):
            rows.append(("%s_%s_n" % (crit, cell_name), c[cell_name],
                         "%s criterion: number of units in cell %s" % (crit, cell_name)))
        if crit == "median":
            for k in keys:
                cl, r, p = classify(k, crit)
                if cl == "pass_fail":
                    ds, ru = k
                    tag = {"GSE176078": "gse176078", "CZI_TNBC101": "czi_tnbc101"}.get(ds, ds)
                    rows.append(("median_pass_fail_%s_%s_precision" % (tag, ru.lower()), round(p, 4),
                                 "median-precision criterion: %s %s median precision" % (ds, ru)))
                    rows.append(("median_pass_fail_%s_%s_rho" % (tag, ru.lower()), round(r, 4),
                                 "median-precision criterion: %s %s endpoint rho" % (ds, ru)))
    diff = sum(1 for k in keys if classify(k, "pooled")[0] != classify(k, "median")[0])
    rows.append(("criterion_discordant_units", diff,
                 "units whose four-cell classification differs between pooled and median criteria"))

    # the second pooled pass_fail unit (the first, pancreas ruleB, is F42/F43)
    cl, r, p = classify(("GSE176078", "markerCOL1A1"), "pooled")
    assert cl == "pass_fail"
    rows.append(("pooled_pass_fail_gse176078_col1a1_rho", round(r, 4),
                 "pooled criterion: GSE176078 COL1A1 endpoint rho"))
    rows.append(("pooled_pass_fail_gse176078_col1a1_precision", round(p, 4),
                 "pooled criterion: GSE176078 COL1A1 pooled precision"))

    # leave-one-rule-out (counts of pass_fail units)
    for name, drop, crit in [
        ("loo_drop_ruleB_pass_fail", {"ruleB"}, "pooled"),
        ("loo_drop_col1a1_pass_fail", {"markerCOL1A1"}, "pooled"),
        ("loo_drop_both_pass_fail", {"ruleB", "markerCOL1A1"}, "pooled"),
        ("loo_drop_both_median_pass_fail", {"ruleB", "markerCOL1A1"}, "median"),
    ]:
        ks = [k for k in keys if k[1] not in drop]
        n = sum(1 for k in ks if classify(k, crit)[0] == "pass_fail")
        rows.append((name, n, "pass_fail units after dropping %s (%s criterion; %d units)" %
                     (",".join(sorted(drop)), crit, len(ks))))

    # CellTypist recall in lung and colon, from the per-donor files
    for ds, tag, f in [("01ff5cf0", "lung", "a7/celltypist_01ff5cf0.csv"),
                       ("05a8c945", "colon", "a7/celltypist_05a8c945.csv")]:
        d = [r for r in read(f) if r.get("status") == "ok"]
        A = sum(float(r["n_fib_author"]) for r in d)
        C = sum(float(r["n_fib_celltypist"]) for r in d)
        CI = sum(float(r["n_inter_celltypist"]) for r in d)
        B = sum(float(r["n_fib_ruleA"]) for r in d)
        BI = sum(float(r["n_inter_ruleA"]) for r in d)
        rows.append(("%s_celltypist_recall" % tag, round(CI / A, 4),
                     "%s CellTypist pooled recall (%d donors)" % (tag, len(d))))
        rows.append(("%s_celltypist_precision" % tag, round(CI / C, 4),
                     "%s CellTypist pooled precision (%d donors)" % (tag, len(d))))
        rows.append(("%s_ruleA_recall" % tag, round(BI / A, 4),
                     "%s local ruleA pooled recall (%d donors)" % (tag, len(d))))

    # pancreas adult-model grid (own donor sets), a7b_model_comparison.csv
    a7b = {r["key"]: r for r in read("a7_adult/a7b_model_comparison.csv") if r["set"] == "own"}
    for key, tag in [("AdultFasolino", "adult_fasolino"), ("AdultTosti", "adult_tosti"),
                     ("AdultMuraro", "adult_muraro"), ("AdultCombined", "adult_combined"),
                     ("Fetal", "fetal")]:
        r = a7b[key]
        rows.append(("%s_pairs" % tag, int(float(r["n_pairs"])),
                     "%s: number of pairs entering rho" % key))
        rows.append(("%s_recall" % tag, round(float(r["recallC"]), 4),
                     "%s: pooled recall of CellTypist" % key))
    rows.append(("adult_tosti_precision", round(float(a7b["AdultTosti"]["precC"]), 4),
                 "AdultTosti: pooled precision of CellTypist"))
    rows.append(("adult_muraro_rho", round(float(a7b["AdultMuraro"]["rho_AC"]), 4),
                 "AdultMuraro: rho(author, CellTypist)"))
    rows.append(("adult_muraro_called", int(float(a7b["AdultMuraro"]["calledC"])),
                 "AdultMuraro: number of cells called by CellTypist"))

    # pancreas ruleA recall over the 19 evaluated donors, from the combined-model per-donor file
    d = [r for r in read("a7_adult/combined/celltypist_31f657dc.csv") if r.get("status") == "ok"]
    Ar = sum(float(r["n_fib_author"]) for r in d)
    BIr = sum(float(r["n_inter_ruleA"]) for r in d)
    rows.append(("pancreas_ruleA_recall", round(BIr / Ar, 4),
                 "31f657dc local ruleA pooled recall (%d donors)" % len(d)))

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value", "note"])
        for r in rows:
            w.writerow(r)
    d = {r[0]: r[1] for r in rows}

    # self-checks against the review's independent numbers and the frozen tables
    assert d["pooled_pass_fail_n"] == 2 and d["pooled_pass_pass_n"] == 18
    assert d["median_pass_fail_n"] == 3 and d["median_pass_pass_n"] == 17
    assert d["criterion_discordant_units"] == 5
    assert abs(d["pooled_pass_fail_gse176078_col1a1_precision"] - 0.5393) < 1e-4
    assert d["loo_drop_ruleB_pass_fail"] == 1
    assert d["loo_drop_col1a1_pass_fail"] == 1
    assert d["loo_drop_both_pass_fail"] == 0
    assert d["loo_drop_both_median_pass_fail"] == 1
    assert round(d["lung_celltypist_recall"], 3) == 0.822
    assert round(d["colon_celltypist_recall"], 3) == 0.733
    assert round(d["colon_celltypist_precision"], 3) == 0.965
    assert round(d["pancreas_ruleA_recall"], 3) == 0.774
    print(f"[a22] wrote {OUT} ({len(rows)} rows)")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
