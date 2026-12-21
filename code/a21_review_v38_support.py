#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Support values for the v38 third-party review (2026-12-21).

Three small quantities requested or implied by the review, all computed from frozen inputs:

1. SFRP4 rho-precision association after excluding the label-using ruleC (24 units), to
   complement the COL4A1 version in a19 (review 3.2: "not a precondition, but more complete").
2. Domain shares in kidney ruleA (called_i / N_i and author_i / N_i, pooled over donors) and
   the number of donors with called_i + author_i > N_i.  These are the counterexample to the
   wording "both domains nearly exhaust a sample": neither domain alone exhausts the sample,
   but their counts sum past the donor total (review M3).
3. PBMC ruleC domain shares, for the parallel illustration.

Inputs (frozen): results/a8/decision_table.csv, results/lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv,
results/lineage2/OneK1K/gate_per_donor.csv.
Output: results/v37_review/review_v38_support.csv (metric, value, note).
Usage: python code/a21_review_v38_support.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "v37_review" / "review_v38_support.csv"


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


def rank(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and v[order[j + 1]] == v[order[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[order[k]] = avg
        i = j + 1
    return r


def spearman(x, y):
    return pearson(rank(x), rank(y))


def shares(rows, rule):
    d = [r for r in rows if r["n_cells"] and r[rule + "_called"] != "" and r[rule + "_author"] != ""]
    n = sum(float(r["n_cells"]) for r in d)
    c = sum(float(r[rule + "_called"]) for r in d)
    a = sum(float(r[rule + "_author"]) for r in d)
    over = sum(1 for r in d if float(r[rule + "_called"]) + float(r[rule + "_author"]) > float(r["n_cells"]))
    return len(d), n, c, a, over


def main():
    dt = read("a8/decision_table.csv")
    assert len(dt) == 30
    sub = [r for r in dt if r["rule"] != "ruleC"]
    assert len(sub) == 24
    rho = [float(r["rho_endpoint"]) for r in sub]
    prec = [float(r["precision_pooled"]) for r in sub]
    pr, sp = pearson(rho, prec), spearman(rho, prec)

    kp = read("lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv")
    pb = read("lineage2/OneK1K/gate_per_donor.csv")
    kn, kN, kc, ka, kover = shares(kp, "ruleA")
    pn, pN, pc, pa, pover = shares(pb, "ruleC")
    assert kn == 73 and pn == 975

    rows = [
        ("sfrp4_pearson_without_ruleC", round(pr, 4), "Pearson rho(SFRP4) vs pooled precision, 24 units without ruleC"),
        ("sfrp4_spearman_without_ruleC", round(sp, 4), "Spearman rho(SFRP4) vs pooled precision, same 24 units"),
        ("kidney_ruleA_called_share", round(kc / kN, 4), "kidney ruleA: sum called / sum N across donors"),
        ("kidney_ruleA_author_share", round(ka / kN, 4), "kidney ruleA: sum author / sum N across donors"),
        ("kidney_ruleA_donors_over_parity", kover, "kidney ruleA donors with called_i + author_i > N_i (of %d)" % kn),
        ("pbmc_ruleC_called_share", round(pc / pN, 4), "PBMC ruleC: sum called / sum N across donors"),
        ("pbmc_ruleC_author_share", round(pa / pN, 4), "PBMC ruleC: sum author / sum N across donors"),
        ("pbmc_ruleC_donors_over_parity", pover, "PBMC ruleC donors with called_i + author_i > N_i (of %d)" % pn),
    ]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value", "note"])
        for r in rows:
            w.writerow(r)
    d = dict((r[0], r[1]) for r in rows)
    # self-checks against the review's independent numbers
    assert round(d["sfrp4_pearson_without_ruleC"], 3) == 0.195
    assert round(d["sfrp4_spearman_without_ruleC"], 3) == 0.061
    assert round(d["kidney_ruleA_called_share"], 3) == 0.505
    assert round(d["kidney_ruleA_author_share"], 3) == 0.75
    assert d["kidney_ruleA_donors_over_parity"] == 63
    print(f"[a21] wrote {OUT}")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
