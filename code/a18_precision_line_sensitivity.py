#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Sensitivity of the four-cell decision tally to the pooled-precision line (v37, 2026-12-21).

The rho line is fixed at 0.85; the precision line is moved over 0.50-0.70 in steps of 0.05.
Input: results/a8/decision_table.csv (30 dataset-by-rule units, endpoint definition).
Output: results/v37_review/precision_line_sensitivity.csv (5 rows).
Usage: python code/a18_precision_line_sensitivity.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "v37_review" / "precision_line_sensitivity.csv"
RHO_LINE = 0.85


def main():
    with open(RES / "a8" / "decision_table.csv", encoding="utf-8-sig", newline="") as fh:
        dt = list(csv.DictReader(fh))
    assert len(dt) == 30
    rows = []
    for thr in [0.50, 0.55, 0.60, 0.65, 0.70]:
        pp = pf = fp = ff = 0
        for r in dt:
            rho = float(r["rho_endpoint"])
            prec = float(r["precision_pooled"])
            if rho >= RHO_LINE:
                if prec >= thr:
                    pp += 1
                else:
                    pf += 1
            else:
                if prec >= thr:
                    fp += 1
                else:
                    ff += 1
        rows.append(dict(threshold=f"{thr:.2f}", rho_pass_n=pp + pf, pass_pass_n=pp,
                         pass_fail_n=pf, fail_pass_n=fp, fail_fail_n=ff))
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    by = {r["threshold"]: r for r in rows}
    assert by["0.60"]["pass_pass_n"] == 18 and by["0.60"]["pass_fail_n"] == 2
    assert by["0.50"]["pass_pass_n"] == 19 and by["0.50"]["pass_fail_n"] == 1
    assert by["0.70"]["pass_pass_n"] == 15 and by["0.70"]["pass_fail_n"] == 5
    print(f"[a18] wrote {OUT}")
    for r in rows:
        print(r)


if __name__ == "__main__":
    main()
