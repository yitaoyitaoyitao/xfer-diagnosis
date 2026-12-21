#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Per-donor yield against reference-defined abundance in the two non-CAF datasets (v37, 2026-12-21).

For each retained donor, yield = called / author and reference abundance = author / N
(author-annotated target cells as a fraction of all cells).  The table records the range of
yield and its Spearman rank correlation with reference-defined abundance, per unit, using
the frozen lineage-2 per-donor gate tables.
Inputs: results/lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv, results/lineage2/OneK1K/gate_per_donor.csv
Output: results/v37_review/non_caf_yield_abundance.csv (10 rows).
Usage: python code/a20_non_caf_yield_abundance.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = RES / "v37_review" / "non_caf_yield_abundance.csv"


def read(rel):
    with open(RES / rel, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def rank(v):
    idx = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(idx):
        j = i
        while j + 1 < len(idx) and v[idx[j + 1]] == v[idx[i]]:
            j += 1
        avg = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            r[idx[k]] = avg
        i = j + 1
    return r


def spearman(x, y):
    rx, ry = rank(x), rank(y)
    n = len(x)
    mx = sum(rx) / n
    my = sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    den = (sum((a - mx) ** 2 for a in rx) * sum((b - my) ** 2 for b in ry)) ** 0.5
    return num / den


def median(v):
    s = sorted(v)
    n = len(s)
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def main():
    rows = []
    for rel, ds in [("lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv", "KPMP_scRNA_v1.5"),
                    ("lineage2/OneK1K/gate_per_donor.csv", "OneK1K")]:
        tab = read(rel)
        for rule in ["ruleA", "ruleB", "ruleC", "ruleD", "ruleE"]:
            xs, ys = [], []
            for r in tab:
                try:
                    N = float(r["n_cells"])
                    a = float(r[f"{rule}_author"])
                    c = float(r[f"{rule}_called"])
                except (KeyError, TypeError, ValueError):
                    continue
                if a <= 0 or N <= 0:
                    continue
                xs.append(a / N)
                ys.append(c / a)
            rows.append(dict(dataset=ds, rule=rule, n_donors=len(ys),
                             yield_min=min(ys), yield_median=median(ys), yield_max=max(ys),
                             spearman_yield_abundance=spearman(xs, ys)))
    fields = ["dataset", "rule", "n_donors", "yield_min", "yield_median", "yield_max",
              "spearman_yield_abundance"]
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            rr = dict(r)
            for k in ("yield_min", "yield_median", "yield_max", "spearman_yield_abundance"):
                rr[k] = f"{rr[k]:.6f}"
            w.writerow(rr)
    get = lambda ds, rule: next(r for r in rows if r["dataset"] == ds and r["rule"] == rule)
    ka = get("KPMP_scRNA_v1.5", "ruleA")
    assert round(ka["yield_min"], 3) == 0.334 and round(ka["yield_max"], 3) == 0.993
    assert round(ka["spearman_yield_abundance"], 3) == -0.305
    print(f"[a20] wrote {OUT}")
    for r in rows:
        print(f"{r['dataset']:18s} {r['rule']:5s} n={r['n_donors']:4d} yield {r['yield_min']:.3f}-{r['yield_max']:.3f} "
              f"med {r['yield_median']:.3f} rho {r['spearman_yield_abundance']:.3f}")


if __name__ == "__main__":
    main()
