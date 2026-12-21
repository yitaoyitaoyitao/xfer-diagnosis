#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Inclusion-exclusion lower bounds on TP from three observed counts (v37, 2026-12-21).

For every donor i, TP_i >= called_i + author_i - N_i, where N_i is the total number of
cells in the sample.  The bound is taken as max(0, .) and summed over the donors retained
in each dataset-by-rule unit:

    LB_TP = sum_i max(0, called_i + author_i - N_i)
    precision >= LB_TP / sum_i called_i
    recall    >= LB_TP / sum_i author_i

Also records the pooled form max(0, sum called + sum author - sum N), which is zero in the
30 fibroblast/CAF units.  Inputs are frozen per-donor tables only:
  results/a6/gate_per_donor_all_plus.csv                 (30 fibroblast/CAF units)
  results/lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv    (5 kidney epithelium units)
  results/lineage2/OneK1K/gate_per_donor.csv             (5 PBMC T-cell units)
Output: results/v37_review/inclusion_exclusion_bounds.csv (40 rows).
Usage: python code/a17_inclusion_exclusion_bounds.py
"""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUTDIR = RES / "v37_review"


def read(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def main():
    OUTDIR.mkdir(parents=True, exist_ok=True)
    rows = []

    # ---- 30 fibroblast/CAF units
    main = read(RES / "a6" / "gate_per_donor_all_plus.csv")
    rules_main = [("ruleA", "ruleA"), ("ruleB", "ruleB"), ("ruleC", "ruleC"),
                  ("markerCOL1A1", "markerCOL1A1"), ("markerPDGFRA", "markerPDGFRA")]
    acc = {}
    for r in main:
        N = fnum(r.get("n_cells"))
        if N is None:
            continue
        for rule, col in rules_main:
            c = fnum(r.get(f"{col}_called"))
            a = fnum(r.get(f"{col}_author"))
            t = fnum(r.get(f"{col}_tp"))
            if c is None or a is None or t is None:
                continue
            d = acc.setdefault((r["dataset"], rule), dict(panel="caf", n_donors=0, n_cells=0.0,
                                                          called=0.0, author=0.0, tp=0.0, lb_tp=0.0))
            d["n_donors"] += 1
            d["n_cells"] += N
            d["called"] += c
            d["author"] += a
            d["tp"] += t
            d["lb_tp"] += max(0.0, c + a - N)
    for (ds, rule), d in sorted(acc.items()):
        rows.append(dict(panel=d["panel"], dataset=ds, rule=rule, n_donors=d["n_donors"],
                         n_cells=d["n_cells"], called=d["called"], author=d["author"], tp=d["tp"],
                         lb_tp=d["lb_tp"],
                         lb_precision=d["lb_tp"] / d["called"] if d["called"] else 0.0,
                         lb_recall=d["lb_tp"] / d["author"] if d["author"] else 0.0,
                         pooled_lb_tp=max(0.0, d["called"] + d["author"] - d["n_cells"]),
                         positive=1 if d["lb_tp"] > 0 else 0))

    # ---- 10 non-CAF units
    for rel, ds in [("lineage2/KPMP_scRNA_v1.5/gate_per_donor.csv", "KPMP_scRNA_v1.5"),
                    ("lineage2/OneK1K/gate_per_donor.csv", "OneK1K")]:
        tab = read(RES / rel)
        for rule in ["ruleA", "ruleB", "ruleC", "ruleD", "ruleE"]:
            d = dict(panel="non_caf", n_donors=0, n_cells=0.0, called=0.0, author=0.0, tp=0.0, lb_tp=0.0)
            for r in tab:
                N = fnum(r.get("n_cells"))
                c = fnum(r.get(f"{rule}_called"))
                a = fnum(r.get(f"{rule}_author"))
                t = fnum(r.get(f"{rule}_tp"))
                if None in (N, c, a, t):
                    continue
                d["n_donors"] += 1
                d["n_cells"] += N
                d["called"] += c
                d["author"] += a
                d["tp"] += t
                d["lb_tp"] += max(0.0, c + a - N)
            rows.append(dict(panel=d["panel"], dataset=ds, rule=rule, n_donors=d["n_donors"],
                             n_cells=d["n_cells"], called=d["called"], author=d["author"], tp=d["tp"],
                             lb_tp=d["lb_tp"],
                             lb_precision=d["lb_tp"] / d["called"] if d["called"] else 0.0,
                             lb_recall=d["lb_tp"] / d["author"] if d["author"] else 0.0,
                             pooled_lb_tp=max(0.0, d["called"] + d["author"] - d["n_cells"]),
                             positive=1 if d["lb_tp"] > 0 else 0))

    fields = ["panel", "dataset", "rule", "n_donors", "n_cells", "called", "author", "tp",
              "lb_tp", "lb_precision", "lb_recall", "pooled_lb_tp", "positive"]
    out = OUTDIR / "inclusion_exclusion_bounds.csv"
    with open(out, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for r in rows:
            rr = dict(r)
            for k in ("n_cells", "called", "author", "tp", "lb_tp"):
                rr[k] = f"{rr[k]:.0f}"
            for k in ("lb_precision", "lb_recall"):
                rr[k] = f"{rr[k]:.6f}"
            rr["pooled_lb_tp"] = f"{rr['pooled_lb_tp']:.0f}"
            w.writerow(rr)

    # self-checks
    caf = [r for r in rows if r["panel"] == "caf"]
    non = [r for r in rows if r["panel"] == "non_caf"]
    assert len(caf) == 30 and len(non) == 10
    assert all(r["pooled_lb_tp"] == 0 for r in caf), "pooled bound not zero in a CAF unit"
    assert sum(r["positive"] for r in non) == 10
    # expected anchors quoted in the manuscript
    get = lambda ds, rule: next(r for r in rows if r["dataset"] == ds and r["rule"] == rule)
    ka = get("KPMP_scRNA_v1.5", "ruleA")
    pc = get("OneK1K", "ruleC")
    assert int(ka["lb_tp"]) == 58961 and round(ka["lb_precision"], 3) == 0.531 and round(ka["lb_recall"], 3) == 0.358
    assert int(pc["lb_tp"]) == 812318 and round(pc["lb_precision"], 3) == 0.691 and round(pc["lb_recall"], 3) == 0.923
    # summary table (metrics used in the text)
    caf = [r for r in rows if r["panel"] == "caf"]
    non = [r for r in rows if r["panel"] == "non_caf"]
    get = lambda panel, ds, rule: next(r for r in rows if r["panel"] == panel and r["dataset"] == ds and r["rule"] == rule)
    ka = get("non_caf", "KPMP_scRNA_v1.5", "ruleA")
    pc = get("non_caf", "OneK1K", "ruleC")
    sm = [
        ("caf_units", 30, "fibroblast/CAF dataset-by-rule units"),
        ("caf_positive_units", sum(r["positive"] for r in caf), "CAF units with LB_TP > 0 (per-donor sum)"),
        ("caf_pooled_bound_zero_units", sum(1 for r in caf if r["pooled_lb_tp"] == 0), "CAF units with pooled LB_TP = 0"),
        ("caf_max_lb_precision", round(max(r["lb_precision"] for r in caf), 6), "largest per-donor LB precision in the CAF matrix"),
        ("noncaf_units", 10, "non-CAF dataset-by-rule units"),
        ("noncaf_positive_units", sum(r["positive"] for r in non), "non-CAF units with LB_TP > 0"),
        ("noncaf_min_lb_precision", round(min(r["lb_precision"] for r in non), 6), "smallest per-donor LB precision among non-CAF units"),
        ("kidney_ruleA_lb_tp", int(ka["lb_tp"]), "kidney ruleA LB_TP summed over donors"),
        ("kidney_ruleA_lb_precision", round(ka["lb_precision"], 6), "kidney ruleA LB precision"),
        ("kidney_ruleA_lb_recall", round(ka["lb_recall"], 6), "kidney ruleA LB recall"),
        ("pbmc_ruleC_lb_tp", int(pc["lb_tp"]), "PBMC ruleC LB_TP summed over donors"),
        ("pbmc_ruleC_lb_precision", round(pc["lb_precision"], 6), "PBMC ruleC LB precision"),
        ("pbmc_ruleC_lb_recall", round(pc["lb_recall"], 6), "PBMC ruleC LB recall"),
    ]
    sout = OUTDIR / "inclusion_exclusion_summary.csv"
    with open(sout, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["metric", "value", "note"])
        for r in sm:
            w.writerow(r)
    print(f"[a17] wrote {sout} rows={len(sm)}")
    print(f"[a17] wrote {out} rows={len(rows)}")
    print(f"[a17] CAF positive-bound units = {sum(r['positive'] for r in caf)}; max lb_precision = {max(r['lb_precision'] for r in caf):.6f}")
    print(f"[a17] non-CAF positive units = {sum(r['positive'] for r in non)}; min lb_precision = {min(r['lb_precision'] for r in non):.6f}")
    print(f"[a17] kidney ruleA TP>={int(ka['lb_tp'])} prec>={ka['lb_precision']:.3f} rec>={ka['lb_recall']:.3f}")
    print(f"[a17] PBMC ruleC TP>={int(pc['lb_tp'])} prec>={pc['lb_precision']:.3f} rec>={pc['lb_recall']:.3f}")
    top = max(caf, key=lambda r: r["lb_precision"])
    print(f"[a17] max CAF bound: {top['dataset']} {top['rule']} lb_precision={top['lb_precision']:.6f} lb_tp={int(top['lb_tp'])}")


if __name__ == "__main__":
    main()
