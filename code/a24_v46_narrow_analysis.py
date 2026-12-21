#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""v46: summarize the narrower fibroblast/CAF-only reference run.

Input : results/v46_narrow/gate_per_donor.csv  (from a5_gate.py with
        --truth-regex "fibroblast|fibro|myofibroblast|caf"; 01ff5cf0, 31f657dc,
        05a8c945 restricted to donors with >=20 narrow-reference cells, >=100 non-target cells).
Output: results/v46_narrow/narrow_units.csv        per dataset x rule unit (endpoint + compartment-share rho, pooled precision/recall/ratio, decisions)
        results/v46_narrow/narrow_summary.csv      per dataset and overall 2x2 decision counts
        results/v46_narrow/narrow_vs_broad.csv     broad-reference units joined to narrow units for the three CELLxGENE cohorts

Pure Python statistics, same definitions as a6_rho_comp.py / a6_merge_units.py:
  endpoint rho       : Spearman(sfrp4_frac1_<rule>, sfrp4_frac1_author) on donors where both defined
  compartment-share  : Spearman(called/N, author/N) on all status==ok donors with N>0, author>0
  thresholds         : rho >= 0.85, pooled precision >= 0.60 (working lines; a24 does not redefine them)
"""
import csv
import math
import os
from collections import OrderedDict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "results", "v46_narrow")
BROAD = os.path.join(ROOT, "results", "a6")

RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
RULE_NAMES = {
    "ruleA": "cell-level score rule",
    "ruleB": "cluster-level score rule",
    "ruleC": "reference-informed cluster rule",
    "markerCOL1A1": "single-marker COL1A1 rule",
    "markerPDGFRA": "single-marker PDGFRA rule",
}
RHO_PASS = 0.85
PREC_PASS = 0.60


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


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
    mx, my = sum(x) / n, sum(y) / n
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    if sx == 0 or sy == 0:
        return float("nan")
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / (sx * sy)


def spearman(x, y):
    return _pearson(_rank(x), _rank(y))


def load(path):
    with open(path, encoding="utf-8-sig", newline="") as fh:
        return list(csv.DictReader(fh))


def dump(path, rows):
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(path, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def cell(rho_pass, prec_pass):
    a = "above" if rho_pass else "below"
    b = "above" if prec_pass else "below"
    return f"{a} / {b}"


def main():
    rows = load(os.path.join(OUT, "gate_per_donor.csv"))
    ok = [r for r in rows if r.get("status") == "ok"]
    datasets = sorted({r["dataset"] for r in rows})

    # donors skipped / present per dataset (for the 31f657dc zero-narrow-reference record)
    ds_meta = []
    for ds in datasets:
        sub_all = [r for r in rows if r["dataset"] == ds]
        sub_ok = [r for r in sub_all if r.get("status") == "ok"]
        ds_meta.append({
            "dataset": ds, "n_donors_screened": len(sub_all),
            "n_donors_retained": len(sub_ok),
            "n_reference_cells_narrow": sum(int(num(r.get("n_fib_author")) or 0) for r in sub_all),
        })

    units = []
    for ds in datasets:
        sub = [r for r in ok if r["dataset"] == ds]
        for rule in RULES:
            pairs, comp_pairs = [], []
            # pooled counts use all retained donors with this rule's counts (same as summary_pooled_plus)
            tp = called = author = 0
            n_called_ok = 0
            n_zero = 0
            for r in sub:
                N = num(r.get("n_cells"))
                c = num(r.get(f"{rule}_called"))
                a = num(r.get("n_fib_author"))
                t = num(r.get(f"{rule}_tp"))
                if c is not None:
                    n_called_ok += 1
                    if c == 0:
                        n_zero += 1
                if None not in (c, a, t):
                    tp += t
                    called += c
                    author += a
                if None in (N, c, a) or N <= 0 or a <= 0:
                    continue
                comp_pairs.append((c / N, a / N))
                ea, er = num(r.get("sfrp4_frac1_author")), num(r.get(f"sfrp4_frac1_{rule}"))
                if ea is None or er is None:
                    continue
                pairs.append((er, ea))
            prec = tp / called if called else None
            rec = tp / author if author else None
            ratio = called / author if author else None
            rho_e = spearman([p[0] for p in pairs], [p[1] for p in pairs]) if len(pairs) >= 4 else None
            rho_c = spearman([p[0] for p in comp_pairs], [p[1] for p in comp_pairs]) if len(comp_pairs) >= 4 else None
            if rho_e is None:
                continue
            pe = int(rho_e >= RHO_PASS)
            pc = int(prec is not None and prec >= PREC_PASS)
            cc = int(rho_c is not None and rho_c >= RHO_PASS)
            units.append({
                "dataset": ds, "rule": rule, "rule_name": RULE_NAMES[rule],
                "n_donors": len(pairs), "n_donors_comp": len(comp_pairs),
                "n_donors_called_defined": n_called_ok, "donors_called_zero": n_zero,
                "tp": int(tp), "called": int(called), "author": int(author),
                "precision_pooled": round(prec, 4) if prec is not None else "",
                "recall_pooled": round(rec, 4) if rec is not None else "",
                "ratio_pooled": round(ratio, 3) if ratio is not None else "",
                "rho_endpoint": round(rho_e, 4) if rho_e is not None else "",
                "rho_comp": round(rho_c, 4) if rho_c is not None else "",
                "pass_rho_endpoint": pe if rho_e is not None else "",
                "pass_precision": pc if prec is not None else "",
                "pass_rho_comp": cc if rho_c is not None else "",
                "cell_endpoint": cell(bool(pe), bool(pc)) if prec is not None else "",
                "cell_comp": cell(bool(cc), bool(pc)) if (prec is not None and rho_c is not None) else "",
            })

    # summary counts
    def summarize(label, sub):
        e_cells = [u["cell_endpoint"] for u in sub]
        c_cells = [u["cell_comp"] for u in sub]
        re = [u["rho_endpoint"] for u in sub if u["rho_endpoint"] != ""]
        rc = [u["rho_comp"] for u in sub if u["rho_comp"] != ""]
        pp = [u["precision_pooled"] for u in sub if u["precision_pooled"] != ""]
        return {
            "dataset": label, "n_units": len(sub),
            "n_endpoint_rho_pass": sum(u["pass_rho_endpoint"] == 1 for u in sub),
            "n_precision_pass": sum(u["pass_precision"] == 1 for u in sub),
            "n_both": sum(c == "above / above" for c in e_cells),
            "n_rho_only": sum(c == "above / below" for c in e_cells),
            "n_precision_only": sum(c == "below / above" for c in e_cells),
            "n_neither": sum(c == "below / below" for c in e_cells),
            "n_comp_both": sum(c == "above / above" for c in c_cells),
            "n_comp_rho_only": sum(c == "above / below" for c in c_cells),
            "n_comp_precision_only": sum(c == "below / above" for c in c_cells),
            "n_comp_neither": sum(c == "below / below" for c in c_cells),
            "rho_endpoint_min": min(re) if re else "", "rho_endpoint_max": max(re) if re else "",
            "rho_comp_min": min(rc) if rc else "", "rho_comp_max": max(rc) if rc else "",
            "precision_min": min(pp) if pp else "", "precision_max": max(pp) if pp else "",
        }

    summary = [summarize(ds, [u for u in units if u["dataset"] == ds]) for ds in datasets]
    summary.append(summarize("ALL", units))

    # broad vs narrow join through a6 broad outputs (only 3 CELLxGENE datasets present)
    broad_p = {}
    for r in load(os.path.join(BROAD, "summary_pooled_plus.csv")):
        if r["dataset"] in ("01ff5cf0", "05a8c945", "31f657dc"):
            broad_p[(r["dataset"], r["rule"])] = r
    broad_r = {}
    for r in load(os.path.join(BROAD, "rho_comp_plus.csv")):
        if r["dataset"] in ("01ff5cf0", "05a8c945", "31f657dc"):
            broad_r[(r["dataset"], r["rule"])] = r
    vs = []
    for (ds, rule) in sorted(set(broad_p) | {(u["dataset"], u["rule"]) for u in units}):
        bp, br = broad_p.get((ds, rule)), broad_r.get((ds, rule))
        nu = next((u for u in units if u["dataset"] == ds and u["rule"] == rule), None)
        vs.append({
            "dataset": ds, "rule": rule, "rule_name": RULE_NAMES[rule],
            "n_donors_broad": br["n_donors"] if br else "",
            "n_donors_narrow": nu["n_donors"] if nu else 0,
            "rho_endpoint_broad": br["rho_endpoint"] if br else "",
            "rho_endpoint_narrow": nu["rho_endpoint"] if nu else "",
            "rho_comp_broad": br["rho_comp"] if br else "",
            "rho_comp_narrow": nu["rho_comp"] if nu else "",
            "precision_pooled_broad": bp["precision_pooled"] if bp else "",
            "precision_pooled_narrow": nu["precision_pooled"] if nu else "",
            "recall_pooled_broad": bp["recall_pooled"] if bp else "",
            "recall_pooled_narrow": nu["recall_pooled"] if nu else "",
            "ratio_pooled_broad": bp["ratio_pooled"] if bp else "",
            "ratio_pooled_narrow": nu["ratio_pooled"] if nu else "",
            "pass_endpoint_broad": br["pass_endpoint"] if br else "",
            "pass_endpoint_narrow": nu["pass_rho_endpoint"] if nu else "",
            "pass_precision_broad": int(float(bp["precision_pooled"]) >= PREC_PASS) if bp and bp["precision_pooled"] != "" else "",
            "pass_precision_narrow": nu["pass_precision"] if nu else "",
        })

    dump(os.path.join(OUT, "narrow_units.csv"), units)
    dump(os.path.join(OUT, "narrow_summary.csv"), summary)
    dump(os.path.join(OUT, "narrow_vs_broad.csv"), vs)
    dump(os.path.join(OUT, "narrow_cohort_status.csv"), ds_meta)
    print(f"units={len(units)} datasets={datasets}")
    for s in summary:
        print(s)


if __name__ == "__main__":
    main()
