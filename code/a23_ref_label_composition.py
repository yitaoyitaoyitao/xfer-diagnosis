#!/usr/bin/env python
"""v46: author-label composition of the reference compartment (six cohorts).

Reads the same label column per cohort as the gating code (`a5_gate.py`,
`a6_breast_units.py`) and reports, for the retained (status == ok) donors only:
  - every observed author label, its cell count, donor count, share of all cells,
    whether it enters the broad reference (PAT_FIB) and the narrow reference
    (NARROW_FIB = literal fibroblast/CAF labels only), and its share of the broad
    reference compartment;
  - a per-cohort summary: reference cells, narrow-compatible reference cells and
    the non-fibroblast/CAF (excluded-under-narrow) share.

Runs on lan-ubuntu (raw data live there); outputs to --outdir.
Usage:
  python a23_ref_label_composition.py --root /home/xiutao/E --gate /path/gate_per_donor_all_plus.csv --outdir results/v46_narrow
"""
import argparse
import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd

PAT_FIB = r"fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf"
NARROW_FIB = r"fibroblast|fibro|myofibroblast|caf"
RX_BROAD = re.compile(PAT_FIB, re.I)
RX_NARROW = re.compile(NARROW_FIB, re.I)


def rows_from_counts(dataset, label_counts, label_donor_counts, donor_set):
    """label_counts: {label: n_cells}; label_donor_counts: {label: n_donors_with>=1}."""
    total = sum(label_counts.values())
    ref_total = sum(v for k, v in label_counts.items() if RX_BROAD.search(str(k)))
    out = []
    for lab, n in sorted(label_counts.items(), key=lambda kv: (-kv[1], str(kv[0]))):
        in_ref = bool(RX_BROAD.search(str(lab)))
        in_narrow = bool(RX_NARROW.search(str(lab)))
        out.append({
            "dataset": dataset, "label": str(lab),
            "in_reference": int(in_ref), "narrow_compatible": int(in_narrow),
            "n_cells": int(n), "n_donors_present": int(label_donor_counts.get(lab, 0)),
            "pct_of_all_cells": round(100.0 * n / total, 4) if total else "",
            "pct_of_reference": round(100.0 * n / ref_total, 4) if in_ref and ref_total else "",
        })
    return out, total, ref_total


def summarize(dataset, rows, total, ref_total, n_donors):
    ref_rows = [r for r in rows if r["in_reference"]]
    narrow_cells = sum(r["n_cells"] for r in ref_rows if r["narrow_compatible"])
    nonnarrow = [r["label"] for r in ref_rows if not r["narrow_compatible"]]
    return {
        "dataset": dataset, "n_donors": int(n_donors), "n_cells": int(total),
        "n_reference_cells": int(ref_total),
        "pct_reference_of_all_cells": round(100.0 * ref_total / total, 4) if total else "",
        "n_reference_labels": len(ref_rows),
        "reference_labels": "; ".join(f"{r['label']} ({r['n_cells']})" for r in ref_rows),
        "n_narrow_cells": int(narrow_cells),
        "pct_narrow_of_reference": round(100.0 * narrow_cells / ref_total, 4) if ref_total else "",
        "excluded_under_narrow": "; ".join(nonnarrow),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/xiutao/E")
    ap.add_argument("--gate", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()
    root = Path(args.root)
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    g = pd.read_csv(args.gate, encoding="utf-8-sig")
    ok = g[g["status"] == "ok"]

    comp_rows, summ = [], []

    def add(dataset, label_counts, label_donor_counts, n_donors):
        rows, total, ref_total = rows_from_counts(dataset, label_counts, label_donor_counts, None)
        comp_rows.extend(rows)
        summ.append(summarize(dataset, rows, total, ref_total, n_donors))

    # ---- GSE176078: per-GSM metadata.csv, celltype_major
    donors = sorted(ok[ok.dataset == "GSE176078"]["donor"].astype(str))
    gsms = {d.split(":")[0]: d for d in donors}
    lc, ldc = {}, {}
    for gsm in sorted(gsms):
        f = root / "sfrp4_gse176078" / "data" / "raw" / gsm / "metadata.csv"
        m = pd.read_csv(f, index_col=0)
        vc = m["celltype_major"].astype(str).value_counts()
        for lab, n in vc.items():
            lc[lab] = lc.get(lab, 0) + int(n)
            ldc[lab] = ldc.get(lab, 0) + 1
    add("GSE176078", lc, ldc, len(gsms))

    # ---- GSE198732: meta_live.csv Type, Live_singlet, Sample in retained donors
    donors = set(ok[ok.dataset == "GSE198732"]["donor"].astype(str))
    m = pd.read_csv(root / "sfrp4_normal198732" / "data" / "meta_live.csv", encoding="utf-8-sig")
    m = m[m["Sort"].astype(str) == "Live_singlet"]
    m = m[m["Sample"].astype(str).isin(donors)]
    lc, ldc = {}, {}
    for lab, sub in m.groupby(m["Type"].astype(str)):
        lc[lab] = int(len(sub))
        ldc[lab] = int(sub["Sample"].nunique())
    add("GSE198732", lc, ldc, m["Sample"].nunique())

    # ---- CZI TNBC101: obs cell_type / donor_id (backed)
    import anndata as ad
    donors = set(ok[ok.dataset == "CZI_TNBC101"]["donor"].astype(str))
    a = ad.read_h5ad(root / "sfrp4_tnbc101" / "data" / "tnbc101_czi.h5ad", backed="r")
    obs = a.obs[["donor_id", "cell_type"]].astype(str)
    obs = obs[obs["donor_id"].isin(donors)]
    lc = obs["cell_type"].value_counts().to_dict()
    ldc = obs.groupby("cell_type")["donor_id"].nunique().to_dict()
    a.file.close()
    add("CZI_TNBC101", lc, ldc, obs["donor_id"].nunique())

    # ---- CELLxGENE lung / pancreas / colon: obs cell_type / donor_id (backed)
    files = {
        "01ff5cf0": root / "a5_benchmark" / "raw" / "01ff5cf0.h5ad",
        "31f657dc": root / "a5_benchmark" / "raw" / "31f657dc.h5ad",
        "05a8c945": root / "a5_benchmark" / "raw" / "05a8c945.h5ad",
    }
    for ds, f in files.items():
        donors = set(ok[ok.dataset == ds]["donor"].astype(str))
        a = ad.read_h5ad(f, backed="r")
        obs = a.obs[["donor_id", "cell_type"]].astype(str)
        obs = obs[obs["donor_id"].isin(donors)]
        lc = obs["cell_type"].value_counts().to_dict()
        ldc = obs.groupby("cell_type")["donor_id"].nunique().to_dict()
        a.file.close()
        add(ds, lc, ldc, obs["donor_id"].nunique())

    # write
    p1 = out / "reference_label_composition.csv"
    cols = ["dataset", "label", "in_reference", "narrow_compatible", "n_cells",
            "n_donors_present", "pct_of_all_cells", "pct_of_reference"]
    with open(p1, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(comp_rows)
    p2 = out / "reference_composition_summary.csv"
    cols2 = ["dataset", "n_donors", "n_cells", "n_reference_cells",
             "pct_reference_of_all_cells", "n_reference_labels", "reference_labels",
             "n_narrow_cells", "pct_narrow_of_reference", "excluded_under_narrow"]
    with open(p2, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols2)
        w.writeheader()
        w.writerows(summ)
    print(p1, len(comp_rows), "labels")
    print(p2, len(summ), "cohorts")
    for r in summ:
        print(f"{r['dataset']:12s} donors={r['n_donors']:3d} cells={r['n_cells']:8d} "
              f"ref={r['n_reference_cells']:7d} narrow%={r['pct_narrow_of_reference']} "
              f"excluded=[{r['excluded_under_narrow']}]")


if __name__ == "__main__":
    main()
