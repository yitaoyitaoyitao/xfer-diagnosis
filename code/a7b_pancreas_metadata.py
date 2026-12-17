#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Write the composition summary of the pancreas cohort (`31f657dc`) from the public h5ad obs.

Why: the cohort was mislabelled "fetal normal" in the manuscript (the word "fetal" came from a
CellTypist model name, not from the data). This script records the facts directly from the
CELLxGENE `obs` table so the v2 text can cite frozen values:

  - n_donors, n_cells
  - age_min / age_max from `development_stage` ("NN-year-old stage")
  - disease_normal_frac from `disease` (all "normal" -> 1.0)
  - n_studies from `Dataset`, n_assays from `assay`

Output: results/a7_adult/pancreas_metadata.csv (single row).

Usage:
  python code/a7b_pancreas_metadata.py --root .tmp_cxg/allraw/31f657dc.h5ad \
      --out results/a7_adult/pancreas_metadata.csv
"""
import argparse
import csv
import re

import h5py
import numpy as np


def _col(obs, key):
    g = obs[key]
    if isinstance(g, h5py.Group):                      # categorical
        cats = [c.decode() if isinstance(c, bytes) else str(c) for c in g["categories"][:]]
        codes = g["codes"][:]
        return np.array([cats[c] if c >= 0 else "NA" for c in codes])
    v = g[:]
    return np.array([x.decode() if isinstance(x, bytes) else str(x) for x in v])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".tmp_cxg/allraw/31f657dc.h5ad")
    ap.add_argument("--out", default="results/a7_adult/pancreas_metadata.csv")
    args = ap.parse_args()

    with h5py.File(args.root, "r") as f:
        obs = f["obs"]
        donor = _col(obs, "donor_id")
        stage = _col(obs, "development_stage")
        disease = _col(obs, "disease")
        dataset = _col(obs, "Dataset")
        assay = _col(obs, "assay")
        n_cells = len(donor)

    ages = sorted({int(m.group(1)) for s in np.unique(stage)
                   if (m := re.match(r"(\d+)-year-old", str(s)))})
    assert ages, "could not parse development_stage"
    n_donors = len(np.unique(donor))
    normal_frac = float((disease == "normal").mean())
    studies = sorted({str(x) for x in np.unique(dataset)})
    assays = sorted({str(x) for x in np.unique(assay)})

    row = {
        "dataset": "31f657dc",
        "n_cells": n_cells,
        "n_donors": n_donors,
        "age_min": ages[0],
        "age_max": ages[-1],
        "disease_normal_frac": round(normal_frac, 6),
        "n_studies": len(studies),
        "n_assays": len(assays),
        "studies": "|".join(studies),
        "assays": "|".join(assays),
    }
    with open(args.out, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(row))
        w.writeheader()
        w.writerow(row)
    print(row)


if __name__ == "__main__":
    main()
