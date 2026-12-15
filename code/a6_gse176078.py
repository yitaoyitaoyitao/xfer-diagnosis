#!/usr/bin/env python
"""
GSE176078 专项：作者注释驱动的主实验（不是 reannotation 实验）

为什么要单独一套代码
--------------------
并入主矩阵（A-6）时发现一个边界：`a5_gate.py` 的 5 条规则里有 4 条的**分母来自
作者注释域**（ruleC 的 bulk 参考直接取作者成纤维；单标记规则虽然不取作者域，但
真值口径仍需作者标签），而 GSE176078 的 GEO 表**根本没有逐细胞注释**，作者标签
只以「用作者 CAF 当域再跑一遍门控」的形式存在于 `results_author/`。

这意味着在 176078 上跑「真门控 vs 作者注释」不是同一件事：
  - `truth` = author CAFs ∩ 本地 CAF 群（∩ 是被迫的，因为 celltype_major 覆盖全表）
  - 但这恰好**不影响**我们要的端点：`sfrp4_frac1_author` 是作者 CAF 域内的阳性率，
    与当地门控无关。
  - 它**影响** P/R/ratio：TP 只能取交集，故对 176078 报 P/R 必须声明这是
    「author-anchored」口径，不能与肺/胰腺/结肠的「author-labeled」直接并列。

A-6 的结论因此分两步：
  1. **主矩阵 15 单元**（肺/胰腺/结肠）：作者标签是逐细胞的，P/R/ratio 可比。
  2. **乳腺三队列**：只并入**端点 rho**（不依赖 TP 定义）与**独立成立的门控侧量**
     （called 数、ratio 的可比部分）。P/R 单独成表并标注口径差异。

本脚本只做 176078 的端点侧，输出可直接与 `gate_per_donor_all*.csv` 对齐的
`sfrp4_frac1_author` / `sfrp4_frac1_<rule>` 两列，供 `a6_merge_units.py` 计算 30 单元 rho。

用法：
    python a6_gse176078.py --root /home/xiutao/E/sfrp4_gse176078/data/raw --outdir results/a6
"""

import argparse
import csv
import importlib.util
import json
import re
import sys
import time
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io as sio
import scipy.sparse as sp

PAT_CAF = re.compile(r"caf", re.I)

GSMS = [
    ("GSM5354513", "CID3586"), ("GSM5354514", "CID3838"), ("GSM5354515", "CID3921"),
    ("GSM5354516", "CID3941"), ("GSM5354517", "CID3946"), ("GSM5354518", "CID3948"),
    ("GSM5354519", "CID3963"), ("GSM5354520", "CID4040"), ("GSM5354521", "CID4066"),
    ("GSM5354522", "CID4067"), ("GSM5354523", "CID4290A"), ("GSM5354524", "CID4398"),
    ("GSM5354525", "CID44041"), ("GSM5354526", "CID4461"), ("GSM5354527", "CID4463"),
    ("GSM5354528", "CID4465"), ("GSM5354529", "CID4471"), ("GSM5354530", "CID4495"),
    ("GSM5354531", "CID44971"), ("GSM5354532", "CID44991"), ("GSM5354533", "CID4513"),
    ("GSM5354534", "CID4515"), ("GSM5354535", "CID45171"), ("GSM5354536", "CID4523"),
    ("GSM5354537", "CID4530N"), ("GSM5354538", "CID4535"),
]


def load_a5():
    p = Path(__file__).resolve().parent / "a5_gate.py"
    spec = importlib.util.spec_from_file_location("a5", p)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/xiutao/E/sfrp4_gse176078/data/raw")
    ap.add_argument("--outdir", default="results/a6")
    ap.add_argument("--only", default="")
    ap.add_argument("--min-caf", type=int, default=20)
    args = ap.parse_args()
    root, out = Path(args.root), Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    a5 = load_a5()
    keep = set(x.strip() for x in args.only.split(",") if x.strip())

    rows, t0 = [], time.time()
    for gsm, cid in GSMS:
        if keep and gsm not in keep and cid not in keep:
            continue
        d = root / gsm
        if not (d / "matrix.mtx").exists():
            print(f"  !! {gsm} 缺 matrix.mtx", flush=True)
            continue
        try:
            genes = [l.split("\t")[0].strip() for l in open(d / "genes.tsv") if l.strip()]
            bars = [l.strip() for l in open(d / "barcodes.tsv") if l.strip()]
            X = sio.mmread(str(d / "matrix.mtx")).T.tocsr()
            a = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32),
                           obs=pd.DataFrame(index=bars),
                           var=pd.DataFrame(index=pd.Index(genes).astype(str)))
            a.var_names_make_unique()
            md = pd.read_csv(d / "metadata.csv", index_col=0)
            ann = md["celltype_major"].astype(str).reindex(a.obs_names).fillna("NA")
            a.obs["author"] = ann.to_numpy()

            sc.pp.filter_cells(a, min_genes=200)
            sc.pp.filter_genes(a, min_cells=3)
            a.var["mt"] = a.var_names.str.upper().str.startswith("MT-")
            sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
            a = a[a.obs["pct_counts_mt"] < 20.0].copy()
            n_qc = a.n_obs
            if n_qc < 300:
                rows.append({"dataset": "GSE176078", "donor": f"{gsm}:{cid}", "n_cells": n_qc,
                             "status": "skipped(QC后<300)"})
                continue
            is_caf = PAT_CAF.search
            truth = np.array([bool(is_caf(str(x))) for x in a.obs["author"]])
            n_caf = int(truth.sum())
            if n_caf < args.min_caf:
                rows.append({"dataset": "GSE176078", "donor": f"{gsm}:{cid}", "n_cells": n_qc,
                             "n_caf_author": n_caf,
                             "status": f"skipped(作者CAF {n_caf}<{args.min_caf})"})
                print(f"  [--] {gsm} 作者CAF {n_caf} < {args.min_caf}", flush=True)
                continue

            a.layers["counts"] = a.X.copy()
            sc.pp.normalize_total(a, target_sum=1e4)
            sc.pp.log1p(a)
            a.layers["lognorm"] = a.X.copy()

            used = a5.score_compartments(a)
            ra = a5.rule_a(a)
            rec = {"dataset": "GSE176078", "donor": f"{gsm}:{cid}", "gsm": gsm, "cid": cid,
                   "n_cells": n_qc, "n_caf_author": n_caf,
                   "n_nonfib_author": int((~truth).sum()),
                   "status": "ok",
                   "annotation": "author CAF (celltype_major)",
                   "n_fib_ruleA": int(ra.sum())}
            for k, v in used.items():
                rec[f"genes_{k}"] = v
            for k, v in a5.metrics(ra, truth).items():
                rec[f"ruleA_{k}"] = v
            rec["ruleA_agree_jaccard"] = ""
            if "SFRP4" in a.var_names:
                pos = a5.dense(a[:, "SFRP4"].X) >= 1.0
                rec["sfrp4_frac1_author"] = round(float(pos[truth].mean()), 6)
                rec["sfrp4_frac1_nonfib"] = round(float(pos[~truth].mean()), 6)
                rec["sfrp4_frac1_ruleA"] = round(float(pos[ra].mean()), 6) if ra.sum() else ""
                rec["p_tp_ruleA"] = round(float(pos[ra & truth].mean()), 6) if (ra & truth).sum() else ""
                fp = ra & ~truth
                rec["n_fp_ruleA"] = int(fp.sum())
                rec["q_fp_ruleA"] = round(float(pos[fp].mean()), 6) if fp.sum() else ""
                rec["k_ruleA"] = round(float(fp.sum() / max(1, n_caf)), 6)
            rows.append(rec)
            print(f"  [ok] {gsm}/{cid} n={n_qc} CAF={n_caf} "
                  f"frac1_author={rec.get('sfrp4_frac1_author')} "
                  f"frac1_ruleA={rec.get('sfrp4_frac1_ruleA')}", flush=True)
        except Exception as e:                        # noqa: BLE001
            rows.append({"dataset": "GSE176078", "donor": f"{gsm}:{cid}",
                         "status": f"error: {type(e).__name__}: {e}"})
            print(f"  !! {gsm} {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()

    for r in rows:
        for k, v in list(r.items()):
            if isinstance(v, float) and not np.isfinite(v):
                r[k] = ""
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    pref = ["dataset", "donor", "gsm", "cid", "n_cells", "n_caf_author", "status"]
    cols = [c for c in pref if c in cols] + [c for c in cols if c not in pref]
    p = out / "gate_gse176078_endpoint.csv"
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    json.dump({"generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
               "note": "176078 无逐细胞注释；truth = author CAF，端点 rho 不受 TP 定义影响",
               "min_caf": args.min_caf, "n_rows": len(rows),
               "n_ok": sum(1 for r in rows if r.get("status") == "ok"),
               "elapsed_sec": round(time.time() - t0, 1)},
              open(out / "gate_gse176078_endpoint_meta.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print(f"\n写出 {p}（{len(rows)} 行，{time.time() - t0:.0f}s）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
