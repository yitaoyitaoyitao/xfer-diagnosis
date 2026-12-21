#!/usr/bin/env python
"""
a_hvg_check.py — 主终点基因 SFRP4 是否进入 ruleB / ruleC 的高变基因集（逐供者，只读核查）

为什么需要这个核查
------------------
主终点是「区室内 SFRP4 归一化表达 ≥ 1 的细胞比例」。ruleA 与两条单标记规则不含 SFRP4，
但 ruleB / ruleC 都建立在 `sc.pp.highly_variable_genes(flavor="seurat")` 选出的高变基因上：
若 SFRP4 被选入，终点与门控就不完全独立，Methods 需要如实写明。本脚本按冻结管线
（`a5_gate.py` / `a6_breast_units.py`）逐步供者重放同一流程，只读取高变基因标记，不改任何判据。

流程（与冻结管线同序同参）
--------------------------
  CELLxGENE 三队列（肺 / 胰腺 / 结肠）：`a5_gate.py` main 的逐供者分支
      subset_donor → normalize_total(1e4) → log1p → score_compartments → score_audit
      → [本脚本: highly_variable_genes] → rule_b → rule_bulk_corr
  乳腺三队列：`a6_breast_units.py` 的读取器 + `_prep` + `qc_and_norm`，其后同上。
  `score_compartments` 写入的 `sc_*` 列是 ruleB 给簇定型的输入，不能跳过
  （2026-12-19 第一次运行漏掉这一步，全部供者在 ruleB 报 KeyError）；`score_audit` 与
  ruleB/ruleC 无关，为保持与冻结管线同序而一并调用。两者只写 obs，不改 X，不影响高变基因选择。

高变基因选择本身是确定性的（seurat flavour，无随机数）；`rule_b` 内部会再选一次，
脚本在 `rule_b` 之后复读标记并断言两次一致。同时把 ruleB / ruleC 的调用数与冻结的
`results/a6/gate_per_donor_all_plus.csv` 逐供者比对，作为「重放与原运行一致」的证据。

用法（远端；写法见 _shared/env.md）
----------------------------------
  python a_hvg_check.py --group cxg   --raw <h5ad 目录> --datasets 01ff5cf0 31f657dc --out <目录>
  python a_hvg_check.py --group cxg   --raw <h5ad 目录> --datasets 05a8c945 --backed --out <目录>
  python a_hvg_check.py --group breast --cohort gse176078|gse198732|czi --out <目录>

输出：`<out>/hvg_<dataset>.csv`（逐供者一行）。
"""

import argparse
import csv
import importlib.util
import re
import time
import traceback
from pathlib import Path

import numpy as np
import scanpy as sc

HERE = Path(__file__).resolve().parent


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, HERE / fn)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a5 = _load("a5", "a5_gate.py")
FIELDS = [
    "dataset", "donor", "gsm", "n_cells", "n_fib_author", "status", "n_hvg",
    "sfrp4_present", "sfrp4_in_hvg", "sfrp4_hvg_rank", "ruleB_called", "ruleC_called",
    "ruleC_status", "frozen_ruleB_called", "frozen_ruleC_called", "match_ruleB", "match_ruleC",
]


def check_donor(sub, truth, dataset, donor, gsm, frozen):
    """在 log-normalised 的供者对象上复现高变基因选择，并重放 ruleB / ruleC 的调用数。"""
    a5.score_compartments(sub)                               # 与冻结管线同序：ruleB 的簇定型要用 sc_* 列
    a5.score_audit(sub)
    n_hvg = int(min(2000, max(200, sub.n_vars - 1)))          # 与 a5_gate._rule_b_core 同式
    sc.pp.highly_variable_genes(sub, n_top_genes=n_hvg, flavor="seurat", subset=False)
    hv1 = sub.var["highly_variable"].to_numpy().astype(bool)
    rec = {"dataset": dataset, "donor": donor, "gsm": gsm, "n_cells": int(sub.n_obs),
           "n_fib_author": int(truth.sum()), "status": "ok", "n_hvg": int(hv1.sum())}
    if "SFRP4" in sub.var_names:
        rec["sfrp4_present"] = "yes"
        rec["sfrp4_in_hvg"] = int(bool(sub.var.loc["SFRP4", "highly_variable"]))
        rank = sub.var.get("highly_variable_rank")
        rec["sfrp4_hvg_rank"] = ("" if rank is None or not rec["sfrp4_in_hvg"]
                                 else int(round(float(rank.loc["SFRP4"]))))
    else:
        rec["sfrp4_present"] = "gene_absent"
        rec["sfrp4_in_hvg"] = rec["sfrp4_hvg_rank"] = ""

    rb, cl = a5.rule_b(sub)
    hv2 = sub.var["highly_variable"].to_numpy().astype(bool)
    assert (hv1 == hv2).all(), "rule_b 内部的高变基因集与脚本先行选择的不一致"

    rec["ruleB_called"] = int(rb.sum())
    bulk = a5.rule_bulk_corr(sub, truth, cl)
    if bulk is None:
        rec["ruleC_called"], rec["ruleC_status"] = "", "skipped(作者 fib<10)"
    else:
        rec["ruleC_called"], rec["ruleC_status"] = int(bulk.sum()), "ok"

    fz = frozen.get((dataset, gsm or donor))
    for tag, col in (("ruleB", "ruleB_called"), ("ruleC", "ruleC_called")):
        rec["frozen_" + col] = fz.get(col, "") if fz else ""
        rec["match_" + tag] = ("" if not fz or rec[col] == "" or fz.get(col, "") == ""
                               else int(int(fz[col]) == rec[col]))
    return rec


def run_cxg(args, frozen, rows):
    import anndata as ad
    raw = Path(args.raw)
    for h5 in sorted(raw.glob("*.h5ad")):
        if h5.stem not in set(args.datasets):
            continue
        tag = h5.stem
        t0 = time.time()
        if args.backed:
            a = ad.read_h5ad(h5, backed="r")
        else:
            a, _ = a5.load_counts(h5)
        print(f"== {tag} shape={a.shape} backed={bool(args.backed)}", flush=True)
        truth_all = np.array([bool(re.search(a5.PAT_FIB, str(x), re.I))
                              for x in a.obs["cell_type"].astype(str)])
        dn_col = a.obs["donor_id"].astype(str).to_numpy()
        done = 0
        for dn in sorted(set(dn_col)):
            mask = dn_col == dn
            n_fib, n_non = int((truth_all & mask).sum()), int((~truth_all & mask).sum())
            if n_fib < a5.MIN_FIB or n_non < a5.MIN_NONFIB:
                continue                                    # 冻结管线同样不处理这些供者
            try:
                sub = a5.subset_donor(a, mask)
                sub.X = sub.X.astype(np.float32)
                sc.pp.normalize_total(sub, target_sum=1e4)
                sc.pp.log1p(sub)
                rows.append(check_donor(sub, truth_all[mask], tag, dn, "", frozen))
                done += 1
            except Exception:
                rows.append({"dataset": tag, "donor": dn, "gsm": "", "status": "error"})
                traceback.print_exc()
            if args.max_donors and done >= args.max_donors:
                break
            if done % 25 == 0:
                print(f"  {tag} {done} donors, {time.time() - t0:.0f}s", flush=True)
        print(f"== {tag} done: {done} donors in {time.time() - t0:.0f}s", flush=True)
        if getattr(a, "file", None) is not None:
            a.file.close()


def run_breast(args, frozen, rows):
    b = _load("a6_breast_units", "a6_breast_units.py")
    ds_name = {"gse176078": "GSE176078", "gse198732": "GSE198732", "czi": "CZI_TNBC101"}[args.cohort]
    done = 0
    for gsm, donor, a, cell_type in b.READERS[args.cohort](a5, args.root):
        if args.max_donors and done >= args.max_donors:
            break
        try:
            a, _ = b._prep(a, cell_type)
            a2 = b.qc_and_norm(a)
            if a2 is None:
                continue
            truth = a2.obs["cell_type"].map(
                lambda s: bool(re.search(a5.PAT_FIB, str(s), re.I))).to_numpy()
            if int(truth.sum()) < a5.MIN_FIB or int((~truth).sum()) < a5.MIN_NONFIB:
                continue
            rows.append(check_donor(a2, truth, ds_name, donor, gsm, frozen))
            done += 1
            print(f"  {ds_name} {donor}: sfrp4_in_hvg={rows[-1]['sfrp4_in_hvg']}", flush=True)
        except Exception:
            rows.append({"dataset": ds_name, "donor": donor, "gsm": gsm, "status": "error"})
            traceback.print_exc()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=["cxg", "breast"])
    ap.add_argument("--raw", help="CELLxGENE h5ad 目录")
    ap.add_argument("--datasets", nargs="*", default=[])
    ap.add_argument("--backed", action="store_true")
    ap.add_argument("--cohort", choices=["gse176078", "gse198732", "czi"])
    ap.add_argument("--root", default=None, help="乳腺队列数据根目录（缺省同 a6_breast_units.py）")
    ap.add_argument("--frozen", default=str(HERE / "gate_per_donor_all_plus.csv"))
    ap.add_argument("--max-donors", type=int, default=0, help="试运行：每个队列只处理前 N 个合格供者（0 = 全部）")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    frozen = {}
    if Path(args.frozen).exists():
        with open(args.frozen, encoding="utf-8-sig") as fh:
            for r in csv.DictReader(fh):
                frozen[(r["dataset"], r["gsm"] or r["donor"])] = r

    if args.group == "breast" and not args.root:
        args.root = {"gse176078": "/home/xiutao/E/sfrp4_gse176078/data/raw",
                     "gse198732": "/home/xiutao/E/sfrp4_normal198732",
                     "czi": "/home/xiutao/E/sfrp4_tnbc101/data/tnbc101_czi.h5ad"}[args.cohort]

    rows = []
    (run_breast if args.group == "breast" else run_cxg)(args, frozen, rows)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    name = (args.cohort if args.group == "breast" else "_".join(args.datasets))
    with open(out / f"hvg_{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=FIELDS)
        w.writeheader()
        for r in rows:
            w.writerow({k: r.get(k, "") for k in FIELDS})
    ok = [r for r in rows if r.get("status") == "ok"]
    inn = [r for r in ok if r.get("sfrp4_in_hvg") == 1]
    print(f"[hvg] {name}: donors={len(ok)} errors={len(rows) - len(ok)} "
          f"sfrp4_in_hvg={len(inn)}", flush=True)
    for r in inn:
        print(f"   SFRP4 in HVG: {r['dataset']} {r['donor']} rank={r['sfrp4_hvg_rank']}/{r['n_hvg']}", flush=True)


if __name__ == "__main__":
    main()
