#!/usr/bin/env python
"""
a_endpoint_sens.py — 主谱系终点敏感性分析：逐供者重放冻结管线，换终点基因后重算终点块（只读）

目的
----
主终点是「区室内 SFRP4 归一化表达 ≥ 1 的细胞比例」（`a5_gate.py` 的 `sfrp4_frac1_*`）。
外部评审要求补一个敏感性终点基因。候选基因按预先写定的规则筛选（`a_endpoint_candidates.py` /
`a_endpoint_rank.py`），作者选定 **COL4A1**（2026-12-19）。本脚本在不看任何 rho 结果的前提下
重放冻结管线，把同一套终点量换到 COL4A1 上，供下游计算 rho / 位移分解的敏感性版本。

做法
----
1. 与 `a5_gate.py` / `a6_breast_units.py` 同序同参地逐步供者重放：
   normalize_total(1e4) → log1p → score_compartments → score_audit → ruleA → ruleB → ruleC
   → 单标记 COL1A1 / PDGFRA（见 `a5_gate.py` main 的逐供者分支）。
2. **重放核对（硬断言）**：每供者把五条规则的调用数，以及 SFRP4 终点块
   （`sfrp4_frac1_author`、`sfrp4_frac1_nonfib`、各规则的 `sfrp4_frac1_*`、`p_tp_*`、
   `q_fp_*`、`n_fp_*`）与冻结表 `results/a6/gate_per_donor_all_plus.csv` 逐格比对
   （比例类误差 <= 1e-6，计数类必须相等）。任何一格不符即判该供者 `mismatch` 并退出非零。
3. 核对通过后，对 COL4A1 用**同一判阳阈值** log1p(CP10K) >= 1.0 写出同一套终点块：
   `col4a1_frac1_author` / `col4a1_frac1_nonfib` / `col4a1_frac1_{rule}` / `col4a1_p_tp_{rule}` /
   `col4a1_q_fp_{rule}` / `col4a1_n_fp_{rule}`。
   另写出 SFRP4 在备用阈值 0.5 下的同一套量（`sfrp4h_*`），仅落盘、本轮不分析。
4. 另记 COL4A1 是否在该供者 2000 个高变基因集内（`col4a1_in_hvg`），仅作报告。

门控调用本身不含 COL4A1（ruleA/B/C 用 COMPARTMENT 面板与高变基因聚类；COL4A1 不在
COMPARTMENT / AUDIT / 单标记面板里，见 `a_endpoint_rank.py` 的 in_panel 列），但 COL4A1 可能
进入高变基因集，故 ruleB / ruleC 与该敏感性终点同样不独立 —— 与主终点的情况相同。

用法（远端；写法见 _shared/env.md）
----------------------------------
  python a_endpoint_sens.py --group cxg   --raw <h5ad 目录> --datasets 01ff5cf0 31f657dc --out <目录>
  python a_endpoint_sens.py --group cxg   --raw <h5ad 目录> --datasets 05a8c945 --backed --out <目录>
  python a_endpoint_sens.py --group breast --cohort gse176078|gse198732|czi --out <目录>
输出：`<out>/sens_<队列组>.csv`（逐供者一行）。
"""

import argparse
import csv
import importlib.util
import re
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import scanpy as sc

HERE = Path(__file__).resolve().parent
RULES = ["ruleA", "ruleB", "ruleC", "markerCOL1A1", "markerPDGFRA"]
TOL = 1e-6
KEY = ["dataset", "donor", "gsm", "n_cells", "n_fib_author", "status"]


def _load(name, fn):
    spec = importlib.util.spec_from_file_location(name, HERE / fn)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


a5 = _load("a5", "a5_gate.py")


def endpoint_block(sub, calls, truth, n_fib, gene, thr, prefix):
    """与 a5_gate.py 的「端点 + 污染项 q」一段同式的终点块；基因缺失时返回状态。"""
    if gene not in sub.var_names:
        return {f"{prefix}_status": "gene_absent"}
    pos = a5.dense(sub[:, gene].X) >= thr
    rec = {f"{prefix}_frac1_author": round(float(np.mean(pos[truth])), 6),
           f"{prefix}_frac1_nonfib": round(float(np.mean(pos[~truth])), 6)}
    for rtag, msk in calls.items():
        rec[f"{prefix}_frac1_{rtag}"] = round(float(np.mean(pos[msk])), 6) if msk.sum() else ""
        rec[f"{prefix}_p_tp_{rtag}"] = (round(float(np.mean(pos[msk & truth])), 6)
                                        if (msk & truth).sum() else "")
        fp = msk & ~truth
        rec[f"{prefix}_n_fp_{rtag}"] = int(fp.sum())
        rec[f"{prefix}_q_fp_{rtag}"] = round(float(np.mean(pos[fp])), 6) if fp.sum() else ""
    return rec


def replay_donor(sub, truth):
    """按 a5_gate.py main 的顺序重放五条规则，返回 calls（细胞级调用掩码）。"""
    a5.score_compartments(sub)
    a5.score_audit(sub)
    calls = {"ruleA": a5.rule_a(sub)}
    rb, cl = a5.rule_b(sub)
    calls["ruleB"] = rb
    bulk = a5.rule_bulk_corr(sub, truth, cl)
    rule_c = "ok" if bulk is not None else "skipped(作者 fib<10)"
    if bulk is not None:
        calls["ruleC"] = bulk
    for g in a5.MARKER_RULES:
        if g in sub.var_names:
            calls[f"marker{g}"] = a5.dense(sub[:, g].X) >= a5.MARKER_RULES[g]
    return calls, rule_c, bulk is not None


def compare(rec, fz):
    """与冻结表逐格比对；返回不一致的字段列表。
    冻结表的 p_tp_* / q_fp_* / n_fp_* / k_* 不带基因前缀，本脚本重放值带 `sfrp4_` 前缀（n_called_* 相同）。"""
    def rv(k):
        return rec.get(k, rec.get("sfrp4_" + k, ""))

    def same(a, b, numeric):
        if a in ("", None) or b in ("", None):
            return a in ("", None) and b in ("", None)
        return abs(float(a) - float(b)) <= TOL if numeric else str(a) == str(b)

    bad = []
    for rtag in RULES:
        present = rtag in rec["_calls"]
        for k in [f"n_called_{rtag}", f"n_fp_{rtag}", f"p_tp_{rtag}", f"q_fp_{rtag}", f"k_{rtag}",
                  f"sfrp4_frac1_{rtag}"]:
            if k.startswith("n_called") or present:
                if not same(fz.get(k), rv(k), not k.startswith("n_")):
                    bad.append(f"{k}:{fz.get(k)}!={rv(k)}")
        if not present and fz.get(f"n_called_{rtag}") not in ("", None):
            bad.append(f"n_called_{rtag}:{fz.get(f'n_called_{rtag}')}!=absent")
    for k in ("sfrp4_frac1_author", "sfrp4_frac1_nonfib"):
        if not same(fz.get(k), rec.get(k), True):
            bad.append(f"{k}:{fz.get(k)}!={rec.get(k)}")
    if fz.get("ruleC_status") != rec.get("ruleC_status"):
        bad.append(f"ruleC_status:{fz.get('ruleC_status')}!={rec.get('ruleC_status')}")
    return bad


def process(sub, truth, dataset, donor, gsm, frozen):
    n_fib = int(truth.sum())
    calls, rule_c, has_c = replay_donor(sub, truth)
    rec = {"dataset": dataset, "donor": donor, "gsm": gsm, "n_cells": int(sub.n_obs),
           "n_fib_author": n_fib, "n_nonfib_author": int((~truth).sum()), "status": "ok",
           "ruleC_status": rule_c}
    for rtag, msk in calls.items():
        rec[f"n_called_{rtag}"] = int(msk.sum())
    sfrp4 = endpoint_block(sub, calls, truth, n_fib, "SFRP4", 1.0, "sfrp4")
    rec.update(sfrp4)
    for rtag, msk in calls.items():
        rec[f"k_{rtag}"] = round(float((msk & ~truth).sum() / n_fib), 6)
    rec["_calls"] = calls
    fz = frozen.get((dataset, gsm or donor))
    if fz is None or fz.get("status") != "ok":
        rec["status"] = "mismatch"
        rec["mismatch"] = "not in frozen table"
        return rec
    bad = compare(rec, fz)
    if bad:
        rec["status"] = "mismatch"
        rec["mismatch"] = ";".join(bad[:6])
        return rec
    rec["match_frozen"] = 1
    rec.update(endpoint_block(sub, calls, truth, n_fib, "COL4A1", 1.0, "col4a1"))
    rec.update(endpoint_block(sub, calls, truth, n_fib, "SFRP4", 0.5, "sfrp4h"))
    rec["col4a1_in_hvg"] = (int(bool(sub.var.loc["COL4A1", "highly_variable"]))
                            if "COL4A1" in sub.var_names else "")
    rec.pop("_calls", None)
    return rec


def run_cxg(args, frozen, rows):
    import anndata as ad
    for h5 in sorted(Path(args.raw).glob("*.h5ad")):
        if h5.stem not in set(args.datasets):
            continue
        tag = h5.stem
        t0 = time.time()
        a = ad.read_h5ad(h5, backed="r") if args.backed else a5.load_counts(h5)[0]
        print(f"== {tag} shape={a.shape} backed={bool(args.backed)}", flush=True)
        truth_all = np.array([bool(re.search(a5.PAT_FIB, str(x), re.I))
                              for x in a.obs["cell_type"].astype(str)])
        dn_col = a.obs["donor_id"].astype(str).to_numpy()
        done = 0
        for dn in sorted(set(dn_col)):
            mask = dn_col == dn
            if int((truth_all & mask).sum()) < a5.MIN_FIB or int((~truth_all & mask).sum()) < a5.MIN_NONFIB:
                continue
            try:
                sub = a5.subset_donor(a, mask)
                sub.X = sub.X.astype(np.float32)
                sc.pp.normalize_total(sub, target_sum=1e4)
                sc.pp.log1p(sub)
                rows.append(process(sub, truth_all[mask], tag, dn, "", frozen))
                done += 1
            except Exception:
                rows.append({"dataset": tag, "donor": dn, "gsm": "", "status": "error"})
                traceback.print_exc()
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
        try:
            a, _ = b._prep(a, cell_type)
            a2 = b.qc_and_norm(a)
            if a2 is None:
                continue
            truth = a2.obs["cell_type"].map(
                lambda s: bool(re.search(a5.PAT_FIB, str(s), re.I))).to_numpy()
            if int(truth.sum()) < a5.MIN_FIB or int((~truth).sum()) < a5.MIN_NONFIB:
                continue
            rows.append(process(a2, truth, ds_name, donor, gsm, frozen))
            done += 1
        except Exception:
            rows.append({"dataset": ds_name, "donor": donor, "gsm": gsm, "status": "error"})
            traceback.print_exc()
    print(f"== {ds_name} done: {done} donors", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--group", required=True, choices=["cxg", "breast"])
    ap.add_argument("--raw")
    ap.add_argument("--datasets", nargs="*", default=[])
    ap.add_argument("--backed", action="store_true")
    ap.add_argument("--cohort", choices=["gse176078", "gse198732", "czi"])
    ap.add_argument("--root", default=None)
    ap.add_argument("--frozen", default=str(HERE / "gate_per_donor_all_plus.csv"))
    ap.add_argument("--max-donors", type=int, default=0, help="试运行：只处理前 N 个合格供者（0 = 全部）")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    if args.group == "breast" and not args.root:
        args.root = {"gse176078": "/home/xiutao/E/sfrp4_gse176078/data/raw",
                     "gse198732": "/home/xiutao/E/sfrp4_normal198732",
                     "czi": "/home/xiutao/E/sfrp4_tnbc101/data/tnbc101_czi.h5ad"}[args.cohort]

    frozen = {}
    with open(args.frozen, encoding="utf-8-sig") as fh:
        for r in csv.DictReader(fh):
            frozen[(r["dataset"], r["gsm"] or r["donor"])] = r

    rows = []
    (run_breast if args.group == "breast" else run_cxg)(args, frozen, rows)
    if args.max_donors:
        rows = rows[: args.max_donors]

    cols = KEY + ["ruleC_status", "match_frozen", "mismatch"] + \
        [f"{p}_{k}" for p in ("sfrp4", "col4a1", "sfrp4h") for k in
         [f"frac1_{r}" for r in RULES] + [f"p_tp_{r}" for r in RULES] + [f"q_fp_{r}" for r in RULES]
         + [f"n_fp_{r}" for r in RULES] + ["frac1_author", "frac1_nonfib"]] + \
        [f"n_called_{r}" for r in RULES] + [f"k_{r}" for r in RULES] + \
        ["col4a1_in_hvg", "col4a1_status", "sfrp4_status"]
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    name = args.cohort if args.group == "breast" else "_".join(args.datasets)
    with open(out / f"sens_{name}.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    ok = [r for r in rows if r.get("status") == "ok"]
    bad = [r for r in rows if r.get("status") != "ok"]
    print(f"[sens] {name}: ok={len(ok)} mismatch_or_error={len(bad)}", flush=True)
    for r in bad:
        print(f"   !! {r.get('dataset')} {r.get('donor')}: {r.get('status')} {r.get('mismatch', '')}", flush=True)
    return 0 if not bad else 2


if __name__ == "__main__":
    sys.exit(main())
