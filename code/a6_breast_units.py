#!/usr/bin/env python
"""
A-6 乳腺三队列并入 15 单元主矩阵（2026-12-13）

背景
----
主矩阵 `gate_per_donor_all.csv` 现有 3 tissues × 5 rules = 15 单元（肺 01ff5cf0 /
胰腺 31f657dc / 结肠 05a8c945，312 个可行供者）。乳腺三队列（GSE176078 23 /
GSE198732 26 / CZI TNBC101 29）走的是 week3 时代的三套独立脚本，端点定义与
`a5_gate.py` 同源但不同代码，因此**不能直接并表**——必须先在同一套 `a5_gate.py`
代码下重算一遍，再逐供者对比旧值。

设计要点（都是为了让「并表」这件事站得住）
------------------------------------------
1. **不改 a5_gate.py 的任何判据**（COMPARTMENT / AUDIT / argmax+0.05 / Leiden 0.6 /
   r>=0.8 / 单标记 >=1.0 / MIN_FIB=20 / MIN_NONFIB=100）。乳腺三队列只是换了个
   数据读取器，判据逐字复用，这样 13 个单元之间的可比性才不是新假设。
2. **QC 与各队列原脚本逐参一致**（min_genes=200, min_cells=3, pct_mt<20, min_cells=300），
   否则「同一供者两套代码给出不同 n_fib」会被误读成判据不一致。
3. **不覆盖旧产物**：输出 `gate_breast.csv` / `gate_breast_meta.json`，与主表合并
   由 `a6_merge_units.py` 另做，主表保持可追溯。
4. **三队列读取口径**（各自原脚本的做法，这里只复现，不改进）：
   - GSE176078：GEO 逐 GSM 的 10x mtx（`data/raw/GSM*/matrix.mtx` + genes/barcodes），
     供者键 = barcode 前缀 `<CID>_`。26 个 GSM 各自处理，与 week3 `02` 等价。
   - GSE198732：`data/mtx/<RM>.mtx`（genes × cells）+ `meta_live.csv` 的 `Type`，
     只取 `Sort == Live_singlet`（与原脚本一致）。
   - CZI TNBC101：`tnbc101_czi.h5ad` 的 `.raw.X`（整数 counts），`donor_id` 分供者，
     作者注释取 `obs.cell_type`（`fibroblast` / `perivascular cell`）。
     原脚本只在「含 fibroblast」的 29 个供者上跑，这里同样只跑这 29 个。

用法（远端）
------------
    python a6_breast_units.py --cohort gse176078 --outdir results/a6
    python a6_breast_units.py --cohort gse198732 --outdir results/a6
    python a6_breast_units.py --cohort czi       --outdir results/a6

每个 cohort 单独跑，产物按队列分开写，便于增量重跑与失败隔离。
"""

import argparse
import csv
import importlib.util
import json
import os
import platform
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

# ---------------------------------------------------------------- 复用 a5_gate
HERE = Path(__file__).resolve().parent
A5 = HERE / "a5_gate.py"


def load_a5():
    """把 a5_gate.py 作为模块导入，只用它的常量与判据函数（不改判据）。"""
    spec = importlib.util.spec_from_file_location("a5", A5)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


# QC 参数：与各队列原脚本一致
QC = dict(min_genes=200, min_cells=3, max_mt=20.0, min_cells_donor=300)


def qc_and_norm(a):
    """与 02_process_samples.py / 21_process_198732.py / 41_process_tnbc101.py 同序同参。"""
    sc.pp.filter_cells(a, min_genes=QC["min_genes"])
    sc.pp.filter_genes(a, min_cells=QC["min_cells"])
    a.var["mt"] = a.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(a, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    a = a[a.obs["pct_counts_mt"] < QC["max_mt"]].copy()
    if a.n_obs < QC["min_cells_donor"]:
        return None
    a.layers["counts"] = a.X.copy()
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    a.layers["lognorm"] = a.X.copy()
    return a


def run_rules(a5, a, truth, donor, dataset):
    """逐供者跑 5 条规则 + 端点 + q/p/k。返回一行 dict；与 a5_gate 的字段名逐字一致。"""
    sub = a
    rec = {"dataset": dataset, "donor": donor, "n_cells": int(sub.n_obs),
           "n_fib_author": int(truth.sum()), "n_nonfib_author": int((~truth).sum()),
           "status": "ok"}
    used = a5.score_compartments(sub)
    for k, v in used.items():
        rec[f"genes_{k}"] = v

    # R2 纯度审计（与 a5_gate 同一面板、同一判法）
    aud_used = a5.score_audit(sub)
    off_genes = [g for c in a5.PUR_OFF_GENES for g in a5.COMPARTMENT[c] if g in sub.var_names]
    if off_genes:
        off_cnt = np.column_stack([a5.dense(sub[:, g].X) >= 1.0 for g in off_genes]).sum(axis=1)
    else:
        off_cnt = np.zeros(sub.n_obs, dtype=int)
    au = sub.obs[[f"au_{c}" for c in a5.AUDIT]].to_numpy()
    au_fib, au_off = au[:, 0], np.delete(au, 0, axis=1).max(axis=1)
    off_ind = (au_off > au_fib + 0.05) & (au_off > 0)
    acomp = a5.author_comp(sub.obs["cell_type"].astype(str).to_numpy())
    a_lab = sub.obs["cell_type"].astype(str).to_numpy()
    rec["n_off_genes"] = len(off_genes)
    rec["n_audit_genes"] = ";".join(f"{c}={aud_used[c]}" for c in a5.AUDIT)
    rec["off_marker_in_truefib"] = round(float(np.mean(off_cnt[truth] >= 1)), 6) if truth.sum() else ""
    rec["off_marker_in_truefib2"] = round(float(np.mean(off_cnt[truth] >= 2)), 6) if truth.sum() else ""
    rec["off_ind_in_truefib"] = round(float(np.mean(off_ind[truth])), 6) if truth.sum() else ""

    calls = {}
    ra = a5.rule_a(sub)
    calls["ruleA"] = ra
    rb, cl = a5.rule_b(sub)
    calls["ruleB"] = rb
    rec["ruleB_agree_jaccard"] = round(float(np.sum(ra & rb) / max(1, np.sum(ra | rb))), 4)
    bulk = a5.rule_bulk_corr(sub, truth, cl)
    if bulk is None:
        rec["ruleC_status"] = "skipped(作者 fib<10)"
    else:
        rec["ruleC_status"] = "ok"
        calls["ruleC"] = bulk

    for g, thr in a5.MARKER_RULES.items():
        if g not in sub.var_names:
            rec[f"marker{g}_status"] = "gene_absent"
            continue
        rec[f"marker{g}_status"] = "ok"
        calls[f"marker{g}"] = a5.dense(sub[:, g].X) >= thr

    for rtag, msk in calls.items():
        for k, v in a5.metrics(msk, truth).items():
            rec[f"{rtag}_{k}"] = v
        nc = int(msk.sum())
        rec[f"n_called_{rtag}"] = nc
        if not nc:
            rec[f"purity_out_{rtag}"] = ""
            continue
        rec[f"purity_out_{rtag}"] = round(float(np.mean(off_cnt[msk] >= 1)), 6)
        rec[f"purity_out2_{rtag}"] = round(float(np.mean(off_cnt[msk] >= 2)), 6)
        rec[f"purity_outInd_{rtag}"] = round(float(np.mean(off_ind[msk])), 6)
        rec[f"off_true_{rtag}"] = round(float(np.mean(~truth[msk])), 6)
        for c in ("immune", "endo", "epi", "other"):
            rec[f"fpcomp_{c}_{rtag}"] = int(np.sum(msk & ~truth & (acomp == c)))
        fp = msk & ~truth
        if fp.sum():
            u, cnts = np.unique(a_lab[fp], return_counts=True)
            j = int(np.argmax(cnts))
            rec[f"fp_toplabel_{rtag}"] = f"{u[j]}:{cnts[j]}"

    if "SFRP4" in sub.var_names:
        pos = a5.dense(sub[:, "SFRP4"].X) >= 1.0
        rec["sfrp4_frac1_author"] = round(float(np.mean(pos[truth])), 6)
        rec["sfrp4_frac1_nonfib"] = round(float(np.mean(pos[~truth])), 6) if (~truth).sum() else ""
        for rtag, msk in calls.items():
            rec[f"sfrp4_frac1_{rtag}"] = round(float(np.mean(pos[msk])), 6) if msk.sum() else ""
            rec[f"p_tp_{rtag}"] = round(float(np.mean(pos[msk & truth])), 6) if (msk & truth).sum() else ""
            fp = msk & ~truth
            rec[f"n_fp_{rtag}"] = int(fp.sum())
            rec[f"q_fp_{rtag}"] = round(float(np.mean(pos[fp])), 6) if fp.sum() else ""
            rec[f"k_{rtag}"] = round(float(fp.sum() / max(1, int(truth.sum()))), 6)
    else:
        rec["sfrp4_status"] = "gene_absent"
    return rec


# ---------------------------------------------------------------- 读取器
PAT = None


a5_gate = load_a5()


def _prep(adata, cell_type):
    """统一 var_names 为基因符号、写 cell_type、返回 (adata, truth)。"""
    for c in ("feature_name", "gene_symbol"):
        if c in adata.var.columns:
            adata.var_names = pd.Index(adata.var[c].astype(str))
            adata.var_names_make_unique()
            break
    cell_type = np.array(cell_type, dtype=object)
    mm = np.array([str(x) == "nan" or str(x).strip() == "" for x in cell_type])
    if mm.any():
        print(f"  作者注释缺 {int(mm.sum())}/{len(mm)}（{100*mm.mean():.1f}%），"
              f"按 week3 原口径填 'NA' 并计入非成纤维", flush=True)
        cell_type[mm] = "NA"
    adata.obs["cell_type"] = pd.Index(cell_type).astype(str)
    # 真值正则统一走 a5_gate.PAT_FIB（2026-12-13：原内联正则漏 `CAF/CAFs`，
    # 导致 GSE176078 的 celltype_major == "CAFs" 全被判成非成纤维）
    truth = np.array([bool(re.search(a5_gate.PAT_FIB, str(x), re.I)) for x in cell_type])
    return adata, truth


def iter_gse176078(a5, root):
    """GEO 逐 GSM 的 10x mtx；每个 GSM 一个供者”（barcode 前缀即 CID，与 GSM 一一对应）。"""
    pairs = [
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
    for gsm, cid in pairs:
        d = Path(root) / gsm
        mtx = d / "matrix.mtx"
        if not mtx.exists():
            print(f"  !! {gsm} 缺 matrix.mtx，跳过", flush=True)
            continue
        genes = [l.split("\t")[0].strip() for l in open(d / "genes.tsv") if l.strip()]
        bars = [l.strip() for l in open(d / "barcodes.tsv") if l.strip()]
        X = sio.mmread(str(mtx)).T.tocsr()          # genes x cells → cells x genes
        if X.shape[1] != len(genes) or X.shape[0] != len(bars):
            print(f"  !! {gsm} 维度不符 {X.shape} vs genes={len(genes)} bars={len(bars)}", flush=True)
            continue
        a = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32),
                       obs=pd.DataFrame(index=bars),
                       var=pd.DataFrame(index=pd.Index(genes).astype(str)))
        a.var_names_make_unique()
        # 作者注释：同目录 metadata.csv 的 celltype_major（与 12_author_annot.py 同源同列）。
        md = d / "metadata.csv"
        if not md.exists():
            print(f"  !! {gsm} 缺 metadata.csv（作者注释），跳过", flush=True)
            continue
        m = pd.read_csv(md, index_col=0)
        if "celltype_major" not in m.columns:
            print(f"  !! {gsm} metadata 无 celltype_major，跳过", flush=True)
            continue
        ann = m["celltype_major"].astype(str).reindex(a.obs_names)
        print(f"  {gsm}: metadata {len(m)} 行，barcode 命中 {int(ann.notna().sum())}/{a.n_obs}", flush=True)
        yield gsm, cid, a, ann.fillna("NA").to_numpy()


def iter_gse198732(a5, root):
    root = Path(root)
    mtx_dir = root / "data" / "mtx"
    genes = [l.strip() for l in open(mtx_dir / "genes.tsv") if l.strip()]
    meta = pd.read_csv(root / "data" / "meta_live.csv", encoding="utf-8-sig")
    meta["cell"] = meta["cell"].astype(str)
    meta = meta[meta["Sort"].astype(str) == "Live_singlet"]
    # meta_live.csv 只有 cell/Type/Sort/Batch；供者键就是 mtx 文件名（RM142…），
    # 与 21_process_198732.py 读 donor_cellcounts.csv 的做法一致。
    donors = sorted(pd.read_csv(mtx_dir / "donor_cellcounts.csv").donor.astype(str))
    for dn in donors:
        f = mtx_dir / f"{dn}.mtx"
        if not f.exists():
            print(f"  !! {dn} 缺 mtx，跳过", flush=True)
            continue
        X = sp.csr_matrix(sio.mmread(str(f))).T.tocsr()
        bars = [l.strip() for l in open(mtx_dir / f"{dn}_barcodes.tsv") if l.strip()]
        if X.shape[0] != len(bars):
            print(f"  !! {dn} 维度不符 {X.shape} vs {len(bars)}", flush=True)
            continue
        sub = meta.set_index("cell").reindex(bars)
        a = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32),
                       obs=pd.DataFrame(index=bars),
                       var=pd.DataFrame(index=pd.Index(genes).astype(str)))
        a.var_names_make_unique()
        yield dn, dn, a, sub["Type"].astype(str).to_numpy()


def iter_czi(a5, root):
    """CZI TNBC101：只跑「含 fibroblast」的供者（与原脚本一致），真值 = cell_type。"""
    f = Path(root)
    a_all = ad.read_h5ad(f, backed="r")
    sym = a_all.var["gene_symbols"].astype(str).to_numpy() if "gene_symbols" in a_all.var \
        else np.array([str(x) for x in a_all.var_names])
    pid = a_all.obs["donor_id"].astype(str).to_numpy()
    ctype = a_all.obs["cell_type"].astype(str).to_numpy()
    # 供者筛选也走 PAT_FIB（原写法硬编码 `== "fibroblast"`，与真值正则不同源）
    is_fib = np.array([bool(re.search(a5.PAT_FIB, str(x), re.I)) for x in ctype])
    donors = sorted(set(pid[is_fib]))
    src = a_all.raw.X if a_all.raw is not None else a_all.X
    src_name = "raw.X" if a_all.raw is not None else "X"
    print(f"  {f.name}: {a_all.n_obs:,} × {a_all.n_vars:,}，counts 来自 {src_name}，"
          f"含 fibroblast 的供者 {len(donors)}", flush=True)
    for dn in donors:
        m = pid == dn
        X = src[np.where(m)[0]]
        ann = ad.AnnData(X=sp.csr_matrix(X, dtype=np.float32),
                         obs=pd.DataFrame(index=[str(j) for j in range(int(m.sum()))]),
                         var=pd.DataFrame(index=pd.Index(sym).astype(str)))
        ann.var_names_make_unique()
        yield dn, dn, ann, ctype[m]
    if getattr(a_all, "file", None) is not None:
        a_all.file.close()


READERS = {"gse176078": iter_gse176078, "gse198732": iter_gse198732, "czi": iter_czi}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=list(READERS))
    ap.add_argument("--root", default=None, help="数据根目录（按队列取默认值）")
    ap.add_argument("--outdir", default="results/a6")
    ap.add_argument("--only", default="", help="只跑这些供者（逗号分隔）")
    args = ap.parse_args()

    default_root = {
        "gse176078": "/home/xiutao/E/sfrp4_gse176078/data/raw",
        "gse198732": "/home/xiutao/E/sfrp4_normal198732",
        "czi": "/home/xiutao/E/sfrp4_tnbc101/data/tnbc101_czi.h5ad",
    }[args.cohort]
    root = args.root or default_root
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    a5 = load_a5()
    keep = set(x.strip() for x in args.only.split(",") if x.strip())

    rows, t0 = [], time.time()
    for gsm, donor, a, cell_type in READERS[args.cohort](a5, root):
        if keep and donor not in keep and gsm not in keep:
            continue
        try:
            a, truth = _prep(a, cell_type)
            a2 = qc_and_norm(a)
            if a2 is None:
                rows.append({"dataset": args.cohort, "donor": donor, "n_cells": int(a.n_obs),
                             "status": "skipped(QC后<300)"})
                print(f"  [--] {donor} QC 后不足 300", flush=True)
                continue
            truth = a2.obs["cell_type"].map(
                lambda s: bool(re.search(a5.PAT_FIB, str(s), re.I))).to_numpy()
            n_fib, n_non = int(truth.sum()), int((~truth).sum())
            if n_fib < a5.MIN_FIB or n_non < a5.MIN_NONFIB:
                rows.append({"dataset": args.cohort, "donor": donor, "n_cells": int(a2.n_obs),
                             "n_fib_author": n_fib, "n_nonfib_author": n_non,
                             "status": f"skipped(样本量不足 fib={n_fib},nonfib={n_non})"})
                print(f"  [--] {donor} fib={n_fib} nonfib={n_non} 不足", flush=True)
                continue
            ds_name = {"gse176078": "GSE176078", "gse198732": "GSE198732",
                       "czi": "CZI_TNBC101"}[args.cohort]
            rec = run_rules(a5, a2, truth, donor, ds_name)
            # 176078 的供者键写成 GSM:CID（一个 GSM 一个供者，两者一一对应但都要留痕）
            rec["donor"] = f"{gsm}:{donor}" if args.cohort == "gse176078" else donor
            rec["gsm"] = gsm
            rec["cid"] = donor
            rows.append(rec)
            print(f"  [ok] {donor} n={rec['n_cells']} fib={n_fib} "
                  f"P_A={rec.get('ruleA_precision')} rA={rec.get('ruleA_ratio')}", flush=True)
        except Exception as e:                       # noqa: BLE001
            rows.append({"dataset": args.cohort, "donor": donor,
                         "status": f"error: {type(e).__name__}: {e}"})
            print(f"  !! {donor} 失败 {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()

    for r in rows:
        for k, v in list(r.items()):
            if isinstance(v, float) and not np.isfinite(v):
                r[k] = ""
    p = out / f"gate_{args.cohort}.csv"
    cols = sorted({k for r in rows for k in r})
    pref = ["dataset", "donor", "gsm", "cid", "n_cells", "n_fib_author", "status"]
    cols = [c for c in pref if c in cols] + [c for c in cols if c not in pref]
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)
    with open(out / f"gate_{args.cohort}_meta.json", "w", encoding="utf-8") as fh:
        json.dump({
            "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
            "cohort": args.cohort, "root": str(root),
            "reuses": "a5_gate.py 的 COMPARTMENT/AUDIT/ruleA/ruleB/ruleC/marker 判据逐字复用",
            "a5_md5_note": "见 a6_merge_units.py 的 run_info",
            "qc": QC, "min_fib": a5.MIN_FIB, "min_nonfib": a5.MIN_NONFIB,
            "bulk_r": a5.BULK_R, "marker_rules": a5.MARKER_RULES,
            "seed": a5.SEED, "blas_threads_rule_b": 1,
            "env_omp_num_threads": os.environ.get("OMP_NUM_THREADS", "<unset>"),
            "python": platform.python_version(),
            "anndata": ad.__version__, "scanpy": sc.__version__, "numpy": np.__version__,
            "n_rows": len(rows), "n_ok": sum(1 for r in rows if r.get("status") == "ok"),
            "elapsed_sec": round(time.time() - t0, 1),
        }, fh, ensure_ascii=False, indent=2)
    print(f"\n写出 {p}（{len(rows)} 行，{time.time() - t0:.0f}s）")
    return 0


if __name__ == "__main__":
    sys.exit(main())
