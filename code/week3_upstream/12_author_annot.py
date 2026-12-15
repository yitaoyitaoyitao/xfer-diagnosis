#!/usr/bin/env python
"""
扩样本 第 3 步：用 GSE176078 自带的作者注释重算同一批指标。

为什么必须重算
--------------
11 的外部校验发现，把 week3 的双轨打分门控直接套到 GSE176078 上会跑偏：
  GSM5354533 我判出 924 个成纤维，作者只标 12 个 CAF —— 精确率 0.013。
该样本恰在 TNBC 臂，会系统性压低 TNBC 的 SFRP4+ 占比。
原因不是数据坏，而是 COMPARTMENT 打分阈值是在 GSE161529 上定的，
换平台（10x 3'/5' v2、Cell Ranger 2.0、EmptyDrops）后 ambient RNA 与
上皮/基质的表达比例变了，固定阈值不再等价。

因此：本步用每个样本自带的 metadata.csv（celltype_major）取 CAFs，
重算与 02 **完全相同**的指标定义（SFRP4 log1p(CP10K) >= 1.0 判阳）。
QC 规则保持与 02 一致（min_genes=200、pct_mt<20），只换注释来源。

这样做的正当性
--------------
比较的对象是**同一队列内** TNBC vs ER+。注释来源在臂间是同一套（都是作者注释），
因此不构成组间混杂；跨队列比较的也只是效应量的方向与量级，不是绝对值。
这一点必须写进报告，否则会被质疑"两队列注释方法不同"。

用法
----
    python 12_author_annot.py --manifest data/manifest.tsv --outdir results_author
"""

import argparse
import json
import sys
import time
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as _sp

SEED = 0
np.random.seed(SEED)
sc.settings.verbosity = 1

# 与 02_process_samples.py 逐字相同，保证指标定义一致
MYCAF = ["ACTA2", "TAGLN", "MYL9", "CNN1", "MYH11", "TPM2"]
ICAF = ["IL6", "CXCL12", "LIF", "HAS1", "CXCL2", "CCL2", "PDGFRA"]
IFNG_SIG = ["STAT1", "IRF1", "CXCL9", "CXCL10", "CXCL11", "IDO1", "GBP1", "HLA-DRA"]
AXIS_GENES = ["SFRP4", "TGFB1", "CD274", "STAT1", "SMAD3"]
SFRP4_POS = 1.0


def _install_sparse_shim():
    """scanpy 1.11 的 neighbors 在 scipy>=1.15 下会调 csr_array.getnnz()，补回该方法。"""
    try:
        cls = _sp.csr_array
    except AttributeError:
        return
    if hasattr(cls, "getnnz"):
        return

    def _getnnz(self, axis=None):
        return int(self.nnz) if axis is None else np.diff(self.indptr)[axis]
    cls.getnnz = _getnnz  # type: ignore[attr-defined]


def dense(v):
    return np.asarray(v.todense()).ravel() if _sp.issparse(v) else np.asarray(v).ravel()


def present(adata, genes):
    return [g for g in genes if g in adata.var_names]


def score(adata, genes, name):
    g = present(adata, genes)
    if len(g) < 2:
        adata.obs[name] = 0.0
        return 0
    sc.tl.score_genes(adata, g, score_name=name, ctrl_size=50, random_state=SEED)
    return len(g)


def frac_above(v, thr):
    v = np.asarray(v, float)
    return float(np.mean(v >= thr)) if v.size else np.nan


def process_one(row, min_cells, min_genes, max_mt, min_caf=20):
    d = Path(row["dir"])
    gsm, title, label = row["gsm"], row["title"], row["label"]
    t0 = time.time()

    adata = sc.read_10x_mtx(d, var_names="gene_symbols", make_unique=True, cache=False)
    adata.var_names_make_unique()
    if _sp.issparse(adata.X):
        adata.X = _sp.csr_matrix(adata.X)
    n_raw = adata.n_obs

    sc.pp.filter_cells(adata, min_genes=min_genes)
    sc.pp.filter_genes(adata, min_cells=3)
    adata.var["mt"] = adata.var_names.str.upper().str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], inplace=True, percent_top=None, log1p=False)
    adata = adata[adata.obs["pct_counts_mt"] < max_mt].copy()
    if adata.n_obs < min_cells:
        return None, f"QC 后细胞数不足（{adata.n_obs}）"

    md_path = d / "metadata.csv"
    if not md_path.exists():
        return None, "缺 metadata.csv"
    md = pd.read_csv(md_path, index_col=0)
    if "celltype_major" not in md:
        return None, "metadata 无 celltype_major"
    ann = md["celltype_major"].astype(str).reindex(adata.obs_names)
    n_missing = int(ann.isna().sum())
    adata.obs["author"] = ann.fillna("NA").values

    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()

    mask_caf = (adata.obs["author"] == "CAFs").to_numpy()
    mask_pvl = (adata.obs["author"] == "PVL").to_numpy()
    if mask_caf.sum() < min_caf:
        return None, f"作者 CAF 仅 {int(mask_caf.sum())} 个（阈值 {min_caf}）"

    sfrp4 = (dense(adata[:, "SFRP4"].layers["lognorm"]) if "SFRP4" in adata.var_names
             else np.zeros(adata.n_obs))
    sfrp4_cnt = (dense(adata[:, "SFRP4"].layers["counts"]) if "SFRP4" in adata.var_names
                 else np.zeros(adata.n_obs))

    out = {
        "gsm": gsm, "title": title, "label": label,
        "n_raw": n_raw, "n_cells": int(adata.n_obs),
        "n_annot_missing": n_missing,
        "n_caf": int(mask_caf.sum()), "n_pvl": int(mask_pvl.sum()),
        "caf_pct_of_cells": float(mask_caf.mean()),
        "annotation_source": "author_celltype_major",
    }

    for tag, mask in (("caf", mask_caf), ("pvl", mask_pvl)):
        if mask.sum() < 5:
            continue
        v, c = sfrp4[mask], sfrp4_cnt[mask]
        out[f"sfrp4_pct_expr_fib{tag}"] = float(np.mean(c > 0))
        out[f"sfrp4_frac1_fib{tag}"] = frac_above(v, 1.0)
        out[f"sfrp4_frac2_fib{tag}"] = frac_above(v, 2.0)
        out[f"sfrp4_mean_fib{tag}"] = float(np.mean(v))
        out[f"n_fib{tag}"] = int(mask.sum())

    nonfib = ~mask_caf
    out["sfrp4_mean_nonfib"] = float(np.mean(sfrp4[nonfib])) if nonfib.sum() else np.nan
    out["sfrp4_frac1_nonfib"] = frac_above(sfrp4[nonfib], 1.0)
    out["sfrp4_enrichment"] = (out["sfrp4_mean_fibcaf"] / out["sfrp4_mean_nonfib"]
                               if out.get("sfrp4_mean_nonfib") else np.nan)

    pos = mask_caf & (sfrp4 >= SFRP4_POS)
    sub_all = adata[mask_caf].copy()
    sub_pos = adata[pos].copy()
    for sig_name, genes in (("mycaf", MYCAF), ("icaf", ICAF), ("ifng", IFNG_SIG)):
        for tagname, sub in (("fibcaf", sub_all), ("posfibcaf", sub_pos)):
            if sub.n_obs >= 20:
                if score(sub, genes, f"_{sig_name}") >= 2:
                    out[f"{sig_name}_{tagname}"] = float(sub.obs[f"_{sig_name}"].mean())
                else:
                    out[f"{sig_name}_{tagname}"] = np.nan
            else:
                out[f"{sig_name}_{tagname}"] = np.nan

    for g in AXIS_GENES:
        key = f"axis_{g}_posfibcaf"
        if sub_pos.n_obs >= 20 and g in sub_pos.var_names:
            out[key] = float(np.mean(dense(sub_pos[:, g].layers["lognorm"])))
        else:
            out[key] = np.nan

    # 为让 11 能直接复用，额外给出与 02 同名的别名列
    # 11 的终点名沿用 02 的 fibA 后缀；此处把作者 CAF 口径的读数映射到同名 A 列。
    # 注意：作者注释没有"簇级"独立定义，故不生成 fibB 列——
    # 生成一份与 fibA 相同的副本会制造一个假独立验证，宁可缺失。
    for k in ("sfrp4_pct_expr", "sfrp4_frac1", "sfrp4_frac2", "sfrp4_mean"):
        out[f"{k}_fibA"] = out.get(f"{k}_fibcaf", np.nan)
    for k in ("mycaf", "icaf", "ifng"):
        out[f"{k}_posfibA"] = out.get(f"{k}_posfibcaf", np.nan)
    for g in AXIS_GENES:
        out[f"axis_{g}_posfibA"] = out.get(f"axis_{g}_posfibcaf", np.nan)
    out["n_fib_ruleA"] = out["n_caf"]

    out["elapsed_s"] = round(time.time() - t0, 1)
    return out, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--manifest", default="data/manifest.tsv")
    ap.add_argument("--outdir", default="results_author")
    ap.add_argument("--min-cells", type=int, default=300)
    ap.add_argument("--min-genes", type=int, default=200)
    ap.add_argument("--max-mt", type=float, default=20.0)
    ap.add_argument("--min-caf", type=int, default=20,
                    help="作者 CAF 数下限；<20 为默认主口径，敏感性分析可降到 5")
    ap.add_argument("--only", default="")
    args = ap.parse_args()

    _install_sparse_shim()
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    man = pd.read_csv(args.manifest, sep="\t")
    if args.only:
        man = man[man.gsm.isin(set(args.only.split(",")))]

    rows, fails = [], []
    for i, (_, r) in enumerate(man.iterrows(), 1):
        print(f"[{i}/{len(man)}] {r['title']} ({r['gsm']}) {r['label']} ...", flush=True)
        try:
            out, err = process_one(r, args.min_cells, args.min_genes, args.max_mt, args.min_caf)
            if out is None:
                print(f"  跳过：{err}", flush=True)
                fails.append({"gsm": r["gsm"], "title": r["title"], "reason": err})
            else:
                rows.append(out)
                print(f"  完成：{out['n_caf']} CAF，SFRP4+ {out['sfrp4_frac1_fibcaf']:.3f}，"
                      f"富集 {out['sfrp4_enrichment']:.2f}x，{out['elapsed_s']}s", flush=True)
        except Exception as e:  # noqa: BLE001
            print(f"  失败：{type(e).__name__}: {e}", flush=True)
            traceback.print_exc()
            fails.append({"gsm": r["gsm"], "title": r["title"], "reason": f"{type(e).__name__}: {e}"})

    if not rows:
        sys.exit("全部失败")
    df = pd.DataFrame(rows)
    df.to_csv(outdir / "per_sample_metrics.csv", index=False, encoding="utf-8-sig")
    if fails:
        pd.DataFrame(fails).to_csv(outdir / "failures.csv", index=False, encoding="utf-8-sig")
        print(f"失败 {len(fails)} 例")

    print("\n按臂：")
    print(df.groupby("label")[["n_cells", "n_caf", "sfrp4_frac1_fibcaf"]]
            .agg(["count", "median"]).round(3).to_string())

    info = {"script": "12_author_annot.py", "time": time.strftime("%Y-%m-%d %H:%M:%S"),
            "seed": SEED, "annotation": "author celltype_major == CAFs",
            "qc": {"min_genes": args.min_genes, "max_mt": args.max_mt,
                   "min_caf": args.min_caf},
            "sfrp4_pos_threshold_lognorm": SFRP4_POS,
            "note": "指标定义与 02 相同，仅注释来源改为作者标注"}
    (outdir / "run_info.json").write_text(json.dumps(info, ensure_ascii=False, indent=2),
                                          encoding="utf-8")
    print(f"\n已写出 {outdir / 'per_sample_metrics.csv'}")


if __name__ == "__main__":
    main()
