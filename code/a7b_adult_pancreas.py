#!/usr/bin/env python
"""
A-7b 自动注释器对照（CellTypist，成人胰腺模型重跑）：原 A-7 的 31f657dc 用的是 Fetal_Human_Pancreas。
本脚本由 a7_celltypist.py 复制而来，改动只有：①MODELS 里 31f657dc 的默认主模型改为
Adult_Human_Pancreas；②新增 --model-main / --model-second 覆盖开关（敏感性模型用）；
③脚本行文中的胰腺模型注释。其余逐行未改（2026-12-16 两文件同步打了同一组审计补丁：
   HVG/PCA/leiden 仅在 MAJORITY_VOTE 时运行、pos 对齐 kept、记录 n_dropped、meta 记模型 md5）。

为什么这样设计，而不是「跑一遍 CellTypist 看它准不准」
------------------------------------------------------
审稿人的质疑是：**你的 rho 失效会不会只是因为你写的 argmax+0.05 门控太差？**
要回答它，必须证明「**换成业界标准注释器，rho 照样失效**」，而不是「CellTypist 的准确率是多少」。
所以本脚本对每个供者算**三套域**，两两比较：

  域 A  作者注释（truth）               —— 该数据集自带的 cell_type
  域 B  本地门控 ruleA                 —— 本次论文的被检对象
  域 C  CellTypist 预测的成纤维        —— 独立实现、独立训练集

然后对每个供者算**三条终点**：

  1. 原作者域 SFRP4⁺ 比例（`sfrp4_frac1_author`）—— 作为参照，与 A-6 主表逐字一致
  2. ruleA 域比例（`sfrp4_frac1_ruleA`）
  3. CellTypist 域比例（`sfrp4_frac1_celltypist`）

**关键检验**：把 rho 的「被检方」从 ruleA 换成 CellTypist，看 rho 是否还是那么高、
与 precision 的关系是否还是那么松。如果 CellTypist 也给出 rho≈0.9 而 precision 依然与 rho 无关，
则「你自己门控差」这条质疑被直接排除 —— 这正是 A-7 要的唯一结论。

模型选择（写死在脚本里，避免挑模型）
------------------------------------
每个数据集同时跑两个模型：一个**组织特异**、一个**泛免疫/淋巴**，取两者一致（都判成纤维）的
细胞为「CellTypist 域」，以避免单模型偏向。

  乳腺   : Cells_Adult_Breast       + Immune_All_Low
  肺     : Human_Lung_Atlas         + Immune_All_Low
  结肠   : Human_Colorectal_Cancer  + Immune_All_Low
  胰腺   : Fetal_Human_Pancreas（原 A-7；成人模型重跑见 a7b_adult_pancreas.py） + Immune_All_Low

> 注意：`Immune_All_Low` 本身不含「fibroblast」类，它在成纤维细胞上会强行给出某个免疫标签
> （通常是 `Fibroblast` 之外的近似类）。所以「两模型一致」在成纤维上并不成立，
> 实际做法是**取组织特异模型的成纤维判定**，把 `Immune_All_Low` 的结果作为
> 「该细胞是否是免疫细胞」的第二意见，用于计算 **错判构成**（与 A5 的 fpcomp 对齐），
> 而不是用作交集。这一点在报告里必须写明，否则会读成「两模型都说是成纤维」。

用法：
    python a7_celltypist.py --dataset 01ff5cf0 --root <h5ad> --outdir results/a7 [--max-donors 3]
"""

import argparse
import csv
import hashlib
import json
import os
import platform
import re
import sys
import time
import traceback
from pathlib import Path

import sparse_compat  # noqa: F401  见文件头：给 scipy sparse array 补 getnnz
import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

PAT_FIB = r"fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf"
MAJORITY_VOTE = False   # 逐细胞 best-match（见 run_celltypist 文档）；开启 majority voting 才需 leiden
MODELS = {
    "01ff5cf0": ["Human_Lung_Atlas", "Immune_All_Low"],
    # 胰腺模型的取舍（见 results/a7_adult/A7B_ADULT_REPORT.md）：
    #  - `Adult_Human_PancreaticIslet`：12 类全是胰岛内分泌（alpha/beta/delta/PP），无基质类 → J 恒 0；
    #  - `Cells_Adult_Breast`（跨组织代理）：能判出 Fibro-*，但 J(A,C) 仅 0.059，不可用；
    #  - `Fetal_Human_Pancreas`：19 类，含 `Mesenchyme`（原 A-7 所用；发育阶段与成人队列不符）；
    #  - `Adult_Human_Pancreas`：14 类，含 Activated/Quiescent stellate cells；标签集与
    #    Curated_annotation 完全相同（同源天花板），本脚本默认用它重跑。
    "31f657dc": ["Adult_Human_Pancreas", "Immune_All_Low"],
    "05a8c945": ["Human_Colorectal_Cancer", "Immune_All_Low"],
    # "GSE176078": ["Cells_Adult_Breast", "Immune_All_Low"],
    #   ↑ 从未运行：A-7 对照按设计只做肺/结肠/胰腺三队列，保留注释以免误以为漏跑。
}
# 模型必须先满足「标签体系里有成纤维类」，否则整列恒为 0（见上）
# CellTypist 各模型里代表成纤维/基质侧的标签（逐一核对过 label 列表）
# 2026-12-13 修正：原正则含 `pericyte`，而 `Cells_Adult_Breast` 里 `pericytes` 单列一类，
# 于是「主模型含 fib 标签」的断言被一个周细胞标签通过，而成纤维本身没被判出来。
# 周细胞在 A5 的 PAT_FIB 里也算成纤维（pericyte 在侧群），但**不能用作主证据**，
# 故这里把它单列：FIB_LABELS 只认成纤维/基质，PERI_LABELS 单独统计、只作补充。
# 注意 `Fibro-SFRP4` / `Fibro-major` 是 `Cells_Adult_Breast` 的正式标签名，
# 只写 `fibroblast` 匹配不到（与 A6 里漏 `CAFs` 是同一类错误），故并列 `fibro`。
FIB_LABELS = re.compile(r"fibroblast|fibro|stromal|myofibro|mesenchym|stellate", re.I)
# `Fetal_Human_Pancreas` 把胰腺基质叫 `Mesenchyme`；成人合并模型叫 Activated/Quiescent stellate cells
# 两者都被 FIB_LABELS 覆盖（mesenchym / stellate）
PERI_LABELS = re.compile(r"pericyte", re.I)


def run_celltypist(adata, models, majority_vote=False):
    """默认 **不做** majority voting。

    2026-12-13 实测：leiden(res=0.6) 在多个供者上只给出约 20 个簇，而 CellTypist 的
    majority voting 会按簇取众数 —— 一个簇里「基质 + 免疫」混在一起时，众数被免疫标签吃掉，
    成纤维整块消失（胰腺 AFES448：best-match 有 1323 个 fib，majority 后为 0）。
    这是 majority voting 在**粗聚类**上的已知失效模式，不是数据问题。
    故本节统一用 best-match（逐细胞），与 A5 的 ruleA 也是逐细胞判据，口径更可比。
    """
    """跑指定模型，返回 ({model: labels}, kept_mask)。

    CellTypist 会**丢掉**与模型基因集无重叠的细胞，返回的 labels 长度可能小于
    `adata.n_obs`。这里先对每个模型各跑一次，用「两次都保留」的细胞做统一交集，
    再在交集上重跑一次，保证所有模型的 labels 与 kept_mask 严格对齐。
    """
    import celltypist as ct
    keep = np.ones(adata.n_obs, bool)
    for mname in models:
        model = ct.models.Model.load(model=f"{mname}.pkl")
        pred = ct.annotate(adata, model=model, majority_voting=majority_vote,
                           over_clustering=None if not majority_vote else "leiden",
                           mode="best match")
        idx = adata.obs_names.get_indexer(pred.predicted_labels.index.astype(str))
        if idx.min() < 0:
            raise ValueError(f"{mname}: CellTypist 返回的细胞名无法回查原始索引")
        m = np.zeros(adata.n_obs, bool)
        m[idx] = True
        keep &= m
    sub = adata[keep].copy()
    overl = None if not majority_vote else "leiden"
    out = {}
    for mname in models:
        model = ct.models.Model.load(model=f"{mname}.pkl")
        p2 = ct.annotate(sub, model=model, majority_voting=majority_vote,
                         over_clustering=overl, mode="best match")
        key = "majority_voting" if majority_vote and "majority_voting" in p2.predicted_labels \
            else "predicted_labels"
        out[mname] = p2.predicted_labels[key].astype(str).to_numpy()
    return out, keep


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dataset", required=True)
    ap.add_argument("--root", required=True)
    ap.add_argument("--outdir", default="results/a7")
    ap.add_argument("--max-donors", type=int, default=0)
    ap.add_argument("--only", default="")
    ap.add_argument("--model-main", default="", help="覆盖主模型名（不含 .pkl）")
    ap.add_argument("--model-second", default="Immune_All_Low")
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    models = MODELS[args.dataset]
    if args.model_main:
        models = [args.model_main] + ([args.model_second] if args.model_second else [])
    # 断言：主模型必须含成纤维类标签，否则本队列的对照无意义（会静默全 0）
    import celltypist as _ct
    _M = _ct.models.Model.load(model=f"{models[0]}.pkl")
    _fib = [c for c in _M.cell_types if FIB_LABELS.search(str(c))]
    if not _fib:
        raise SystemExit(f"模型 {models[0]} 不含成纤维类标签（共 {len(_M.cell_types)} 类），拒绝运行")
    print(f"[a7] dataset={args.dataset} models={models} 主模型 fib 标签 {_fib[:4]}", flush=True)
    rows = []
    t0 = time.time()

    # 供者循环交给各数据集的加载器
    for dn, a, truth, ct in iter_donors(args.dataset, Path(args.root), args.only,
                                        args.max_donors):
        try:
            # **基因名一律不动**（2026-12-13 第四次修正）：A-7 曾三次在这里自行处理
            # var_names（换成 gene_symbol、再 make_unique），每次都与 `a5_gate` 的重名
            # 消歧顺序不同 —— 前 3 个基因名相同、全表的 `-1/-2` 后缀分配不同，
            # score_genes 的对照池随之不同，肺 KNUH01 的 ruleA 从主表的 138 变成 143，
            # rho 也跟着偏。`iter_donors` 已经把 var_names 设成与 `subset_donor`
            # 完全一致的形式，这里**一个字符都不改**。
            a = a.copy()
            # **不做 QC**（2026-12-13 修正，关键）：`a5_gate.py` 对 CELLxGENE 数据直接使用
            # 发布方已 QC 过的矩阵，不额外过滤。首版在这里加了 min_genes=200 / pct_mt<20，
            # 结果同一供者的 ruleA 域与主表完全不同（肺 KNUH01：259 vs 138），
            # rho 也从 0.431 变成 0.431 vs 主表 0.468 —— 两套细胞群，不可比。
            # 本节必须与 A-5/A-6 同口径，故这里一格 QC 都不做。
            truth = np.asarray(truth, dtype=bool)
            if a.n_obs < 300:
                rows.append({"dataset": args.dataset, "donor": dn, "status": "skipped(<300)"})
                continue
            a.layers["counts"] = a.X.copy()
            # CellTypist 内部调用 scipy 的 `.getnnz()`，新版 scipy 的 `csr_array` 没有该方法
            # → 统一转成传统 `csr_matrix`（与 week3 的 `_install_sparse_shim` 同一处理思路）
            if hasattr(a.X, "toarray") or sp.issparse(a.X):
                a.X = sp.csr_matrix(a.X)
            a.X = a.X.astype(np.float32)
            sc.pp.normalize_total(a, target_sum=1e4)
            sc.pp.log1p(a)
            a.X = sp.csr_matrix(a.X)
            a.layers["lognorm"] = a.X.copy()

            # 用本地门控同一套判据（argmax+0.05），保证 B 与主矩阵一致
            sys.path.insert(0, str(Path(__file__).resolve().parent))
            import importlib.util
            spec = importlib.util.spec_from_file_location(
                "a5", Path(__file__).resolve().parent / "a5_gate.py")
            a5 = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(a5)
            a5.score_compartments(a)
            fib_rule = a5.rule_a(a)

            # majority voting 才需要 leiden；best-match 只用 a.X，跑 HVG/PCA/leiden 只会白耗时间
            # （并可能在 seurat_v3 的 loess 拟合里抛错 → 供者被记 error 丢掉，见 MAJORITY_VOTE 注释）
            if MAJORITY_VOTE:
                # BLAS 单线程，避免簇边界翻动（同 a5_gate）
                from threadpoolctl import threadpool_limits
                with threadpool_limits(limits=1, user_api="blas"):
                    sc.pp.highly_variable_genes(a, n_top_genes=int(min(2000, a.n_vars - 1)),
                                                flavor="seurat_v3", layer="counts", subset=False)
                    sc.tl.pca(a, n_comps=min(30, a.n_obs - 1), random_state=0)
                    sc.pp.neighbors(a, n_neighbors=15, n_pcs=min(30, a.n_obs - 1), random_state=0)
                    sc.tl.leiden(a, resolution=0.6, random_state=0, key_added="leiden")
                # CellTypist 的 over_clustering 只认**列名**（列必须是 obs 里的 categorical）
                # 或文件路径；字符串 "leiden" 会被当路径打开 → FileNotFoundError。
                # 首版所有胰腺供者都因此得到全 0 的成纤维预测（静默失败），这里显式转 categorical。
                a.obs["leiden"] = pd.Categorical(a.obs["leiden"].astype(str))
            labs, kept = run_celltypist(a, models, majority_vote=MAJORITY_VOTE)
            main_lab = labs[models[0]]
            fib_ct = np.array([bool(FIB_LABELS.search(str(x))) for x in main_lab])
            peri_ct = np.array([bool(PERI_LABELS.search(str(x))) for x in main_lab])
            fib_hits = np.array([[bool(FIB_LABELS.search(str(x))) for x in labs[m]] for m in labs])
            both_fib = fib_hits.all(axis=0)
            any_fib = fib_hits.any(axis=0)
            # CellTypist 只保留与模型基因集有重叠的细胞 → 必须把三套域都对齐到 kept 上，
            # 否则 Jaccard / 端点会按两套不同的细胞集合计算（首版就在这里崩过）。
            n_dropped = int(a.n_obs - kept.sum())
            truth, fib_rule = truth[kept], fib_rule[kept]

            # 2026-12-16 修正：`pos` 必须与 truth / fib_ct 一样对齐到 kept 的细胞集。
            # 旧代码在全集上算 pos、却用 kept 长度的布尔掩码 `m` 索引：只要掉一个细胞就
            # IndexError。本期所有队列 kept 恒等于全体（否则会报 error 行），故数值不受影响。
            pos = (a5.dense(a[:, "SFRP4"].X) >= 1.0)[kept] if "SFRP4" in a.var_names else None
            rec = {"dataset": args.dataset, "donor": dn, "status": "ok",
                   "n_cells": int(a.n_obs),
                   "n_cells_kept": int(kept.sum()),
                   "n_dropped": n_dropped,
                   "n_fib_author": int(truth.sum()),
                   "n_fib_ruleA": int(fib_rule.sum()),
                   "n_fib_celltypist": int(fib_ct.sum()),
                   "n_peri_celltypist": int(peri_ct.sum()),
                   "model_main": models[0], "model_second": models[1] if len(models) > 1 else "",
                   "frac_both_fib": round(float(both_fib.mean()), 6),
                   "frac_any_fib": round(float(any_fib.mean()), 6)}
            # 三套域两两 Jaccard（这是本节最直接的证据：两个独立实现之间的重叠度）
            rec["jaccard_author_ruleA"] = _jac(truth, fib_rule)
            rec["jaccard_author_celltypist"] = _jac(truth, fib_ct)
            rec["jaccard_ruleA_celltypist"] = _jac(fib_rule, fib_ct)
            if pos is not None:
                for nm, m in (("author", truth), ("ruleA", fib_rule), ("celltypist", fib_ct)):
                    rec[f"sfrp4_frac1_{nm}"] = round(float(pos[m].mean()), 6) if m.sum() else ""
                    rec[f"p_tp_{nm}"] = round(float(pos[m & truth].mean()), 6) if (m & truth).sum() else ""
                    rec[f"n_{nm}"] = int(m.sum())
            # **真实交集计数**（2026-12-14 补，关键）：precision 的分子只能由这个数算。
            # 此前 `a7_summarize.pooled_precision` 用 `p_tp_<dom> × n_<dom>` 当 TP，
            # 而 `p_tp` 是「域内 SFRP4⁺ 比例」，不是「域 ∩ 作者域 的比例」——两者定义不同，
            # 结果把 precision 系统性压低了 2~30 倍（肺 ruleA 0.336 应为 0.744、
            # 胰腺 CellTypist 0.032 应为 0.910），并让「换实现修不好精度」这个论断建立在错值上。
            # 交集本来就在 `_jac` 里算过（sum(a & b)），只是没落盘。现在显式记录。
            rec["n_inter_ruleA"] = int(np.sum(fib_rule & truth))
            rec["n_inter_celltypist"] = int(np.sum(fib_ct & truth))
            rows.append(rec)
            print(f"  [ok] {dn} n={a.n_obs} fib a={rec['n_fib_author']} "
                  f"rA={rec['n_fib_ruleA']} ct={rec['n_fib_celltypist']} "
                  f"J(a,ct)={rec['jaccard_author_celltypist']}", flush=True)
        except Exception as e:                             # noqa: BLE001
            rows.append({"dataset": args.dataset, "donor": dn,
                         "status": f"error: {type(e).__name__}: {e}"})
            print(f"  !! {dn} {type(e).__name__}: {e}", flush=True)
            traceback.print_exc()

    p = out / f"celltypist_{args.dataset}.csv"
    cols = []
    for r in rows:
        for k in r:
            if k not in cols:
                cols.append(k)
    with open(p, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    model_md5 = {}
    try:
        import celltypist as _ct
        _mdir = Path(getattr(_ct.models, "models_path", ""))
        for mname in models:
            mp = _mdir / f"{mname}.pkl"
            if mp.is_file():
                model_md5[mname] = hashlib.md5(mp.read_bytes()).hexdigest()
    except Exception as e:                             # noqa: BLE001
        model_md5["_error"] = f"{type(e).__name__}: {e}"
    json.dump({"generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
               "dataset": args.dataset, "models": models, "model_md5": model_md5,
               "majority_vote": MAJORITY_VOTE,
               "celltypist": __import__("celltypist").__version__,
               "python": platform.python_version(), "scanpy": sc.__version__,
               "n_rows": len(rows), "elapsed_sec": round(time.time() - t0, 1)},
              open(out / f"celltypist_{args.dataset}_meta.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=2)
    print(f"\n写出 {p}（{len(rows)} 行，{time.time()-t0:.0f}s）")
    return 0


def _jac(a, b):
    u = int(np.sum(a | b))
    return round(float(np.sum(a & b) / u), 6) if u else ""


def iter_donors(dataset, root, only, max_donors):
    """按数据集切片；truth 一律用 PAT_FIB 正则，与 a5_gate 同源。"""
    keep = set(x.strip() for x in only.split(",") if x.strip())
    if dataset in ("01ff5cf0", "31f657dc", "05a8c945"):
        a_all = ad.read_h5ad(root, backed="r")
        # 列名按数据集不同：CELLxGENE 2025 schema 用 `gene_symbol`，旧版用 `gene_symbols`，
        # 只认 `gene_symbols` 会让 var_names 停在 Ensembl ID → CellTypist 报「无基因重叠」。
        sym = None
        for c in ("gene_symbol", "gene_symbols", "feature_name"):
            if c in a_all.var.columns:
                sym = a_all.var[c].astype(str).to_numpy()
                break
        if sym is None:
            sym = np.array([str(x) for x in a_all.var_names])
        pid = a_all.obs["donor_id"].astype(str).to_numpy()
        ct = a_all.obs["cell_type"].astype(str).to_numpy()
        src = a_all.raw.X if a_all.raw is not None else a_all.X
        donors = sorted(set(pid))
        if keep:
            donors = [d for d in donors if d in keep]
        if max_donors:
            donors = donors[:max_donors]
        # 直接用 a5_gate.subset_donor 造 AnnData：基因名重名消歧、obs 索引、
        # var 列全部与主表严格一致，避免本节与 A-5 两条流水线在 `score_genes`
        # 的对照池上分叉（见 main() 里那段注释）。
        import importlib.util as _ilu
        _sp = _ilu.spec_from_file_location("a5x", Path(__file__).resolve().parent / "a5_gate.py")
        _a5 = _ilu.module_from_spec(_sp)
        _sp.loader.exec_module(_a5)
        srcobj = a_all if a_all.raw is None else a_all
        for dn in donors:
            m = pid == dn
            ann = _a5.subset_donor(srcobj, m)
            t = np.array([bool(re.search(PAT_FIB, str(x), re.I)) for x in ct[m]])
            yield dn, ann, t, ct[m]
        return
    raise SystemExit(f"未实现的 dataset: {dataset}")


if __name__ == "__main__":
    sys.exit(main())
