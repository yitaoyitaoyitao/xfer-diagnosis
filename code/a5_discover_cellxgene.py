#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
a5_discover_cellxgene.py — A-5 注释可用性预筛 · 第 3 步（CELLxGENE 候选短名单）

为什么要有这一步：第 2 步证明 GEO 路线在 30 系列深度上几乎筛不出"带作者注释"的数据集——
GEO 的 supplementary 里通常只有矩阵（甚至只有 RAW.tar），细胞类型注释多在论文附表、
Zenodo 或 CELLxGENE。CELLxGENE 的 schema 强制要求 obs 里有 cell_type 与 donor_id，
所以它是"注释可用性"最高的来源，也是 A-5 唯一能按注释粒度做预筛的地方。

流程：
  1. /curation/v1/collections 索引 → 按 tissue 标签筛（只留本任务四种组织）
  2. 逐 collection 取详情（带缓存）→ 每个 dataset 有 title / cell_count / assay /
     disease / cell_type / donor_id / suspension_type
  3. 打分排序：有 cell_type、有 donor_id、10x、细胞数在可用区间、非 pre-analysis

输出：results/coupling/benchmark/A5_cellxgene_candidates.csv
"""
from __future__ import annotations

import csv
import json
import os
import re
import ssl
import sys
import tempfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

_CTX = ssl.create_default_context()
_CTX.check_hostname = False
_CTX.verify_mode = ssl.CERT_NONE

API = "https://api.cellxgene.cziscience.com/curation/v1"
CACHE = Path(os.environ.get("A5_CACHE") or (Path(tempfile.gettempdir()) / "a5_cache"))
OUTDIR = Path(__file__).resolve().parents[1] / "results" / "coupling" / "benchmark"
UA = {"User-Agent": "sfrp4-a5-prescreen/1.0"}

TISSUE_PAT = {
    "lung": re.compile(r"^lung|lung |pulmonary", re.I),
    "pancreas": re.compile(r"pancrea", re.I),
    "colorectal": re.compile(r"colon|colorect|rectal|large intestine|caecum|cecum|sigmoid", re.I),
    "breast": re.compile(r"breast|mammary", re.I),
}


def fetch_json(url: str, tries: int = 4) -> dict:
    CACHE.mkdir(parents=True, exist_ok=True)
    p = CACHE / (re.sub(r"[^A-Za-z0-9_.-]", "_", url.split("/v1/")[-1])[:180] + ".json")
    if p.exists() and p.stat().st_size > 100:
        try:
            return json.loads(p.read_text(encoding="utf-8"))
        except Exception:  # noqa: BLE001
            pass
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            raw = urllib.request.urlopen(req, timeout=90, context=_CTX).read().decode("utf-8")
            p.write_text(raw, encoding="utf-8")
            time.sleep(0.25)
            return json.loads(raw)
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.2 * (i + 1))
    print(f"  [warn] {url} -> {last}", file=sys.stderr)
    return {}


def labels(field) -> list[str]:
    if not field:
        return []
    return [x.get("label", "") for x in field if isinstance(x, dict)]


def main() -> int:
    ap_tissues = sys.argv[1:] or ["lung", "pancreas", "colorectal", "breast"]
    idx = fetch_json(f"{API}/collections")
    if not idx:
        print("collections index failed", file=sys.stderr)
        return 1
    print(f"collections: {len(idx)}")

    # 1) 索引层按组织筛（tissue 标签在 dataset 上，不在 collection 上）
    picked = {}
    for c in idx:
        hit = False
        for d in c.get("datasets") or []:
            tl = " ; ".join(labels(d.get("tissue")))
            if any(t in ap_tissues and pat.search(tl) for t, pat in TISSUE_PAT.items()):
                hit = True
                break
        if hit:
            picked[c["collection_id"]] = c
    print(f"命中组织的 collection: {len(picked)}")

    # 2) 逐 collection 取详情
    def work(cid):
        return cid, fetch_json(f"{API}/collections/{cid}")

    rows = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        for cid, det in ex.map(work, list(picked)):
            if not det:
                continue
            cname = det.get("name") or ""
            cdoi = det.get("doi") or ""
            for d in det.get("datasets") or []:
                tis = labels(d.get("tissue"))
                if not any(any(p.search(x) for p in TISSUE_PAT.values()) for x in tis):
                    continue
                if "Homo sapiens" not in labels(d.get("organism")):
                    continue  # 只留人源
                match_t = [
                    t for t, p in TISSUE_PAT.items() if any(p.search(x) for x in tis)
                ]
                ct = labels(d.get("cell_type"))
                assays = labels(d.get("assay"))
                dis = labels(d.get("disease"))
                donors = d.get("donor_id") or []
                cc = d.get("cell_count") or 0
                h5ad_mb = 0
                for a in d.get("assets") or []:
                    if str(a.get("filetype", "")).upper() == "H5AD":
                        h5ad_mb = round((a.get("filesize") or 0) / 1e6, 1)
                tt = " ".join([d.get("title") or "", cname])
                # 亚群/分选标志：标题里出现单一谱系，说明只放了一个 compartment
                subset = bool(
                    re.search(
                        r"\b(T, ?NK|T cells?|B cells?|Stromal|Epithelial|Immune|Endotheli|"
                        r"Mesenchymal|Myeloid|Fibroblast|Perivascular|Vascular|Leukocyte)\b",
                        tt,
                        re.I,
                    )
                )
                tumor = bool(re.search(r"carcinom|adenocarcinom|tumor|tumour|neoplas|cancer", " ".join(dis), re.I))
                rows.append(
                    {
                        "dataset_id": d.get("dataset_id"),
                        "title": (d.get("title") or cname)[:120],
                        "collection": cname[:90],
                        "doi": cdoi,
                        "tissue_tags": ";".join(match_t),
                        "tissue_raw": ";".join(tis)[:70],
                        "cell_count": cc,
                        "n_donors": len(donors),
                        "n_cell_types": len(ct),
                        "cell_types": ";".join(ct)[:500],
                        "assay": ";".join(assays)[:60],
                        "disease": ";".join(dis)[:50],
                        "suspension": ";".join(labels(d.get("suspension")) or [])[:20],
                        "organism": ";".join(labels(d.get("organism")))[:20],
                        "h5ad_mb": h5ad_mb,
                        "is_subset": int(subset),
                        "has_tumor": int(tumor),
                        "is_pre_analysis": d.get("is_pre_analysis"),
                        "has_donor_id": int(len(donors) > 0),
                        "has_cell_type": int(len(ct) > 0),
                    }
                )
    print(f"候选 dataset: {len(rows)}")

    # 3) 打分：可用性 = 有注释 × 有供者 × 10x × 细胞数区间
    def score(r):
        s = 0
        s += 3 if r["has_cell_type"] else 0
        s += 3 if r["has_donor_id"] else 0
        s += 2 if re.search(r"10x|chromium", r["assay"], re.I) else 0
        cc = r["cell_count"] or 0
        s += 2 if 20_000 <= cc <= 400_000 else (1 if cc > 400_000 else 0)
        s += 1 if r["n_cell_types"] >= 8 else 0
        s -= 2 if r["is_pre_analysis"] else 0
        s -= 2 if re.search(r"nucle", r["suspension"], re.I) else 0  # 单核另算
        return s

    for r in rows:
        r["score"] = score(r)

    rows.sort(key=lambda r: (-r["score"], r["tissue_tags"], -(r["cell_count"] or 0)))
    OUTDIR.mkdir(parents=True, exist_ok=True)
    out = OUTDIR / "A5_cellxgene_candidates.csv"
    cols = list(rows[0].keys()) if rows else []
    with open(out, "w", encoding="utf-8-sig", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols)
        w.writeheader()
        w.writerows(rows)

    print()
    for t in ap_tissues:
        sub = [r for r in rows if t in r["tissue_tags"]]
        top = [r for r in sub if r["score"] >= 8]
        print(f"{t:12s} 候选 {len(sub):3d}  高可用(score>=8) {len(top):3d}")
        for r in top[:5]:
            print(
                f"    {r['dataset_id'][:8]} cells={r['cell_count']:>7} donors={r['n_donors']:>3} "
                f"ct={r['n_cell_types']:>2} {r['assay'][:22]:<22} {r['title'][:52]}"
            )
    print(f"\n写出 {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
