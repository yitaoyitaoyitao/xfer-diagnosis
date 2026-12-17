#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
a5_discover_tissue.py — A-5 注释可用性预筛 · 第 2 步（跨组织候选池发现）

为什么需要这一步：week3/data_scan/cohort_all.csv 的 83 系列是"TNBC 专项"扫描得到的，
组织全是 breast。而 A-5 要求覆盖 乳腺/肺/胰腺/结直肠，现有池无法供给非乳腺组织，
必须另建候选池 —— 这不是"扩容失败"，是池子本来就不是为此设计的。

做法（全部可复现，带本地缓存）：
  1. esearch db=gds：tissue AND 单细胞 AND "Expression profiling by high throughput sequencing"
  2. 每个 GSE 取 series brief（targ=self）→ 标题/摘要/设计/样本数
  3. 每个 GSE 取逐样本 brief（targ=gsm）→ 逐样本 characteristics + supplementary 文件名
  4. 判定：逐细胞矩阵证据等级 / 分选状态 / 注释线索 / 供者数 / 10x 化学版本

输出：results/coupling/benchmark/A5_discover_<tissue>.csv
用法：python a5_discover_tissue.py --tissue lung pancreas colorectal --per-tissue 30
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import ssl
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

_CTX = ssl.create_default_context()
_CTX.check_hostname = False
_CTX.verify_mode = ssl.CERT_NONE

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
ACCGI = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
CACHE = Path(os.environ.get("A5_CACHE") or (Path(tempfile.gettempdir()) / "a5_cache"))
OUTDIR = Path(__file__).resolve().parents[1] / "results" / "coupling" / "benchmark"

UA = {"User-Agent": "sfrp4-a5-prescreen/1.0 (academic use)"}

TISSUE_Q = {
    "lung": '(lung OR NSCLC OR "non-small cell lung")',
    "pancreas": '(pancrea* OR PDAC OR "pancreatic ductal")',
    "colorectal": '(colorectal OR colon OR rectal OR CRC)',
    "breast": '(breast OR mammary)',
}

# ---- supplementary 文件名信号 ----
H5 = re.compile(r"\.h5(ad)?$", re.I)
RDS = re.compile(r"\.rds$|\.rda$", re.I)
BARCODES = re.compile(r"barcode", re.I)
MATRIX = re.compile(r"matrix", re.I)
ATAC = re.compile(r"fragment|peaks|\.bed$|scatac", re.I)
BULK = re.compile(r"featurecount|rsem|tpm|fpkm|cpm|salmon|kallisto|counts\.(csv|txt)|\.bw$", re.I)
ANNOT = re.compile(
    r"(^|[_\-.])meta(data)?([_\-.]|$)|annot|cell[_\-]?type|celltype|"
    r"(^|[_\-.])label|cluster|seurat|(^|[_\-.])ident",
    re.I,
)
SORT = re.compile(
    r"cd45\s*[\+\-\u2212]|epcam\s*[\+\-\u2212]|facs|flow[\s\-]?sort|sorted|sorting|beads|"
    r"enrich|deplet|lin\s*[\-\u2212]|magnetic|cd3\s*[\+\-\u2212]",
    re.I,
)
NOSORT = re.compile(r"unsort|total cells|all cells|no sort|not sort|whole|unsorted", re.I)
DONOR = re.compile(r"^\s*(patient|donor|case|subject|individual|sample id|patient id)\s*:", re.I)


def fetch(url: str, tries: int = 4) -> str:
    CACHE.mkdir(parents=True, exist_ok=True)
    key = re.sub(r"[^A-Za-z0-9_.-]", "_", url.split("?", 1)[-1])[:180]
    p = CACHE / key
    if p.exists() and p.stat().st_size > 200:
        return p.read_text(encoding="utf-8", errors="replace")
    last = None
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            txt = urllib.request.urlopen(req, timeout=60, context=_CTX).read().decode(
                "utf-8", "replace"
            )
            p.write_text(txt, encoding="utf-8")
            time.sleep(0.35)
            return txt
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (i + 1))
    print(f"  [warn] fetch failed: {url} ({last})", file=sys.stderr)
    return ""


def esearch_gse(query: str, retmax: int) -> list[str]:
    url = (
        f"{EUTILS}/esearch.fcgi?db=gds&term={urllib.parse.quote(query)}"
        f"&retmax={retmax}&retmode=json&sort=relevance"
    )
    txt = fetch(url)
    try:
        ids = json.loads(txt)["esearchresult"]["idlist"]
    except Exception:  # noqa: BLE001
        return []
    # GDS uid 形如 200123456 -> GSE123456
    out = []
    for i in ids:
        if i.startswith("200"):
            out.append("GSE" + i[3:])
    return out


def parse_fields(txt: str, field: str) -> list[str]:
    pat = re.compile(r"^!" + re.escape(field) + r"\s*=\s*(.*)$", re.M)
    return [m.strip() for m in pat.findall(txt)]


def series_info(gse: str) -> dict:
    txt = fetch(f"{ACCGI}?acc={gse}&targ=self&form=text&view=brief")
    if not txt:
        return {}
    d = {
        "gse": gse,
        "title": (parse_fields(txt, "Series_title") or [""])[0],
        "summary": " ".join(parse_fields(txt, "Series_summary")),
        "design": " ".join(parse_fields(txt, "Series_overall_design")),
        "type": (parse_fields(txt, "Series_type") or [""])[0],
        "n_sample": len(parse_fields(txt, "Series_sample_id")),
        "platform": ",".join(sorted(set(parse_fields(txt, "Series_platform_id")))),
        "pubmed": ",".join(parse_fields(txt, "Series_pubmed_id")),
        "series_supp": ";".join(Path(s).name for s in parse_fields(txt, "Series_supplementary_file")),
    }
    return d


def mtype(files: list[str]) -> str:
    if not files:
        return "none"
    if any(H5.search(x) for x in files):
        return "confident:h5"
    if any(RDS.search(x) for x in files):
        return "confident:rds"
    if any(BARCODES.search(x) for x in files) and any(MATRIX.search(x) for x in files):
        return "confident:mtx"
    if any(ATAC.search(x) for x in files):
        return "excluded:atac"
    if any(BULK.search(x) for x in files):
        return "excluded:bulk"
    if any(MATRIX.search(x) for x in files):
        return "ambiguous:matrix_only"
    if any(re.search(r"\.(csv|tsv|txt)(\.gz)?$", x, re.I) for x in files):
        return "ambiguous:table"
    return "none"


def sample_info(gse: str, series_supp: list[str] | None = None) -> dict:
    txt = fetch(f"{ACCGI}?acc={gse}&targ=gsm&form=text&view=brief")
    if not txt:
        return {}
    # 按 ^SAMPLE 切块
    blocks = re.split(r"^\^SAMPLE\s*=\s*", txt, flags=re.M)[1:]
    supp, chars, protos, titles = [], [], [], []
    for b in blocks:
        acc = b.split("\n", 1)[0].strip()
        supp += [Path(s).name for s in parse_fields(b, "Sample_supplementary_file")]
        chars += parse_fields(b, "Sample_characteristics_ch1")
        protos += parse_fields(b, "Sample_extract_protocol_ch1")
        titles += [(acc, (parse_fields(b, "Sample_title") or [""])[0])]
    blob = " ".join(chars + protos + [t for _, t in titles])
    series_supp = series_supp or []

    # 供者去重
    donors = set()
    for c in chars:
        if DONOR.match(c):
            donors.add(c.split(":", 1)[1].strip().lower())
    if not donors:
        for acc, t in titles:
            donors.add(re.sub(r"[_\-].*$", "", t).strip().lower())

    chem = "unknown"
    p = " ".join(protos)
    if re.search(r"smart[\s\-]?seq", p, re.I):
        chem = "Smart-seq2"
    elif re.search(r"5\s*['\u2032]", p) and re.search(r"chromium|10x", p, re.I):
        chem = "10x_5prime"
    elif re.search(r"3\s*['\u2032]", p) and re.search(r"chromium|10x", p, re.I):
        chem = "10x_3prime"
    elif re.search(r"chromium|10x", p, re.I):
        chem = "10x_unspecified"
    elif re.search(r"drop[\s\-]?seq", p, re.I):
        chem = "Drop-seq"

    # 矩阵证据优先取 GSM 级；GSM 级为 none 时才看 series 级，并记录来源层级
    mt_gsm = mtype(supp)
    mt_ser = mtype(series_supp)
    if mt_gsm.startswith("confident"):
        mt, lvl = mt_gsm, "gsm"
    elif mt_ser.startswith("confident"):
        mt, lvl = mt_ser, "series"
    else:
        mt, lvl = (mt_gsm if mt_gsm != "none" else mt_ser), "gsm"
    all_files = supp + series_supp
    annot = sorted({s for s in all_files if ANNOT.search(s)})

    return {
        "n_gsm_scanned": len(blocks),
        "matrix_type": mt,
        "matrix_level": lvl,
        "chem": chem,
        "n_donors_est": len([d for d in donors if d]),
        "annot_files_n": len(annot),
        "annot_example": ";".join(annot[:2])[:100],
        "sort_state": (
            "unsorted_stated"
            if NOSORT.search(blob)
            else ("sorted_or_enriched" if SORT.search(blob) else "unknown")
        ),
        "ctype_in_char": int(bool(re.search(r"cell[\s\-]?type\s*:", blob, re.I))),
    }


def run_tissue(tissue: str, per_tissue: int, workers: int) -> list[dict]:
    q = (
        f"{TISSUE_Q[tissue]} AND (\"single cell\" OR \"single-cell\" OR scRNA OR 10x OR Chromium) "
        f'AND "Homo sapiens"[Organism] AND gse[Entry Type] '
        f'AND "Expression profiling by high throughput sequencing"[DataSet Type]'
    )
    print(f"\n=== {tissue} ===")
    print(f"query: {q}")
    gses = esearch_gse(q, per_tissue)
    print(f"召回 GSE: {len(gses)} -> {', '.join(gses[:12])}{' ...' if len(gses) > 12 else ''}")

    def work(g):
        s = series_info(g)
        if not s:
            return None
        ser = [x for x in (s.get("series_supp") or "").split(";") if x]
        m = sample_info(g, ser)
        s.update(m)
        s["tissue"] = tissue
        return s

    with ThreadPoolExecutor(max_workers=workers) as ex:
        rows = [r for r in ex.map(work, gses) if r]
    print(f"成功解析: {len(rows)}")
    return rows


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissue", nargs="+", default=["lung", "pancreas", "colorectal"])
    ap.add_argument("--per-tissue", type=int, default=30)
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()

    OUTDIR.mkdir(parents=True, exist_ok=True)
    allrows = []
    for t in a.tissue:
        rows = run_tissue(t, a.per_tissue, a.workers)
        if not rows:
            continue
        cols = [
            "gse", "tissue", "title", "type", "platform", "n_sample", "n_gsm_scanned",
            "matrix_type", "matrix_level", "chem", "n_donors_est", "sort_state", "annot_files_n",
            "annot_example", "ctype_in_char", "pubmed", "series_supp",
        ]
        out = OUTDIR / f"A5_discover_{t}.csv"
        with open(out, "w", encoding="utf-8-sig", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
            w.writeheader()
            for r in sorted(rows, key=lambda x: (x.get("matrix_type", "").startswith("confident") is False,
                                                 -x.get("annot_files_n", 0))):
                w.writerow(r)
        allrows += rows
        good = [r for r in rows if r.get("matrix_type", "").startswith("confident")]
        print(f"  {t}: 逐细胞可信 {len(good)} / {len(rows)}；有注释线索 "
              f"{len([r for r in good if r['annot_files_n'] or r['ctype_in_char']])}；写出 {out}")

    print(f"\n合计解析系列: {len(allrows)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
