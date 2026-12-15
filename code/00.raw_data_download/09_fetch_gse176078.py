#!/usr/bin/env python
"""
扩样本 第 1 步：GSE176078（Wu et al. Nat Genet 2021）准备为独立验证队列。

为什么要这个数据集
------------------
GSE161529 的 TNBC 只有 8 例，留一法脆弱（37 次剔除仅 22 次仍显著）。
本队列提供 9 例 TNBC + 12 例纯 ER+（另有 3 例 HER2+ 与 2 例 HER2+/ER+ 双阳），
可在**同一平台**内独立检验两件事：
  1) SFRP4+ CAF 占比在 TNBC 与 ER+ 之间是否不同（对应 week3 的 p=0.74）；
  2) TNBC 内的状态轴（myCAF / iCAF / CD274）能否跨队列复现（方案关键点四）。

**必须写明的前提**：GSE176078 的 26 例全部是原发肿瘤，**没有正常乳腺组织**。
因此本数据集不能扩充 "TNBC vs Normal" 主对比的 Normal 臂，主对比 n 不变。
任何把它当作"扩了主对比样本量"的说法都是错的。

数据结构（实测，非推测）
------------------------
每个 GSM 一个 tar.gz，解压得 <CID>/ 目录，内含：
    count_matrix_sparse.mtx    gene x cell（10x 标准方向，29733 x n_cell）
    count_matrix_genes.tsv     单列基因名（不是 10x 的两列格式）
    count_matrix_barcodes.tsv  条形码，带 <CID>_ 前缀
    metadata.csv               作者注释：celltype_major / celltype_minor / subtype
文件名不符合 read_10x_mtx 的默认约定，故本步重建标准三件套
（matrix.mtx / genes.tsv / barcodes.tsv），使 week3 的 02 脚本可**原样复用**，
保证 QC 与注释口径与 GSE161529 完全一致。作者 metadata 单独保留，
只用于注释一致性交叉验证，不参与主指标计算。

用法
----
    python 09_fetch_gse176078.py --outdir data --workers 4
"""

import argparse
import hashlib
import json
import re
import shutil
import tarfile
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SUPPL = ("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5354nnn/"
         "{gsm}/suppl/{gsm}_{cid}.tar.gz")
SOFT = ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
        "?acc={gsm}&targ=self&form=text&view=brief")

# 26 个 GSM 的 CID 编号（来自 GEO filelist.txt，已核对）
SAMPLES = [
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


def norm_label(raw):
    """把 GEO clinical_subtype 映射成互斥的四臂。

    'HER2+/ER+' 是双阳，**不并入 ER+ 对照臂**：对照臂一旦混入 HER2 扩增样本，
    "TNBC 是否特有" 这个判断就被污染。双阳单列，样本量小，只作描述。
    """
    r = (raw or "").strip()
    if r == "TNBC":
        return "TNBC"
    if r == "HER2+/ER+":
        return "HER2plus_ERplus"
    if r == "HER2+":
        return "HER2plus"
    if r == "ER+":
        return "ERplus"
    return "UNKNOWN"


def fetch_label(gsm):
    req = urllib.request.Request(SOFT.format(gsm=gsm),
                                 headers={"User-Agent": "curl/8"})
    with urllib.request.urlopen(req, timeout=40) as f:
        txt = f.read().decode("utf-8", "replace")
    m = re.search(r"clinical_subtype:\s*(.+)", txt)
    raw = m.group(1).strip() if m else ""
    return raw, norm_label(raw)


def sha256(path, buf=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            b = f.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def download(url, dest, tries=3):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 1 << 20:
        return dest.stat().st_size
    tmp = dest.with_suffix(dest.suffix + ".part")
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, 1 << 20)
            tmp.replace(dest)
            return dest.stat().st_size
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(3 * (k + 1))
    raise RuntimeError(f"下载失败 {url}: {last}")


def to_10x(sample_dir):
    """把作者的 mtx 三件套重建为标准 10x 命名，供 read_10x_mtx 直接读取。

    genes.tsv 原文件只有一列基因名，而 read_10x_mtx 需要 id + symbol 两列；
    这里 id 与 symbol 同值，等价于 var_names 用基因名（与 GSE161529 一致）。
    """
    m = sample_dir / "count_matrix_sparse.mtx"
    g = sample_dir / "count_matrix_genes.tsv"
    b = sample_dir / "count_matrix_barcodes.tsv"
    for p in (m, g, b):
        if not p.exists():
            raise FileNotFoundError(f"缺少 {p}")
    (sample_dir / "matrix.mtx").write_bytes(m.read_bytes())
    genes = [x.strip() for x in g.read_text(encoding="utf-8", errors="replace").splitlines() if x.strip()]
    with open(sample_dir / "genes.tsv", "w", encoding="utf-8") as f:
        for x in genes:
            f.write(f"{x}\t{x}\n")
    (sample_dir / "barcodes.tsv").write_bytes(b.read_bytes())
    return len(genes)


def prepare_one(gsm, cid, outdir, label):
    raw = outdir / "raw"
    work = outdir / "_tmp"
    work.mkdir(parents=True, exist_ok=True)
    tgz = outdir / "tar" / f"{gsm}_{cid}.tar.gz"
    tgz.parent.mkdir(parents=True, exist_ok=True)
    size = download(SUPPL.format(gsm=gsm, cid=cid), tgz)

    dest = raw / gsm
    if dest.exists():
        shutil.rmtree(dest)
    with tarfile.open(tgz, "r:gz") as t:
        t.extractall(work / gsm)
    inner = work / gsm / cid
    if not inner.exists():
        cands = [p for p in (work / gsm).iterdir() if p.is_dir()]
        if not cands:
            raise RuntimeError(f"{gsm} 解压后无目录")
        inner = cands[0]
    shutil.move(str(inner), str(dest))
    shutil.rmtree(work / gsm, ignore_errors=True)

    n_gene = to_10x(dest)
    meta = dest / "metadata.csv"
    n_cell = sum(1 for _ in open(dest / "barcodes.tsv", encoding="utf-8", errors="replace"))
    return {
        "gsm": gsm, "title": cid, "label": label, "patient": cid,
        "dir": str(dest), "tar_bytes": size, "sha256_tar": sha256(tgz),
        "n_gene": n_gene, "n_cell_raw": n_cell,
        "has_author_meta": bool(meta.exists()),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--skip-download", action="store_true")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print("① 抓取 26 例的 clinical_subtype ...", flush=True)
    labels = {}
    for gsm, cid in SAMPLES:
        raw, lab = fetch_label(gsm)
        labels[gsm] = (raw, lab)
        print(f"   {gsm} {cid:10s} {raw or '(空)':14s} -> {lab}", flush=True)

    man = []
    if args.skip_download:
        rows_path = outdir / "manifest.tsv"
        if rows_path.exists():
            import pandas as pd
            man = pd.read_csv(rows_path, sep="\t").to_dict("records")
            print(f"\n跳过下载，读入既有清单 {len(man)} 行")
    if not man:
        print(f"\n② 并发下载并整理（workers={args.workers}）...", flush=True)
        def job(item):
            gsm, cid = item
            try:
                rec = prepare_one(gsm, cid, outdir, labels[gsm][1])
                print(f"   [ok] {gsm} {cid} {rec['tar_bytes'] / 1e6:.1f}MB "
                      f"{rec['n_cell_raw']} cells", flush=True)
                return rec
            except Exception as e:  # noqa: BLE001
                print(f"   [fail] {gsm} {cid}: {type(e).__name__}: {e}", flush=True)
                return None

        with ThreadPoolExecutor(max_workers=args.workers) as ex:
            for r in ex.map(job, SAMPLES):
                if r:
                    man.append(r)

    import pandas as pd
    df = pd.DataFrame(man)
    order = ["gsm", "title", "label", "patient", "dir", "n_gene", "n_cell_raw",
             "tar_bytes", "sha256_tar", "has_author_meta"]
    df = df[[c for c in order if c in df]].sort_values("label")
    df.to_csv(outdir / "manifest.tsv", sep="\t", index=False)

    summary = (df.groupby("label")
                 .agg(n=("gsm", "count"), cells=("n_cell_raw", "sum"),
                      median_cells=("n_cell_raw", "median"))
                 .round(0))
    print("\n③ 队列构成（GEO clinical_subtype，四臂互斥）")
    print(summary.to_string())

    info = {
        "dataset": "GSE176078",
        "citation": "Wu SZ et al. Nat Genet 2021;53:1334-1347",
        "platform": "GPL18573 Illumina NextSeq 500, 10x Chromium 3'/5' v2",
        "genome": "GRCh38 (Cell Ranger v2.0)",
        "n_samples": int(len(df)),
        "has_normal_tissue": False,
        "note": "全部为原发肿瘤，无正常乳腺组织；不能扩充 TNBC vs Normal 的 Normal 臂",
        "labels": {k: v[0] for k, v in labels.items()},
        "normalized_labels": df.groupby("label").size().to_dict(),
        "time": time.strftime("%Y-%m-%d %H:%M:%S"),
    }
    (outdir / "fetch_info.json").write_text(
        json.dumps(info, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n已写出 {outdir / 'manifest.tsv'} 与 {outdir / 'fetch_info.json'}")


if __name__ == "__main__":
    main()
