#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
01_fetch_geo.py  (v2, 2026-12-12 修订)
======================================
Week-3 裁决性验证 —— 第 1 步：获取 GSE161529 样本清单并下载 Normal / TNBC 样本。

v2 相对 v1 的三处实质修改（均来自 v1 在 DSH 实跑时的实测结果）
-------------------------------------------------------------
1. **features.tsv.gz 是系列级共享文件，不是每样本一个。**
   GSE161529 每个 GSM 只发布 barcodes.tsv.gz + matrix.mtx.gz 两个文件（69 个 GSM 全部如此，
   2×69=138 条 supplementary_file 记录已核实），全部样本共用
   GSE161529_features.tsv.gz（270 KB）。v1 要求三件套齐全，会把所有样本判为缺失而全军覆没。
   v2 先下载共享 features 一次，再复制进每个样本目录，凑成 sc.read_10x_mtx 需要的三件套。

2. **分类改为按 characteristics 字段判定，不再对全文做关键词匹配。**
   GSE161529 有结构化的 "cancer type" 与 "cell population" 字段，直接读这两个字段最可靠。
   v1 的全文关键词法把 "Triple negative BRCA1 tumour"（4 例）当成 BRCA1 携带者排除，
   又把 8 例 "Epithelial" 富集文库混进 Normal，实际纳入的 TNBC 只剩 4 例。

3. **只取 cell population == Total 的文库，避免患者重复计数。**
   同一患者的正常乳腺常同时有 Total 与 Epithelial 两个文库（GSE161529 中 6 例患者如此），
   Epithelial 富集文库的成纤维细胞本就极少，会系统性压低成纤维占比并造成伪重复。
   限制为 Total 后：Normal 13 例（13 位患者，一人一库）、TNBC 8 例（4 散发 + 4 BRCA1）。

数据规模（实测）
----------------
    Normal Total  13 例，约 63,970 细胞
    TNBC   Total   8 例，约 65,376 细胞（含 4 例 BRCA1 型）
    共享 features  270 KB；全部下载量约 0.6–1.2 GB（取决于 mtx 压缩率）

用法
----
    python 01_fetch_geo.py --outdir data --list-only            # 只看分类，不下载
    python 01_fetch_geo.py --outdir data                        # 下载 Normal + TNBC
    python 01_fetch_geo.py --outdir data --include-er            # 另加 ER+ 对照臂（19 例）
    python 01_fetch_geo.py --outdir data --use-override          # 用人工修正的分类

输出
----
    data/sample_titles.tsv        69 个 GSM 的 title / 字段 / 自动分类 / 理由
    data/manifest.tsv             纳入样本：gsm, title, label, subgroup, patient, dir, n_files
    data/raw/_shared/GSE161529_features.tsv.gz   共享 features
    data/raw/<GSM>/{barcodes,features,matrix}.tsv.gz / .mtx.gz
    data/download_failures.tsv    失败清单（若有）
"""

import argparse
import gzip
import os
import re
import shutil
import sys
import time
import urllib.error
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

ACC = "GSE161529"
SERIES = "GSE161nnn"
GSM_SOFT_URL = ("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi"
                "?acc={acc}&targ=gsm&form=text&view=brief")
FEATURES_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/%s/%s/suppl/"
                "%s_features.tsv.gz" % (SERIES, ACC, ACC))

CANON = {
    "barcodes": "barcodes.tsv.gz",
    "features": "features.tsv.gz",
    "genes": "features.tsv.gz",
    "matrix": "matrix.mtx.gz",
}

# 纳入 / 排除的全部规则都在 classify() 里，一目了然
PRIMARY_LABELS = ("Normal", "TNBC")


def log(msg):
    print("[%s] %s" % (time.strftime("%H:%M:%S"), msg), flush=True)


# ---------------------------------------------------------------- 网络与校验
def fetch_text(url, retries=6, timeout=120):
    last = None
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:  # noqa: BLE001
            last = e
            wait = min(2 ** i, 30)
            log("  重试 %d/%d 失败（%s: %s），%ds 后再试" % (i + 1, retries, type(e).__name__, e, wait))
            time.sleep(wait)
    raise RuntimeError("抓取失败：%s —— %s" % (url, last))


def gzip_ok(path):
    try:
        with gzip.open(path, "rb") as f:
            f.read(1 << 20)
        return True
    except Exception:  # noqa: BLE001
        return False


def human(n):
    for unit in ["B", "KB", "MB", "GB"]:
        if n < 1024:
            return "%.1f%s" % (n, unit)
        n /= 1024.0
    return "%.1fTB" % n


def download_file(url, dest, retries=6):
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0 and gzip_ok(dest):
        return True, "skip"
    tmp = dest.with_name(dest.name + ".part")
    for i in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=300) as r, open(tmp, "wb") as f:
                shutil.copyfileobj(r, f, length=1 << 20)
            if not gzip_ok(tmp):
                raise IOError("gzip 完整性校验未通过")
            tmp.replace(dest)
            return True, "ok:%s" % human(dest.stat().st_size)
        except Exception as e:  # noqa: BLE001
            if tmp.exists():
                tmp.unlink()
            wait = min(2 ** i, 60)
            log("  下载重试 %d/%d（%s: %s），%ds" % (i + 1, retries, type(e).__name__, e, wait))
            time.sleep(wait)
    return False, "fail"


# ---------------------------------------------------------------- SOFT 解析
def parse_soft(text):
    """切分成样本块，抽出 title / characteristics(键值) / 补充文件。"""
    samples = []
    for b in re.split(r"^\^SAMPLE = ", text, flags=re.M)[1:]:
        lines = b.splitlines()
        if not lines:
            continue
        rec = {"gsm": lines[0].strip(), "title": "", "fields": {}, "chars": [], "files": []}
        for ln in lines[1:]:
            if ln.startswith("!Sample_title = "):
                rec["title"] = ln.split("=", 1)[1].strip()
            elif ln.startswith("!Sample_characteristics_ch1 = "):
                val = ln.split("=", 1)[1].strip()
                rec["chars"].append(val)
                if ": " in val:
                    k, v = val.split(": ", 1)
                    rec["fields"][k.strip().lower()] = v.strip()
            elif re.match(r"^!Sample_supplementary_file_\d+ = ", ln):
                rec["files"].append(ln.split("=", 1)[1].strip())
        samples.append(rec)
    return samples


def classify(rec, include_er=False):
    """返回 (label, subgroup, reason)。label ∈ {Normal, TNBC, ER+, EXCLUDE, UNKNOWN}"""
    f = rec["fields"]
    ct = (f.get("cancer type") or "").lower()
    cp = (f.get("cell population") or "").lower()
    patient = f.get("patient") or ""
    title = (rec["title"] or "").lower()

    # 无结构字段时退回 title 关键词（仅作兜底）
    if not ct:
        if "triple" in title:
            ct = "triple negative tumour"
        elif title.startswith("normal"):
            ct = "normal"
        else:
            return "UNKNOWN", "NA", "无 cancer type 字段且 title 无法判定"

    # 1) 只保留 Total 文库：Epithelial 富集库与受累淋巴结一律不进主分析
    if "epithelial" in cp:
        return "EXCLUDE", "NA", "Epithelial 富集文库（成纤维极少，且与同患者 Total 库重复）"
    if "lymph" in cp or "lymph node" in ct:
        return "EXCLUDE", "NA", "受累淋巴结转移灶（非原发瘤）"
    if cp and "total" not in cp:
        return "EXCLUDE", "NA", "非 Total 文库（cell population=%s）" % cp

    # 2) 正常乳腺
    if ct == "normal":
        return "Normal", "Normal", "cancer type=Normal, population=Total"

    # 3) TNBC：散发 + BRCA1 型都算 TNBC，单独打 subgroup 标记
    if ct.startswith("triple negative"):
        sub = "TNBC-BRCA1" if "brca1" in ct else "TNBC-sporadic"
        return "TNBC", sub, "cancer type=%s" % rec["fields"].get("cancer type", "")

    # 4) 可选对照臂
    if ct == "er+ tumour":
        if include_er:
            return "ER+", "ER+", "cancer type=ER+ tumour"
        return "EXCLUDE", "NA", "ER+ 肿瘤（未启用 --include-er）"
    if "her2" in ct:
        return "EXCLUDE", "NA", "HER2+ 肿瘤（非 TNBC）"
    if ct.startswith("pr+"):
        return "EXCLUDE", "NA", "PR+ 肿瘤（非 TNBC）"
    if "preneoplastic" in ct or "pre-neoplastic" in ct:
        return "EXCLUDE", "NA", "BRCA1 携带者癌前病变（非肿瘤）"

    return "UNKNOWN", "NA", "未识别的 cancer type=%r" % ct


def canon_name(url):
    name = os.path.basename(url).lower()
    for key, std in CANON.items():
        if key in name:
            return std
    return None


# ---------------------------------------------------------------- 下载
def ensure_shared_features(raw):
    shared = raw / "_shared"
    shared.mkdir(parents=True, exist_ok=True)
    dest = shared / ("%s_features.tsv.gz" % ACC)
    ok, st = download_file(FEATURES_URL, dest)
    if not ok:
        sys.exit("共享 features 下载失败，无法继续：%s" % FEATURES_URL)
    log("共享 features：%s（%s）" % (dest.name, human(dest.stat().st_size)))
    return dest


def fetch_one(r, raw, shared_features, need):
    """下载单样本所需文件，并把共享 features 复制进样本目录。返回 (row_or_None, failures)"""
    gsm = r["gsm"]
    sdir = raw / gsm
    sdir.mkdir(parents=True, exist_ok=True)
    got, fails = {}, []
    for url in r["files"]:
        if not url:
            continue
        url = url.replace("ftp://", "https://")
        std = canon_name(url)
        if std is None:
            fails.append({"gsm": gsm, "title": r["title"], "url": url, "why": "非矩阵文件"})
            continue
        dest = sdir / std
        ok, st = download_file(url, dest)
        if ok:
            got[std] = str(dest)
        else:
            fails.append({"gsm": gsm, "title": r["title"], "url": url, "why": "下载失败"})

    # 共享 features 落到样本目录（270 KB，复制比软链更稳，避免打包/迁移断链）
    if "features.tsv.gz" not in got:
        tgt = sdir / "features.tsv.gz"
        if not tgt.exists() or not gzip_ok(tgt):
            shutil.copyfile(shared_features, tgt)
        got["features.tsv.gz"] = str(tgt)

    if not need.issubset(got.keys()):
        missing = sorted(need - set(got))
        fails.append({"gsm": gsm, "title": r["title"], "url": "缺 %s" % missing, "why": "文件不全"})
        return None, fails

    return {"gsm": gsm, "title": r["title"], "label": r["label"], "subgroup": r["subgroup"],
            "patient": r["patient"], "dir": str(sdir), "n_files": len(got),
            "n_cells_declared": r["n_cells_declared"]}, fails


# ---------------------------------------------------------------- 主流程
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default="data")
    ap.add_argument("--list-only", action="store_true")
    ap.add_argument("--use-override", action="store_true")
    ap.add_argument("--include-er", action="store_true", help="额外纳入 ER+ Total 文库作对照臂")
    ap.add_argument("--jobs", type=int, default=4, help="并发下载数（NCBI 建议 <=4）")
    args = ap.parse_args()

    out = Path(args.outdir)
    raw = out / "raw"
    raw.mkdir(parents=True, exist_ok=True)

    log("抓取 %s 样本清单 ..." % ACC)
    samples = parse_soft(fetch_text(GSM_SOFT_URL.format(acc=ACC)))
    log("解析到 %d 个 GSM" % len(samples))
    if not samples:
        sys.exit("未解析到样本，SOFT 格式可能变化。")

    rows = []
    for rec in samples:
        label, sub, why = classify(rec, include_er=args.include_er)
        rows.append({
            "gsm": rec["gsm"],
            "title": rec["title"],
            "label": label,
            "subgroup": sub,
            "patient": rec["fields"].get("patient", ""),
            "n_cells_declared": rec["fields"].get("number of cells", ""),
            "reason": why,
            "chars": " | ".join(rec["chars"]),
            "n_files": len(rec["files"]),
            "files": rec["files"],
        })

    # 人工覆盖
    if args.use_override:
        ovp = out / "sample_override.tsv"
        if not ovp.exists():
            sys.exit("--use-override 需要 %s，请先参照 sample_titles.tsv 手工创建。" % ovp)
        ov = {}
        with open(ovp, encoding="utf-8") as f:
            for i, ln in enumerate(f):
                if i == 0 or not ln.strip():
                    continue
                parts = ln.rstrip("\n").split("\t")
                if len(parts) >= 2:
                    ov[parts[0].strip()] = parts[1].strip()
        n = 0
        for r in rows:
            if r["gsm"] in ov:
                r["label"] = ov[r["gsm"]]
                r["reason"] = "人工覆盖"
                n += 1
        log("已应用人工覆盖 %d 条" % n)

    # 全量清单
    with open(out / "sample_titles.tsv", "w", encoding="utf-8") as f:
        f.write("gsm\ttitle\tlabel\tsubgroup\tpatient\tn_cells\treason\tcharacteristics\n")
        for r in rows:
            f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                r["gsm"], r["title"], r["label"], r["subgroup"], r["patient"],
                r["n_cells_declared"], r["reason"], r["chars"]))
    log("已写出 %s" % (out / "sample_titles.tsv"))

    from collections import Counter
    cnt = Counter(r["label"] for r in rows)
    log("分类统计：%s" % dict(cnt))

    selected = [r for r in rows if r["label"] in ("Normal", "TNBC", "ER+")]
    n_cells = 0
    for r in selected:
        try:
            n_cells += int(r["n_cells_declared"])
        except (TypeError, ValueError):
            pass
    log("纳入：Normal %d 例 / TNBC %d 例 / ER+ %d 例，合计 %d 例，声明细胞 %s" % (
        cnt.get("Normal", 0), cnt.get("TNBC", 0), cnt.get("ER+", 0), len(selected), format(n_cells, ",")))

    # 患者重复检查（伪重复是这一步最容易被审稿人抓的点）
    seen = {}
    for r in selected:
        key = (r["patient"], r["label"])
        seen.setdefault(key, []).append(r["gsm"])
    dup = {k: v for k, v in seen.items() if len(v) > 1}
    cross = {}
    for r in selected:
        cross.setdefault(r["patient"], set()).add(r["label"])
    cross = {k: v for k, v in cross.items() if len(v) > 1}
    if dup:
        log("警告：同一患者在同一臂内出现多库 %s" % dup)
    if cross:
        log("警告：同一 patient ID 出现在多个臂 %s（GEO 原始标注可能不一致，需人工确认）" % cross)

    if args.list_only:
        log("--list-only：不下载。")
        for r in selected:
            print("  %-6s %-10s %-8s pt=%-8s cells=%-7s %s" % (
                r["label"], r["gsm"], r["subgroup"], r["patient"],
                r["n_cells_declared"], r["title"]))
        return

    # 下载
    shared = ensure_shared_features(raw)
    need = {"barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz"}
    manifest, failures = [], []
    log("开始下载 %d 例（并发 %d）..." % (len(selected), args.jobs))
    with ThreadPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(fetch_one, r, raw, shared, need): r for r in selected}
        done = 0
        for fu in as_completed(futs):
            r = futs[fu]
            done += 1
            try:
                m, fails = fu.result()
            except Exception as e:  # noqa: BLE001
                m, fails = None, [{"gsm": r["gsm"], "title": r["title"],
                                   "url": "-", "why": "%s: %s" % (type(e).__name__, e)}]
            failures.extend(fails)
            if m:
                manifest.append(m)
                log("[%d/%d] OK  %s %s（%s）" % (done, len(selected), m["label"], m["gsm"], m["title"]))
            else:
                log("[%d/%d] 失败 %s %s  %s" % (done, len(selected), r["gsm"], r["title"],
                                               fails[-1]["why"] if fails else "?"))

    with open(out / "manifest.tsv", "w", encoding="utf-8") as f:
        f.write("gsm\ttitle\tlabel\tsubgroup\tpatient\tdir\tn_files\tn_cells_declared\n")
        for m in manifest:
            f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                m["gsm"], m["title"], m["label"], m["subgroup"], m["patient"],
                m["dir"], m["n_files"], m["n_cells_declared"]))

    if failures:
        with open(out / "download_failures.tsv", "w", encoding="utf-8") as f:
            f.write("gsm\ttitle\turl\twhy\n")
            for d in failures:
                f.write("%s\t%s\t%s\t%s\n" % (d["gsm"], d["title"], d["url"], d["why"]))
        log("失败 %d 项，详见 %s；可直接重跑本脚本续传。" % (len(failures), out / "download_failures.tsv"))

    log("完成。可用样本 %d 例（Normal %d / TNBC %d / ER+ %d），清单 %s" % (
        len(manifest),
        sum(1 for m in manifest if m["label"] == "Normal"),
        sum(1 for m in manifest if m["label"] == "TNBC"),
        sum(1 for m in manifest if m["label"] == "ER+"),
        out / "manifest.tsv"))
    if len(manifest) < 18:
        log("警告：可用样本数低于预期（Normal 13 + TNBC 8 = 21），请查 download_failures.tsv")


if __name__ == "__main__":
    main()
