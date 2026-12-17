#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
gse198732_fetch.py — GSE198732（乳腺正常，缩乳术）原始数据下载与展开

为什么单独写这个脚本
--------------------
GSE198732 的取数与其余五个队列**不同构**，值得一个独立入口：

  1. **GEO 上没有任何逐样本 supplementary**。每个 GSM 的
     `Sample_supplementary_file_1 = NONE`（已实测 GSM5955951）。整个系列只在
     系列级挂了 10 个 .rds.gz，其中我们只用到 RM 的两个：
        GSE198732_RM.metadata.rds.gz            1,734,766 B   含 Sort / Sample / Type
        GSE198732_RM.raw.counts.matrix.rds.gz  462,824,910 B  逐细胞 counts
  2. **原始文件是 R 的 .rds，不是 h5ad**。下游要的是
     `data/mtx/<RM>.mtx` + `<RM>_barcodes.tsv` + `genes.tsv` + `meta_live.csv`
     四个东西，由 `week3/20b_split_donors.R` 拆出来。
  3. 所以"下载"在这里其实是两段：**Python 下 rds.gz → R 拆 mtx**。
     本脚本负责第一段（可复现、可核 md5），第二段给出确切命令并可选代跑。

原始下载命令已不可考
--------------------
远端 `~/E/sfrp4_normal198732/data/dl.log` 只剩两行：

    DONE GSE198732_RM.metadata.rds.gz 0
    DONE GSE198732_RM.raw.counts.matrix.rds.gz 0

没有进度条（对比 CZI 那条 dl.log 是完整的 curl 进度输出），说明当时**很可能不是 curl
带着 -w 写的**，而是某个简单循环 `for f in ...; do ... ; echo "DONE $f $?"; done`。
命令本身没留下。本脚本是**等价重建**：读到的两个文件与远端 md5 逐字节相同。

用法
----
    # 1) 先看清单与校验值（不联网）
    python gse198732_fetch.py status

    # 2) 下两个 rds.gz（默认落到 ./GSE198732_suppl/）
    python gse198732_fetch.py fetch --outdir ./GSE198732_suppl

    # 3) 下完后展开成 data/mtx/（调用 R；需 Rscript + Matrix）
    #    注意：20b_split_donors.R 第 2 行把 base 写死为 /home/xiutao/E/sfrp4_normal198732，
    #    它不读 --base；本脚本会核对两者是否一致，不一致就报错停住。
    python gse198732_fetch.py expand --rds-dir ./GSE198732_suppl \
        --base ~/E/sfrp4_normal198732 --rscript ~/E/software/micromamba/envs/Seurat/bin/Rscript

    # 4) 一步到位（下 + 展开）
    python gse198732_fetch.py all --outdir ./GSE198732_suppl --base ~/E/sfrp4_normal198732

    # 5) 只把要贴进 Methods 的命令打出来
    python gse198732_fetch.py commands

退出码
------
    0 成功；1 有失败；2 环境问题（缺 Rscript 等）
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

# --------------------------------------------------------------------------
# 常量：与 a0_fetch_raw.py 的数据集登记保持一致（改一边要改另一边）
# --------------------------------------------------------------------------

UA = {"User-Agent": "curl/8"}

# GEO 系列级 supplementary：路径必须带两级（<stub>/<GSE>/suppl/）
# 少了中间那个 <GSE> 会 404（首版真踩过，见 a0_fetch_raw.py 的注释）。
GEO_SUPPL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/suppl/{fname}")
STUB = "GSE198nnn"
ACC = "GSE198732"

# 两个文件：名字 → (字节数, md5)
# 数字均为 2026-12-14 远端实测并本机下载复算一致。
FILES = {
    "GSE198732_RM.metadata.rds.gz": dict(
        bytes=1_734_766,
        md5="e0691b9b0bdc9494d3f4ed2cb0500e7c",
        note="逐细胞元数据：Sort / Sample / Type / Batch / Age …"),
    "GSE198732_RM.raw.counts.matrix.rds.gz": dict(
        bytes=462_824_910,
        md5="65f5fca2a325793896dbc5b53f0155f9",
        note="逐细胞 counts（genes x cells 的稀疏矩阵，dgCMatrix）"),
}

# 20b_split_donors.R 里写死的 /tmp 路径（它读这两个名字，不是读 .rds.gz）
TMP_META = "/tmp/meta.rds"
TMP_COUNTS = "/tmp/counts.rds"

# 20b_split_donors.R 的默认 base（第 2 行硬编码；换机器要改）
DEFAULT_BASE = "/home/xiutao/E/sfrp4_normal198732"

# 远端 R 的默认位置（micromamba env；实测三个 env 都有 Matrix）
DEFAULT_RSCRIPT = "/home/xiutao/E/software/micromamba/envs/Seurat/bin/Rscript"


def _url(name: str) -> str:
    return GEO_SUPPL.format(stub=STUB, acc=ACC, fname=name)


def human(n: int | None) -> str:
    if n is None:
        return "—"
    f = float(n)
    for u in ("B", "KiB", "MiB", "GiB"):
        if f < 1024 or u == "GiB":
            return f"{f:.1f} {u}" if u != "B" else f"{int(f)} B"
        f /= 1024
    return str(n)


def md5_file(path: Path, buf: int = 8 << 20) -> str:
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def same_size(a: int, b: int, tol: float = 1e-4) -> bool:
    """字节数是否算一致（允许 1e-4 的抖动，见 a0_fetch_raw.same_size 的理由）。"""
    if a == b:
        return True
    return abs(a - b) / max(a, b) <= tol


def head(url: str, timeout: int = 45) -> dict:
    """HEAD 探测；GEO 对 HEAD 偶发 404，失败就退回「GET 一字节」。不抛异常。"""
    errs = []
    req = urllib.request.Request(url, headers=UA, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            cl = r.headers.get("Content-Length")
            if r.status == 200 and cl:
                return dict(ok=True, bytes=int(cl), err=None, via="HEAD")
    except Exception as e:  # noqa: BLE001
        errs.append(f"HEAD {type(e).__name__}: {e}")

    req = urllib.request.Request(url, headers={**UA, "Range": "bytes=0-0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            total = None
            cr = r.headers.get("Content-Range")
            if cr and "/" in cr:
                t = cr.rsplit("/", 1)[1].strip()
                total = int(t) if t.isdigit() else None
            if total is None:
                cl = r.headers.get("Content-Length")
                total = int(cl) if cl and cl.isdigit() else None
            r.read(1)
            if r.status in (200, 206):
                return dict(ok=True, bytes=total, err=None, via="GET-range")
    except Exception as e:  # noqa: BLE001
        errs.append(f"GET-range {type(e).__name__}: {e}")
    return dict(ok=False, bytes=None, err="; ".join(errs), via=None)


def download(url: str, dest: Path, expect_bytes: int | None = None,
             tries: int = 3, timeout: int = 900) -> dict:
    """流式下载，支持断点续传（Range）+ 头部魔数校验（.gz 必须是 1f8b）。"""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1 << 20:
        sz = dest.stat().st_size
        if expect_bytes is None or same_size(sz, expect_bytes):
            return dict(ok=True, bytes=sz, skipped=True, err=None)
        print(f"    [warn] 已存在但大小不符（{sz} vs {expect_bytes}），重下")

    tmp = dest.with_suffix(dest.suffix + ".part")
    # 续传前验魔数：不是 gzip 头部就丢掉——防把 HTML 错误页当前半截接下去
    if tmp.exists():
        with open(tmp, "rb") as f:
            if f.read(2) != b"\x1f\x8b":
                print("    [warn] .part 头部不是 gzip，丢弃重下")
                tmp.unlink()

    last = None
    for k in range(tries):
        try:
            have = tmp.stat().st_size if tmp.exists() else 0
            if expect_bytes is not None and have >= expect_bytes:
                if same_size(have, expect_bytes):
                    tmp.replace(dest)
                    return dict(ok=True, bytes=have, skipped=False, err=None,
                                resumed_from=have)
                tmp.unlink()
                have = 0

            headers = dict(UA)
            if have > 0:
                headers["Range"] = f"bytes={have}-"
                print(f"    [resume] 从 {human(have)} 处续传")

            req = urllib.request.Request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                mode = "ab" if (have > 0 and r.status == 206) else "wb"
                if have > 0 and r.status != 206:
                    print(f"    [warn] 服务器未接受 Range（status={r.status}），从头重下")
                with open(tmp, mode) as f:
                    shutil.copyfileobj(r, f, 1 << 20)

            got = tmp.stat().st_size
            if expect_bytes is not None and not same_size(got, expect_bytes):
                raise RuntimeError(f"字节数不符：得到 {got}，期望 {expect_bytes}")
            tmp.replace(dest)
            return dict(ok=True, bytes=got, skipped=False, err=None)
        except Exception as e:  # noqa: BLE001
            last = f"{type(e).__name__}: {e}"
            if k < tries - 1:
                time.sleep(3 * (k + 1))
    return dict(ok=False, bytes=None, skipped=False, err=last)


# --------------------------------------------------------------------------
# status
# --------------------------------------------------------------------------

def cmd_status(args) -> int:
    print("GSE198732（乳腺正常，缩乳术）— 系列级 rds.gz")
    print(f"获取方式：GEO 系列级 supplementary（无逐样本文件）")
    print(f"系列：{ACC}  平台：GPL20301 / GPL24676   样本：28 例")
    print()
    hdr = f"{'文件':44s} {'字节数':>14s} {'md5':34s} {'url'}"
    print(hdr)
    print("-" * 150)
    for name, meta in FILES.items():
        print(f"{name:44s} {meta['bytes']:>14,d} {meta['md5']:34s} {_url(name)}")
    print()
    print(f"下载后 → 解压到 {TMP_META} 与 {TMP_COUNTS}")
    print(f"再跑  → Rscript ../week3/20b_split_donors.R  （产出 data/mtx/<RM>.mtx 等）")
    print()
    print("注意：20b_split_donors.R 第 2 行把 base 写死为 "
          f"{DEFAULT_BASE}；换机器必须先改这一行。")
    print("     它还会把 gens.tsv / meta_live.csv 写到 <base>/data/ 下，不是 .h5ad。")
    return 0


# --------------------------------------------------------------------------
# fetch
# --------------------------------------------------------------------------

def cmd_fetch(args) -> int:
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    failures = []
    got = []

    for name, meta in FILES.items():
        dest = outdir / name
        print(f"\n=== {name}")
        print(f"    期望 {meta['bytes']:,} B  md5 {meta['md5']}")
        url = _url(name)
        h = head(url)
        if not h["ok"]:
            print(f"    探测失败：{h['err']}")
            failures.append((name, h["err"]))
            continue
        if not same_size(h["bytes"], meta["bytes"]):
            print(f"    [warn] 远端 {h['bytes']} B 与登记 {meta['bytes']} B 不符")
        r = download(url, dest, expect_bytes=meta["bytes"])
        if not r["ok"]:
            print(f"    [FAIL] {r['err']}")
            failures.append((name, r["err"]))
            continue
        # md5 核对：这是唯一能证「下对了」的证据
        h_md5 = md5_file(dest)
        if h_md5 != meta["md5"]:
            print(f"    [FAIL] md5 不符：{h_md5} ≠ {meta['md5']}")
            failures.append((name, f"md5 mismatch {h_md5}"))
            continue
        print(f"    → OK  {human(r['bytes'])}  md5 ✓ {h_md5}"
              + ("  （已存在，跳过）" if r["skipped"] else ""))
        got.append((name, dest, r["bytes"]))

    man = outdir / "fetch_manifest.json"
    man.write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "cohort": ACC,
        "outdir": str(outdir),
        "files": [dict(name=n, path=str(p), bytes=b) for n, p, b in got],
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n清单已写出：{man}")

    if failures:
        print(f"\n[FAIL] {len(failures)} 个失败：", file=sys.stderr)
        for n, e in failures:
            print(f"  - {n}: {e}", file=sys.stderr)
        return 1
    print(f"\n[OK] {len(got)} 个文件全部通过")
    return 0


# --------------------------------------------------------------------------
# expand：调用 R 拆 mtx
# --------------------------------------------------------------------------

def run_expand(rds_dir: Path, base: str, rscript: str, script: str, dry: bool) -> int:
    """把两个 rds.gz 解压到 /tmp 的固定名，再跑 20b_split_donors.R。"""
    meta_gz = rds_dir / "GSE198732_RM.metadata.rds.gz"
    cnt_gz = rds_dir / "GSE198732_RM.raw.counts.matrix.rds.gz"
    for p in (meta_gz, cnt_gz):
        if not p.exists():
            print(f"[error] 缺 {p}，先跑 fetch", file=sys.stderr)
            return 2
    if not Path(rscript).exists():
        print(f"[error] 找不到 Rscript：{rscript}", file=sys.stderr)
        print("        用 --rscript 指定（例：~/E/software/micromamba/envs/Seurat/bin/Rscript）",
              file=sys.stderr)
        return 2
    if not Path(script).exists():
        print(f"[error] 找不到 {script}", file=sys.stderr)
        return 2

    # ---- 关键约束：20b_split_donors.R 第 2 行把 base 写死为 /home/xiutao/E/sfrp4_normal198732，
    # 它**不读 argparse 的 --base**（这是实际踩过的坑：传了 --base 也没用，仍写进硬编码目录）。
    # 这里解析 R 脚本里的 base 字面量，与 --base 对比：不一致就明确报错，避免「以为写到 A 其实写到 B」。
    rtxt = Path(script).read_text(encoding="utf-8", errors="replace")
    import re as _re
    m = _re.search(r'base\s*<-\s*"([^"]+)"', rtxt)
    r_base = m.group(1) if m else None
    if r_base and r_base != base:
        print(f"[error] 20b_split_donors.R 里的 base 写死为 {r_base}", file=sys.stderr)
        print(f"        与你给的 --base {base} 不一致。", file=sys.stderr)
        print("        该 R 脚本不读 --base；请改它第 2 行，或把 --base 设成同一个值。", file=sys.stderr)
        return 2


    print("① 解压到 /tmp（20b_split_donors.R 读的是固定文件名，不是 .rds.gz）")
    print(f"   {meta_gz}  ->  {TMP_META}")
    print(f"   {cnt_gz}  ->  {TMP_COUNTS}")
    if dry:
        print("   [dry-run] 跳过")
    else:
        import gzip
        for src, dst in ((meta_gz, TMP_META), (cnt_gz, TMP_COUNTS)):
            with gzip.open(src, "rb") as fi, open(dst, "wb") as fo:
                shutil.copyfileobj(fi, fo, 1 << 20)
            print(f"   写出 {dst}  {Path(dst).stat().st_size:,} B")

    print(f"\n② 跑 R：{rscript} {script}")
    print(f"   注意 20b_split_donors.R 的 base 写死为 {base}")
    if dry:
        print("   [dry-run] 跳过")
        return 0
    r = subprocess.run([rscript, str(script)])
    if r.returncode != 0:
        print(f"[error] R 退出码 {r.returncode}", file=sys.stderr)
        return 1
    print("\n完成。产出在 <base>/data/mtx/ 与 <base>/data/meta_live.csv")
    return 0



def find_week3_script() -> Path | None:
    """定位 week3/20b_split_donors.R。

    不能写死 `Path(__file__).parents[3]`：脚本若被拷到别处（如 /tmp）会 IndexError；
    而且目录深浅取决于本脚本所在层级。这里沿祖先逐级找「存在 week3/20b_split_donors.R」
    的目录，找不到返回 None。
    """
    here = Path(__file__).resolve()
    for a in [here.parent, *here.parents]:
        cand = a / "week3" / "20b_split_donors.R"
        if cand.exists():
            return cand
    return None

def cmd_expand(args) -> int:
    rds_dir = Path(args.rds_dir).resolve()
    script = Path(args.script) if args.script else find_week3_script()
    if script is None:
        print("[error] 找不到 week3/20b_split_donors.R（用 --script 指定）", file=sys.stderr)
        return 2
    return run_expand(rds_dir, args.base, args.rscript, str(script), args.dry_run)


def cmd_all(args) -> int:
    outdir = Path(args.outdir).resolve()
    rc = cmd_fetch(argparse.Namespace(outdir=str(outdir)))
    if rc != 0:
        return rc
    return cmd_expand(argparse.Namespace(
        rds_dir=str(outdir), base=args.base, rscript=args.rscript,
        script=args.script, dry_run=args.dry_run))


# --------------------------------------------------------------------------
# commands：打印可贴进 Methods 的命令
# --------------------------------------------------------------------------

def cmd_commands(args) -> int:
    print("# GSE198732 — 原始数据下载与展开（等价重建；原始命令已丢失）")
    print("# 两个 rds.gz 的 md5 与远端一致（2026-12-14 核对）")
    print()
    print("## 1) 下载两个系列级 rds.gz（Python，含断点续传与 md5 自证）")
    print("python code/Raw_data_download/gse198732_fetch.py fetch --outdir ./GSE198732_suppl")
    print("python code/Raw_data_download/gse198732_fetch.py status")
    print()
    print("## 2) 解压到 /tmp 并跑 R 拆 mtx（R 需在 PATH，或给 --rscript）")
    print("python code/Raw_data_download/gse198732_fetch.py expand \\")
    print("    --rds-dir ./GSE198732_suppl \\")
    print("    --base ~/E/sfrp4_normal198732 \\")
    print("    --rscript ~/E/software/micromamba/envs/Seurat/bin/Rscript")
    print()
    print("## 3) 或一步到位")
    print("python code/Raw_data_download/gse198732_fetch.py all \\")
    print("    --outdir ./GSE198732_suppl --base ~/E/sfrp4_normal198732")
    print()
    print("## 注意：20b_split_donors.R 第 2 行 base 写死为 " + DEFAULT_BASE)
    print("##      换机器先改这一行；产出是 data/mtx/<RM>.mtx，不是 .h5ad")
    return 0


# --------------------------------------------------------------------------
# selftest
# --------------------------------------------------------------------------

def cmd_selftest(args) -> int:
    args.rscript_given = bool(getattr(args, "rscript", None))
    fails = []
    # 1) 两个文件都在登记里
    if set(FILES) != {
        "GSE198732_RM.metadata.rds.gz",
        "GSE198732_RM.raw.counts.matrix.rds.gz",
    }:
        fails.append(f"FILES 键不对：{set(FILES)}")
    # 2) md5 是 32 位 hex
    for k, v in FILES.items():
        if len(v["md5"]) != 32:
            fails.append(f"{k}: md5 长度 {len(v['md5'])}")
    # 3) URL 必须拼出两级（stub/acc/suppl）—— GEO 路径坑
    for k in FILES:
        u = _url(k)
        if f"/series/{STUB}/{ACC}/suppl/" not in u:
            fails.append(f"{k}: URL 缺 accession 段：{u}")
    # 4) 20b_split_donors.R 必须存在，且它读的 /tmp 名字与 TMP_META/TMP_COUNTS 一致
    script = find_week3_script()
    if script is None:
        fails.append("找不到 week3/20b_split_donors.R")
    elif script.exists():
        txt = script.read_text(encoding="utf-8", errors="replace")
        for tmp in (TMP_META, TMP_COUNTS):
            if f'readRDS("{tmp}")' not in txt:
                fails.append(f"20b_split_donors.R 里找不到 readRDS(\"{tmp}\")")
    else:
        fails.append(f"缺 {script}")
    # 5) --rscript：只有**显式给过**才要求存在。
    #    默认值 /home/xiutao/E/... 是远端路径，本机（Windows）跑 selftest 时必然不存在，
    #    把它当失败是误报——这是这个检查第一版犯的错。
    if getattr(args, "rscript_given", False) and not Path(args.rscript).exists():
        fails.append(f"--rscript 不存在：{args.rscript}")

    if fails:
        print("[selftest] FAIL")
        for f in fails:
            print("  -", f)
        return 1
    print(f"[selftest] PASS  {len(FILES)} 文件 × 5 项检查")
    return 0


# --------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="GSE198732 原始数据下载与展开（两段：Python 下 rds.gz → R 拆 mtx）",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("status", help="打印清单与校验值（不联网）")
    p.set_defaults(func=cmd_status)

    p = sub.add_parser("fetch", help="下载两个系列级 rds.gz 并核 md5")
    p.add_argument("--outdir", default="GSE198732_suppl", help="保存目录")
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("expand", help="解压到 /tmp 并调用 R 拆 mtx")
    p.add_argument("--rds-dir", default="GSE198732_suppl", help="已下载 rds.gz 的目录")
    p.add_argument("--base", default=DEFAULT_BASE, help="20b_split_donors.R 的 base")
    p.add_argument("--rscript", default=DEFAULT_RSCRIPT, help="Rscript 路径")
    p.add_argument("--script", default=None, help="20b_split_donors.R 路径（默认 ../week3/）")
    p.add_argument("--dry-run", action="store_true", help="只打印不执行")
    p.set_defaults(func=cmd_expand)

    p = sub.add_parser("all", help="fetch + expand")
    p.add_argument("--outdir", default="GSE198732_suppl")
    p.add_argument("--base", default=DEFAULT_BASE)
    p.add_argument("--rscript", default=DEFAULT_RSCRIPT)
    p.add_argument("--script", default=None)
    p.add_argument("--dry-run", action="store_true")
    p.set_defaults(func=cmd_all)

    p = sub.add_parser("commands", help="打印可贴进 Methods 的命令")
    p.set_defaults(func=cmd_commands)

    p = sub.add_parser("selftest", help="自检（登记值、URL 形态、R 脚本）")
    p.add_argument("--rscript", default=None,
                   help="若给，则额外检查该 Rscript 是否存在")
    p.set_defaults(func=cmd_selftest)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
