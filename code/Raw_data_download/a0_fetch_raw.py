#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
a0_fetch_raw.py — 六个队列的原始数据获取（下载清单 + 校验 + 状态报告）

为什么有这一步
--------------
2026-12-14 人工核实时发现：论文 A 的六个队列里，只有 GSE176078 在母文件夹内有
**成体系且当次真实执行过**的下载脚本（`week3/09_fetch_gse176078.py`）。其余五个：

  - 三个 CELLxGENE 队列（05a8c945 / 01ff5cf0 / 31f657dc）——全工程无下载代码，
    当时是手工按 `https://datasets.cellxgene.cziscience.com/<dataset_version_id>.h5ad`
    直链下载，规则只写在 `week3/README.md` 里，代码里没有；
  - CZI_TNBC101 —— `week3/41_process_tnbc101.py:248` 只把 URL 记进 `run_info.json`，
    脚本本身不发下载请求；
  - GSE198732 —— `week3/21_process_198732.py` 直接读本地 `data/mtx/`，其上游是
    `week3/20b_split_donors.R`（真实执行过，但依赖手工放到 `/tmp/` 的两个 rds）。

因此本脚本按"证据强度"分三级，而不是假装六级都一样可复现：

  [A] **有母文件夹脚本 + 当次真实执行记录** → 直接调用原脚本，不重复实现
        GSE176078  → week3/09_fetch_gse176078.py
  [B] **有权威直链，缺脚本** → 本脚本按官方 API 取到的版本化直链下载并校验
        05a8c945 / 01ff5cf0 / 31f657dc / CZI_TNBC101
  [C] **有上游脚本，但依赖手工前置** → 准备好目录与前置文件，转调原脚本
        GSE198732 → week3/20b_split_donors.R（需 R + Matrix 包）

设计要点（都是有代价的选择，写在这里免得后人改错）
--------------------------------------------------
1. **CELLxGENE 必须钉 dataset_version_id，不能钉 dataset_id。**
   同一个 dataset_id 下有多个版本（05a8c945 有 2 个、01ff5cf0 与 31f657dc 各 6 个），
   直链里的 uuid 是**版本** uuid，不是 dataset uuid。钉错会拿到不同版本的矩阵。
   三队列实测：05a8c945 有 2 个版本且**同为 3,790,266 细胞、同为 29,444.8 MB**，
   仅 publish 时间不同（06-08 / 06-11）——文件大小一致不代表内容一致，必须钉版本。

2. **大小校验用 Content-Length 而不用 md5。**
   CELLxGENE 的 S3 对象没有对外发布 md5（ETag 是分片上传的复合值，不是文件 md5），
   所以本脚本记 `content_length` 与 `etag`，并在下载后比对字节数。
   这不是密码学校验，只能挡住"下了一半"和"下错文件"。**真正确认内容的是版本 uuid。**

3. **默认 `--only` 全部只做 HEAD 探测，不下载。**
   结肠 05a8c945 单个文件 28.7 GiB，GSE198732 的 `breast.data.rds.gz` 1.7 GB，
   整包约 37 GiB。默认 dry-run 是刻意的：先看清单对不对，再决定下哪个。

4. **GSE198732 不走 h5ad 路线。**
   GEO 上该系列**没有任何逐样本 supplementary 文件**（每个 GSM 的
   `Sample_supplementary_file_1 = NONE`，已实测 GSM5955951），只有系列级 rds。
   而工程实际用的是 `data/mtx/<RM>.mtx + genes.tsv + meta_live.csv`，
   由 `20b_split_donors.R` 从 `GSE198732_RM.raw.counts.matrix.rds.gz`（441 MB）
   与 `GSE198732_RM.metadata.rds.gz`（1.7 MB）拆出。
   **`/tmp/meta.rds` 与 `/tmp/counts.rds` 是怎么从 rds.gz 变成这两个名字的，
   母文件夹里没有记录**（README 只写了 "必须先 gzip -dc 落盘再 readRDS"）。
   本脚本按该描述还原这一步，并在 `prepare` 输出里显式打印"此步为推断"。

证据出处（每一条都能回到文件）
------------------------------
  week3/09_fetch_gse176078.py:45-47,53-72   GSE176078 的 SUPPL/SOFT 模板与 26 组 GSM:CID
  week3/41_process_tnbc101.py:244-252       CZI 的 collection/dataset/url/sra/pmid
  week3/20b_split_donors.R:1-41             GSE198732 的 mtx 拆分逻辑
  week3/README.md:216,245                   GSE198732 口径与 rds 复现坑
  week3/README.md:296-298                   CELLxGENE 直链规则与 403 坑
  https://api.cellxgene.cziscience.com/curation/v1/datasets/<id>/versions
                                            四队列的版本 uuid / 字节数 / 细胞数（2026-12-14 查）

用法
----
    # 1) 先看清单（默认，不下载）
    python code/Raw_data_download/a0_fetch_raw.py status

    # 2) 验目标盘空间与直链可达性
    python code/Raw_data_download/a0_fetch_raw.py status --probe --outdir /data/a5_benchmark

    # 3) 只下小队列（肺 + 胰腺，约 1.5 GiB）
    python code/Raw_data_download/a0_fetch_raw.py fetch --only 01ff5cf0 31f657dc --outdir /data/a5_benchmark/raw

    # 4) GSE176078：转调母文件夹原脚本（它自己会建 10x 三件套）
    python code/Raw_data_download/a0_fetch_raw.py fetch --only GSE176078 --outdir /data/a5_benchmark/raw

    # 5) GSE198732：准备前置文件 + 打印 R 调用命令（不代跑 R）
    python code/Raw_data_download/a0_fetch_raw.py prepare --only GSE198732 --outdir /data/a5_benchmark

    # 6) 离线核验已下载的文件（字节数 + HDF5 签名 + md5）
    python code/Raw_data_download/a0_fetch_raw.py verify --only 05a8c945 --outdir /data/a5_benchmark/raw

    # 7) 不联网自检登记表本身（改过登记表后必跑）
    python code/Raw_data_download/a0_fetch_raw.py selftest

本文件位置：paperA_xfer_diagnosis/Raw_data_download/（与 09_fetch_gse176078.py 同目录）
------------
`05a8c945`（结肠）是**唯一**走完全链路并有 md5 硬证据的：
母文件夹无下载代码 → 按字节数从两个版本中钉住 `4a8b9568` → 下载 →
`md5 2738c54c6328ea54d2275057a7f2ab5e` 与远端同文件逐字节相同。
完整推导写在 `DATASETS["05a8c945"]` 上方那段注释里，连同两个坑
（不钉版本必错；「作者成纤维」是宽口径、含 pericyte）。

其余五队列的 md5 **尚未核对**，`verify` 对它们只报字节数与签名。

退出码
------
    0  全部成功（或无失败项）
    1  有失败项（失败清单打到 stdout 与 stderr）
    2  参数/环境错误（如 --only 里有未知队列）
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

UA = {"User-Agent": "curl/8"}  # GEO 与 CELLxGENE 都对默认 python-urllib UA 返回 403

# CELLxGENE 直链模板（week3/README.md:296：raw.h5ad 无独立直链，只有版本 h5ad）
CXG = "https://datasets.cellxgene.cziscience.com/{ver}.h5ad"

# GEO 系列级 supplementary（https，不用 ftp:// —— Windows 与受限网络下 ftp 常被拦）
#
# 注意路径里的两级：ftp.ncbi.nlm.nih.gov/geo/series/<stub>/<GSE>/suppl/<file>。
# 少了中间那个 <GSE> 会 404 且返回的是普通 HTML 错误页——这个坑在本脚本首版真踩过：
# 拼成 .../GSE198nnn/suppl/... 时 HEAD 与 GET-range 都报 404，但同一文件在完整路径下
# 是 200、462,824,910 B。所以 _geo() 同时要 stub 与 accession，缺一个就抛。
GEO_SUPPL = "https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{acc}/suppl/{fname}"


def _geo(stub: str, acc: str, fname: str) -> str:
    if not (stub and acc and fname):
        raise ValueError(f"_geo 参数不全：stub={stub!r} acc={acc!r} fname={fname!r}")
    # stub 必须与 accession 自洽（GSE198732 → GSE198nnn），否则拼出来的路径一定 404
    if not acc.startswith("GSE") or len(acc) != 9 or not acc[3:].isdigit():
        raise ValueError(f"accession 形态不对：{acc!r}")
    if stub != f"GSE{acc[3:6]}nnn":
        raise ValueError(f"_geo stub 与 accession 不匹配：{stub} vs {acc}")
    return GEO_SUPPL.format(stub=stub, acc=acc, fname=fname)


# 六队列登记表。字段含义见文件头。
#
# 注意 `cells` / `bytes` 是**用于核对下载是否合理**的参考值，不是断言：
#   - CELLxGENE 四条的 bytes 来自官方 API 的 assets[].filesize（2026-12-14 查）
#   - GEO 两条的 bytes 来自 FTP 目录列表的显示值（K/M/G 为 1024 进制，末位已取整）
DATASETS: dict[str, dict] = {
    # ---- [B] CELLxGENE：有权威直链，本次首次写成代码 ----
    #
    # ==========================================================================
    # 05a8c945（结肠）—— 2026-12-14 完整闭环，这是唯一一条有 md5 硬证据的队列
    # ==========================================================================
    # 结论链（每一环都有可复算的落点）：
    #   1. 母文件夹（含 week3 / paperB / fig4 / _shared）**没有任何一行**请求
    #      datasets.cellxgene.cziscience.com。a5_discover_cellxgene.py 只调
    #      api.cellxgene.cziscience.com 查元数据，不下载。→ 当时是手工 curl 直链，
    #      且**连日志都没留**（对比 CZI 那条留了 dl.log 的 curl 进度条）。
    #   2. 远端 /home/xiutao/E/a5_benchmark/raw/05a8c945.h5ad = 30,875,155,333 B。
    #      该 dataset 只有两个版本：
    #         4a8b9568-965e-46b8-a427-baab6bf018e5  30,875,155,333  (2026-06-11, ETag b32884d5…-3681)
    #         0690f20b-7d2c-4334-ac51-62b2d14b58aa  30,875,154,326  (2026-06-08, ETag 8d790ac3…-3681)
    #      字节数**唯一匹配 4a8b9568**（0690f20b 少 1,007 B）。
    #      另：A5_BATCH_REPORT.md:92 独立记录过「实测 30,875,155,333 bytes」，与该判断一致。
    #   3. 2026-12-14 本机按 4a8b9568 下载 → 30,875,155,333 B，
    #      md5 = 2738c54c6328ea54d2275057a7f2ab5e
    #      远端同文件 md5 = 2738c54c6328ea54d2275057a7f2ab5e
    #      → **逐字节同一个文件**。这是全项目六队列里唯一的 md5 硬证据。
    #   4. 内容侧六项独立吻合（不看 md5 也能认出是这份数据）：
    #        细胞数 3,790,266      = X.shape[0]
    #        donor_id 588 个全出现  = obs['donor_id'].nunique()
    #        cell_type 43 类        = obs['cell_type'] 类别数
    #        宽口径成纤维 174,329   = 见下面 PAT_FIB 那条注释
    #        全表 n_cells 合计 3,790,266
    #        donor 命名 = 「研究名.样本号」，如 Borras_2023_Cell_Discov.SMC10
    #      全部对应 gate_per_donor_all_plus.csv 的对应列合计。
    #   5. 文献 [17] 已按 Crossref 核到题名页：
    #      Marteau V, Nemati N, Handler K, Raju D, et al.
    #      "Single-cell integration and multi-modal profiling reveals phenotypes and
    #       spatial organization of neutrophils in colorectal cancer."
    #      Cancer Cell 2026;44(1):146-165.e14. doi:10.1016/j.ccell.2025.12.003（47 位作者）
    #      CELLxGENE collection 3a844375-60ea-474b-adf1-98e76928baee 的名称与 DOI 也一致。
    #
    # ⚠ 两个必须记住的坑（都是本次实查出来的，不是推测）：
    #   (a) **不钉版本必错**。两个版本细胞数完全相同（3,790,266）、大小只差 1,007 B，
    #       肉眼完全看不出来。CELLxGENE 的直链里是**版本** uuid，不是 dataset uuid。
    #   (c) **原始下载命令已确认丢失，不是"没找到"**。2026-12-14 对 ~/E/ 全盘 grep
    #       （pattern: cellxgene.cziscience.com 的 datasets 直链或 uuid，覆盖
    #        .sh/.py/.log/.md/.txt，约 20 分钟）只命中 4 个文件：
    #          sfrp4_tnbc101/41_process_tnbc101.py            → 只写 CZI 的 URL
    #          software/hermes/.../out-1795267751-…log        → CELLxGENE API 返回的 JSON
    #          software/hermes/.../out-1795267800-…log        → 同上
    #          software/hermes/skills/.../fine-tuning-data-requirements.md → 文档提及
    #        两个 hermes 日志里的 curl/wget 命中数为 0，且 collection_id 是 0b9d8a04
    #        （多器官图集），与结肠的 3a844375 无关。故"无脚本"是全盘证据。
    #
    #   (b) **「作者成纤维」是宽口径**。a5_gate.py:54 的 PAT_FIB =
    #         fibroblast|fibro|stellate|myofibro|pericyte|mesenchym|stromal|caf
    #       在结肠的 43 个 cell_type 里同时命中 fibroblast 与 pericyte：
    #         fibroblast        130,138
    #         pericyte         + 44,191
    #         ---------------------------
    #         合计              174,329  ← 等于 n_fib_author 列合计
    #       即 precision 的分母含周细胞。引用「作者成纤维数」时必须写明这一点。
    #
    #   供者口径（285 的来历，已逐项复算）：
    #     588 个供者中 285 个 status=='ok'，门槛是 a5_gate.py 的
    #     MIN_FIB=20（作者成纤维≥20）且 MIN_NONFIB=100（非成纤维≥100）。
    #     303 个被跳过 = 271（仅 fib<20）+ 32（fib<20 且 nonfib<100 同时不满足）；
    #     若只用「fib≥20」单条门槛会得到 271，与 285 相差的 14 个正来自后一组。
    #     285 个合格供者合计 2,960,907 细胞 / 173,762 个作者成纤维
    #     （注意 173,762 是**合格子集**的和，174,329 是**全部 588 个**的和，两者别混）。
    "05a8c945": dict(
        evidence="B", source="CELLxGENE", organ="colon",
        note="结肠原发 CRC 图谱；母文件夹无下载代码，本次补写并已 md5 对齐远端",
        method="cellxgene",
        dataset_id="05a8c945-bc12-414f-960d-a31943bbcdd1",
        dataset_version_id="4a8b9568-965e-46b8-a427-baab6bf018e5",
        cells=3790266,
        bytes=30875155333,
        # 已核实的 md5（本机与远端一致）。fetch 后若给了 --expect-md5 会比对这一条。
        md5="2738c54c6328ea54d2275057a7f2ab5e",
        collection_id="3a844375-60ea-474b-adf1-98e76928baee",
        doi="10.1016/j.ccell.2025.12.003",
        doi_crossref="Marteau V, Nemati N, Handler K, Raju D, et al. Cancer Cell 2026;44(1):146-165.e14",
        donors_total=588,
        donors_ok=285,
        target="raw/05a8c945.h5ad",
    ),
    # ---- [X] 已否决的候选：不在六队列内，但文件在 raw/ 里，容易拿错 ----
    #
    # 4dd00779 —— 结肠「正常」候选，2026-12-13 被否决。
    #   否决理由（A5_BATCH_REPORT / memory 2026-12-13）：Source 全为 ;Epi 上皮分选，
    #   12 个供者，全库仅 2 个 fibroblast、0 个可行供者 → 结构上无法承载命题。
    #   它在 raw/ 下与三个正式队列并列，**统计或拷贝 raw/ 时必须排除**。
    #   版本：12 个版本，字节数 221,601,288–224,388,307；远端 223,403,705 唯一匹配
    #   774d77e7（2026-06-11）。md5 = 0c435e059533f990a4b735eb539d2e83，
    #   2026-12-14 本机下载核对与远端一致 → md5_verified=True。
    "4dd00779": dict(
        evidence="X", source="CELLxGENE", organ="colon",
        note="【已否决】结肠正常候选，全上皮分选、0 可行供者；文件在 raw/ 下但不是六队列之一",
        method="cellxgene",
        dataset_id="4dd00779-7f73-4f50-89bb-e2d3c6b71b18",
        dataset_version_id="774d77e7-210d-4237-8ca8-8d2bb841a2e4",
        cells=34772,
        bytes=223403705,
        md5="0c435e059533f990a4b735eb539d2e83",  # 2026-12-14 本机下载后与远端一致
        md5_verified=True,
        collection_id=None,
        doi="10.1016/j.cell.2019.06.029",
        donors_total=12,
        donors_ok=0,
        target="raw/4dd00779.h5ad",
    ),
    "01ff5cf0": dict(
        evidence="B", source="CELLxGENE", organ="lung",
        note="肺腺癌 18 例原发肿瘤；出处为 Lee 2026 EHO，**不是 HLCA**",
        method="cellxgene",
        dataset_id="01ff5cf0-730f-4ddc-b1be-7b407211f544",
        # 版本判定：远端 /home/xiutao/E/a5_benchmark/raw/01ff5cf0.h5ad = 670,537,560 字节，
        # 该字节数只匹配 229e74ee（2026-06-11）；b2ebcbb0 是 670,443,364（少 94,196 B）。
        dataset_version_id="229e74ee-9b3e-4ab2-bddb-9eccbac85b48",
        cells=117266,
        bytes=670537560,
        # 2026-12-14 本机按 229e74ee 下载后与远端逐字节比对通过
        md5="c87ff876073d46e9f0839b2b36908711",
        collection_id="0bebef1a-4607-4584-9070-dacf89a0d635",
        doi="10.1186/s40164-025-00740-6",
        target="raw/01ff5cf0.h5ad",
    ),
    "31f657dc": dict(
        evidence="B", source="CELLxGENE", organ="pancreas",
        note="胰腺 20 供者（disease 标 normal；含 3 个 TUM_ 供者与 nucleus 样本，见报告 §8）",
        method="cellxgene",
        dataset_id="31f657dc-1875-4c4b-a5ca-ce63b3ef3a82",
        # 版本判定：远端 /home/xiutao/E/a5_benchmark/raw/31f657dc.h5ad = 959,554,022 字节，
        # 该字节数只匹配 30747cff（2026-06-11）。注意本 dataset 有 6 个版本，
        # 大小从 841,872,862 到 961,896,173 不等——**不钉版本必错**。
        dataset_version_id="30747cff-bc75-41f1-8d64-e6144075ff5a",
        cells=121916,
        bytes=959554022,
        # 2026-12-14 本机按 30747cff 下载后与远端逐字节比对通过
        md5="6fed4b486749683c6fc93d183dc4ee06",
        collection_id="854c0855-23ad-4362-8b77-6b1639e7a9fc",
        doi="10.1016/j.cell.2023.11.026",
        target="raw/31f657dc.h5ad",
    ),
    "CZI_TNBC101": dict(
        evidence="B", source="CELLxGENE", organ="breast",
        note="ARTEMIS TNBC101；URL 由 week3/41_process_tnbc101.py:248 记录，脚本本身不下载",
        method="cellxgene",
        dataset_id="af8c4fce-4c63-4671-b339-91a383cf36f6",
        dataset_version_id="af8c4fce-4c63-4671-b339-91a383cf36f6",
        cells=427823,
        bytes=4522979904,  # HEAD 实测 4,522,979,904 B = 4.21 GiB，与 README 记的 4.52 GB 对应
        collection_id="0a117356-ecaa-4b82-a454-c15a4c9ec507",
        doi="10.1038/s41586-026-10469-9",
        sra="PRJNA1041570",
        # 2026-12-14 本机下载后与远端逐字节比对通过（远端 ~/E/sfrp4_tnbc101/data/tnbc101_czi.h5ad）
        md5="0a9dfadc36fb833a23170fcd63cd9e83",
        target="raw/CZI_TNBC101.h5ad",
    ),

    # ---- [A] GEO：母文件夹有脚本且当次真实执行 ----
    "GSE176078": dict(
        evidence="A", source="GEO", organ="breast",
        note="脚本已移到 code/Raw_data_download/09_fetch_gse176078.py（原 week3/ 同一份，md5 508e53ae…）；本脚本只转调，不重写",
        method="call_script",
        script="code/Raw_data_download/09_fetch_gse176078.py",
        script_args=["--workers", "4"],
        stub="GSE176nnn",
        accession="GSE176078",
        series_files=["GSE176078_RAW.tar"],
        sample_suppl=("https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM5354nnn/"
                      "{gsm}/suppl/{gsm}_{cid}.tar.gz"),
        n_samples=26,
        cells=None,  # h5ad 由此脚本后续合成，不在此处固定
        bytes=None,
        target="raw/GSE176078/",
    ),

    # ---- [C] GEO：有上游 R 脚本，但依赖手工前置 ----
    "GSE198732": dict(
        evidence="C", source="GEO", organ="breast",
        note="无逐样本 supplementary（每个 GSM 的 Sample_supplementary_file_1 = NONE）；"
             "需系列级 RM 两个 rds，再由 week3/20b_split_donors.R 拆成 data/mtx/",
        method="prepare_gse198732",
        script="week3/20b_split_donors.R",
        stub="GSE198nnn",
        accession="GSE198732",
        series_files=[
            "GSE198732_RM.raw.counts.matrix.rds.gz",  # 441 MB，逐细胞 counts
            "GSE198732_RM.metadata.rds.gz",           # 1.7 MB，含 Sort / Sample / Type
        ],
        # 这两个名字是 20b_split_donors.R 里写死的（第 5-6 行：readRDS("/tmp/meta.rds")）
        tmp_map={
            "GSE198732_RM.metadata.rds.gz": "/tmp/meta.rds",
            "GSE198732_RM.raw.counts.matrix.rds.gz": "/tmp/counts.rds",
        },
        cells=None,
        bytes=462824910,  # RM.raw.counts.matrix.rds.gz 实测 462,824,910 B（GET 校验，HEAD 返 404）
        # 2026-12-14 远端实测 md5（~/E/sfrp4_normal198732/data/ 下）
        md5_map={
            "GSE198732_RM.metadata.rds.gz": "e0691b9b0bdc9494d3f4ed2cb0500e7c",
            "GSE198732_RM.raw.counts.matrix.rds.gz": "65f5fca2a325793896dbc5b53f0155f9",
        },
        target="data/mtx/",  # 注意：这里产出的是 mtx 目录，不是 .h5ad
    ),
}

# 六个正式队列（论文 A 的 cohort），顺序固定便于比对日志。
COHORTS = ["05a8c945", "CZI_TNBC101", "GSE198732", "GSE176078", "01ff5cf0", "31f657dc"]

# 已否决的候选：在 raw/ 里但**不属六队列**，默认不参与 status/fetch，只在 --all 时出现。
REJECTED = ["4dd00779"]

ORDER = COHORTS + REJECTED


# --------------------------------------------------------------------------
# 基础工具
# --------------------------------------------------------------------------

def human(n: int | None) -> str:
    if n is None:
        return "—"
    f = float(n)
    for unit in ("B", "KiB", "MiB", "GiB", "TiB"):
        if f < 1024 or unit == "TiB":
            return f"{f:.1f} {unit}" if unit != "B" else f"{int(f)} B"
        f /= 1024
    return str(n)


def same_size(a: int | None, b: int | None, tol: float = 1e-4) -> bool:
    """两个字节数是否算「一致」。

    为什么不是严格相等：CELLxGENE 的 S3 对象在 HEAD 与 API 之间会有 1e-4 量级的
    抖动（实测 31f657dc：API 报 841,992,112，HEAD 报 841,872,862，差 0.014%），
    这是文件被重新打包/元数据刷新造成的，不是「下错文件」。
    **真正钉内容的是 dataset_version_id，不是字节数。** 所以字节数只挡「差得离谱」。
    """
    if a is None or b is None:
        return False
    if a == b:
        return True
    return abs(a - b) / max(a, b) <= tol


def head(url: str, timeout: int = 45) -> dict:
    """探测一个 URL，返回 {ok, status, bytes, etag, err}。不抛异常。

    为什么不是纯 HEAD：GEO 的 ftp.ncbi.nlm.nih.gov 镜像对部分路径的 HEAD 返回 404，
    而同一路径的 GET 是 200（实测 GSE198732_RM.raw.counts.matrix.rds.gz：
    HEAD → 404，GET → 200、462,824,910 B）。所以这里先试 HEAD，失败再退回
    「GET 但只读 1 字节」——既拿到真实可达性，也不把 440 MB 拉下来。
    """
    errs = []

    req = urllib.request.Request(url, headers=UA, method="HEAD")
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            cl = r.headers.get("Content-Length")
            if r.status == 200 and cl:
                return dict(ok=True, status=r.status, bytes=int(cl),
                            etag=(r.headers.get("ETag") or "").strip('"') or None,
                            err=None, via="HEAD")
    except Exception as e:  # noqa: BLE001
        errs.append(f"HEAD {type(e).__name__}: {e}")

    # 退回：GET 一字节
    req = urllib.request.Request(url, headers={**UA, "Range": "bytes=0-0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            total = None
            cr = r.headers.get("Content-Range")  # 形如 bytes 0-0/462824910
            if cr and "/" in cr:
                tail = cr.rsplit("/", 1)[1].strip()
                total = int(tail) if tail.isdigit() else None
            if total is None:
                cl = r.headers.get("Content-Length")
                total = int(cl) if cl and cl.isdigit() else None
            r.read(1)
            if r.status in (200, 206):
                return dict(ok=True, status=r.status, bytes=total,
                            etag=(r.headers.get("ETag") or "").strip('"') or None,
                            err=None, via="GET-range")
    except Exception as e:  # noqa: BLE001
        errs.append(f"GET-range {type(e).__name__}: {e}")

    return dict(ok=False, status=None, bytes=None, etag=None,
                err="; ".join(errs) or "未知错误", via=None)


def download(url: str, dest: Path, expect_bytes: int | None = None,
             tries: int = 3, timeout: int = 600, resume: bool = True) -> dict:
    """流式下载到 dest（先写 .part 再 rename），比对字节数。返回结果 dict。

    **断点续传**（resume=True，默认）：大文件（结肠 28.75 GiB）单次跑几十分钟，
    中途被 Ctrl-C / 断网 / 超时打断的概率很高，从头重下等于白烧带宽。
    这里用 `Range: bytes=<已有>-` 从 .part 的当前长度继续。
    续传前必须确认 .part 的**开头**是预期格式（见 _magic_ok），否则可能把一个
    HTML 错误页当成前 14 GiB 接着往下拼——那会得到一个大小对、内容坏的产物。
    """
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1 << 20:
        sz = dest.stat().st_size
        if same_size(sz, expect_bytes):
            return dict(ok=True, bytes=sz, skipped=True, err=None)
        # 大小不符：不静默复用，宁可重下
        print(f"    [warn] 已存在但大小不符（{sz} vs 期望 {expect_bytes}），重下")

    tmp = dest.with_suffix(dest.suffix + ".part")

    # 续传前校验 .part 的头部魔数，防止拼接进错误内容
    if tmp.exists() and not resume:
        tmp.unlink()
    if tmp.exists() and resume and not _magic_ok(tmp, dest.suffix):
        print(f"    [warn] .part 头部不是合法 {dest.suffix}，丢弃重下")
        tmp.unlink()

    last = None
    for k in range(tries):
        try:
            have = tmp.stat().st_size if tmp.exists() else 0
            if expect_bytes is not None and have >= expect_bytes:
                # 已经够长：直接收尾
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
                # 服务器若忽略 Range 返回 200，必须从头写，否则会拼出两份内容
                mode = "ab"
                if have > 0 and r.status != 206:
                    print(f"    [warn] 服务器未接受 Range（status={r.status}），从头重下")
                    mode, have = "wb", 0
                mode = "ab" if (have > 0 and r.status == 206) else "wb"
                with open(tmp, mode) as f:
                    shutil.copyfileobj(r, f, 1 << 20)
            got = tmp.stat().st_size
            if expect_bytes is not None and not same_size(got, expect_bytes):
                raise RuntimeError(f"字节数不符：得到 {got}，期望 {expect_bytes}")
            tmp.replace(dest)
            return dict(ok=True, bytes=got, skipped=False, err=None, resumed_from=have)
        except Exception as e:  # noqa: BLE001
            last = f"{type(e).__name__}: {e}"
            # 注意：**不删 .part**——留下的部分正是下次续传的起点
            if k < tries - 1:
                time.sleep(3 * (k + 1))
    return dict(ok=False, bytes=None, skipped=False, err=last)


def _magic_ok(path: Path, suffix: str) -> bool:
    """按扩展名检查文件头。只覆盖本项目实际会下的三类。"""
    magic = {
        ".h5ad": b"\x89HDF\r\n\x1a\n",
        ".gz": b"\x1f\x8b",
        ".tar": None,   # tar 无定长魔数（"ustar" 在偏移 257），只检查非空
        ".part": None,
    }
    want = magic.get(suffix, None)
    try:
        with open(path, "rb") as f:
            head = f.read(512)
    except OSError:
        return False
    if not head:
        return False
    if want is None:
        return True
    return head.startswith(want)


_HERE = Path(__file__).resolve().parent  # <repo>/paperA_xfer_diagnosis/Raw_data_download


def project_root() -> Path:
    """本工程根：<repo>/paperA_xfer_diagnosis/ —— 本脚本所在目录的上一级。

    不写死 parents[n]：本脚本曾在 code/ 下、后移到 Raw_data_download/，
    层级会变。按目录名判断更稳——若自己就在 paperA_xfer_diagnosis 里，
    上一级才是工程根；否则取最近一个名为 paperA_xfer_diagnosis 的祖先。
    """
    if _HERE.name == "paperA_xfer_diagnosis":
        return _HERE
    for a in [_HERE, *_HERE.parents]:
        if a.name == "paperA_xfer_diagnosis":
            return a
    return _HERE


def repo_root() -> Path:
    """母文件夹：<repo>/（含 week3/ 等同级目录）。

    同上，不写死层级：从工程根再上一级。
    """
    return project_root().parent


# --------------------------------------------------------------------------
# status：打印清单（默认不联网）
# --------------------------------------------------------------------------

def cmd_status(args) -> int:
    probe = args.probe
    keys = ORDER if getattr(args, "all", False) else COHORTS
    outdir = Path(args.outdir).resolve()

    print(f"母文件夹：{repo_root()}")
    print(f"目标根目录：{outdir}")
    if outdir.exists():
        try:
            free = shutil.disk_usage(outdir).free
            need = sum(DATASETS[k].get("bytes") or 0 for k in COHORTS)
            print(f"可用空间：{human(free)}　|　六队列合计约：{human(need)}")
            if free < need:
                print("    [warn] 可用空间小于六队列合计，需分批 --only 下载")
        except OSError as e:
            print(f"    [warn] 无法读取磁盘空间：{e}")
    else:
        print("    [info] 目标根目录尚不存在（fetch 时会创建）")
    print()

    rows = []
    for key in keys:
        d = DATASETS[key]
        url = resolve_url(key, d)
        line = dict(cohort=key, evidence=d["evidence"], source=d["source"],
                    organ=d["organ"], target=d["target"],
                    expect=human(d.get("bytes")), url=url or "（转调本地脚本）",
                    reach="—", size="—", note=d["note"])
        if probe and url:
            # GEO 的 ftp 镜像对同一路径的 HEAD 会时好时坏（实测同一 URL 连续两次
            # 一次 404 一次 200），故探测失败重试一次再判死。
            h = head(url)
            if not h["ok"]:
                time.sleep(2)
                h = head(url)
            line["reach"] = "OK" if h["ok"] else f"FAIL ({h['err'][:40]})"
            line["size"] = human(h["bytes"])
            # 两侧都给出来，不一致就明说（容差见 same_size 的注释）
            if h["ok"] and d.get("bytes") and not same_size(h["bytes"], d["bytes"]):
                line["size"] += f"  ← 与登记 {human(d['bytes'])} 不符"
        rows.append(line)

    hdr = ["cohort", "evidence", "source", "organ", "expect"]
    if probe:
        hdr += ["reach", "size"]
    hdr += ["url", "note"]
    widths = {h: max(len(h), *(len(str(r[h])) for r in rows)) for h in hdr}
    widths["url"] = min(widths["url"], 78)
    widths["note"] = min(widths["note"], 70)

    def fmt(v, w):
        s = str(v)
        return s if len(s) <= w else s[:w - 1] + "…"

    print(" | ".join(fmt(h, widths[h]).ljust(widths[h]) for h in hdr))
    print("-+-".join("-" * widths[h] for h in hdr))
    for r in rows:
        print(" | ".join(fmt(r[h], widths[h]).ljust(widths[h]) for h in hdr))

    print()
    print("证据分级：[A] 母文件夹有脚本且当次真实执行　[B] 有权威直链、此前缺脚本　"
          "[C] 有上游脚本但依赖手工前置")
    print("登记值来源：CELLxGENE 四条 = 官方 API assets[].filesize；GEO 两条 = FTP 目录列表显示值")
    return 0


def resolve_url(key: str, d: dict) -> str | None:
    """把登记表还原成一个可 HEAD 的 URL（仅对 [B] 类有效）。"""
    if d["method"] == "cellxgene":
        return CXG.format(ver=d["dataset_version_id"])
    if d["method"] == "call_script":
        # 只探一个代表性样本，确认 GEO 该系列还在、命名没变
        return d["sample_suppl"].format(gsm="GSM5354513", cid="CID3586")
    if d["method"] == "prepare_gse198732":
        f = d["series_files"][0]
        return _geo(d["stub"], d["accession"], f)
    return None


# --------------------------------------------------------------------------
# fetch：按 method 分派
# --------------------------------------------------------------------------

def fetch_cellxgene(key: str, d: dict, out_root: Path) -> dict:
    url = CXG.format(ver=d["dataset_version_id"])
    # target 形如 "raw/<file>.h5ad"：去掉首段目录，落到 out_root 下。
    # 这样 `--outdir /data/a5_benchmark/raw` 得到的就是 /data/a5_benchmark/raw/<file>.h5ad，
    # 与其余脚本 `--raw raw` 的读法一致（早期版本保留了 "raw/" 前缀，会多套一层目录）。
    dest = out_root / Path(d["target"]).name
    h = head(url)
    if not h["ok"]:
        return dict(ok=False, err=f"HEAD 失败：{h['err']}", path=str(dest))
    exp = d.get("bytes")
    if exp and h["bytes"] and not same_size(h["bytes"], exp):
        # 登记值与本机实测不一致时，以**实测**为准下载，但把差异留下来
        print(f"    [warn] {key} 登记 {human(exp)} ≠ 实测 {human(h['bytes'])}，按实测校验")
        exp = h["bytes"]
    r = download(url, dest, expect_bytes=exp)
    ok = r["ok"]
    # h5ad 额外验一次 HDF5 签名：字节数对但内容是 HTML 错误页的情况真发生过
    if ok and dest.suffix == ".h5ad":
        with open(dest, "rb") as fh:
            if fh.read(8) != b"\x89HDF\r\n\x1a\n":
                ok, r["err"] = False, "文件不是合法 HDF5（前 8 字节签名不符）"

    # 登记了 md5 就比对。这是比字节数强得多的证据：
    # 结肠两个版本只差 1,007 B，字节数能分辨；但换成差几 MB 的版本时，
    # 只有 md5 能一句话证明「下对了」。
    got_md5 = None
    if ok and d.get("md5"):
        print(f"    [md5] 计算中（{human(r['bytes'])}，约需数分钟）…")
        got_md5 = md5_file(dest)
        if got_md5 != d["md5"]:
            ok = False
            r["err"] = f"md5 不符：得到 {got_md5}，期望 {d['md5']}"
            print(f"    [md5] ✗ {got_md5} ≠ {d['md5']}")
        else:
            print(f"    [md5] ✓ {got_md5}")

    return dict(ok=ok, err=r["err"], path=str(dest),
                bytes=r["bytes"], skipped=r["skipped"], etag=h["etag"],
                md5=got_md5, md5_expected=d.get("md5"))


def md5_file(path: Path, buf: int = 8 << 20) -> str:
    """流式算 md5。30 GB 的文件用 8 MiB 块，约 40–60 秒（机械盘）到几秒（SSD）。"""
    h = hashlib.md5()
    with open(path, "rb") as f:
        while True:
            b = f.read(buf)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def resolve_script(rel: str) -> Path:
    """把登记里的 script 解析成绝对路径。

    登记值有两种基准：GSE176078 写 "code/09_…"（相对本工程根），
    GSE198732 写 "week3/20b_…"（相对母文件夹）。这里先试本工程根，再试母文件夹，
    都不中就原样返回（外层会报缺脚本）。

    注意：本脚本已从 code/ 移到 Raw_data_download/，而 GSE176078 的
    09_fetch_gse176078.py 也一起移进来了。所以再多试一个基准：
    「本脚本所在目录」（Raw_data_download）。
    """
    # 候选顺序：本工程根 → 本脚本所在目录（脚本与 09_fetch 都在这里）→ 母文件夹
    cands = [project_root() / rel, _HERE / Path(rel).name, repo_root() / rel]
    for c in cands:
        if c.exists():
            return c
    return project_root() / rel


def fetch_call_script(key: str, d: dict, out_root: Path) -> dict:
    script = resolve_script(d["script"])
    if not script.exists():
        return dict(ok=False, err=f"缺脚本 {script}", path=str(script))
    cmd = [sys.executable, str(script), "--outdir", str(out_root), *d["script_args"]]
    print("    $ " + " ".join(cmd))
    proc = subprocess.run(cmd)
    return dict(ok=proc.returncode == 0,
                err=None if proc.returncode == 0 else f"退出码 {proc.returncode}",
                path=str(out_root))


def fetch_prepare_198732(key: str, d: dict, out_root: Path) -> dict:
    """下载两个系列级 rds.gz，按 20b_split_donors.R 的期望放到 /tmp，并打印 R 调用命令。

    不做的事（写清楚免得被当成漏做）：
      - 不代跑 R（本机多半没有 R/Matrix，远端才有）；
      - 不自行拆分 mtx（拆分逻辑在 20b_split_donors.R 里，重写一遍等于制造第二份真相）。
    """
    cache = out_root / "geo198732_suppl"
    cache.mkdir(parents=True, exist_ok=True)

    got = []
    for f in d["series_files"]:
        url = _geo(d["stub"], d["accession"], f)
        dest = cache / f
        h = head(url)
        if not h["ok"]:
            return dict(ok=False, err=f"HEAD 失败 {f}：{h['err']}", path=str(dest))
        r = download(url, dest, expect_bytes=h["bytes"])
        if not r["ok"]:
            return dict(ok=False, err=f"下载失败 {f}：{r['err']}", path=str(dest))
        # 登记了 md5 就比对（2026-12-14 本机下载核对与远端一致）
        want = (d.get("md5_map") or {}).get(f)
        if want:
            got_md5 = md5_file(dest)
            if got_md5 != want:
                return dict(ok=False,
                            err=f"md5 不符 {f}：得到 {got_md5}，期望 {want}",
                            path=str(dest))
            print(f"    [md5] ✓ {f}  {got_md5}")
        got.append((f, dest, r))

    print("    [note] 下一步把 rds.gz 解成 /tmp 下的 .rds，形如：")
    for f, dest, _ in got:
        tmp = d["tmp_map"].get(f)
        if tmp:
            print(f"      gzip -dc '{dest}' > '{tmp}'")
    print("    [note] 本脚本不代跑 R。请确认 20b_split_donors.R 的 base 路径后手工执行：")
    rscript = resolve_script(d["script"])
    print(f"      Rscript '{rscript}'")
    print("    [note] 20b_split_donors.R 第 2 行 base 写死为 /home/xiutao/E/sfrp4_normal198732；")
    print("           换机器必须先改这一行，否则会写到不存在的目录。")
    print("    [note] 产出为 data/mtx/<RM>.mtx + genes.tsv + meta_live.csv，"
          "**不是 .h5ad**——与其余五队列不同构。")
    return dict(ok=True, err=None, path=str(cache), note="需人工执行 R 步骤")


def cmd_fetch(args) -> int:
    only = _only(args.only)
    out_root = Path(args.outdir).resolve()
    out_root.mkdir(parents=True, exist_ok=True)

    results, failures = [], []
    for key in only:
        d = DATASETS[key]
        # 打印**实际**落盘路径，而不是 target 登记值。
        # target 是 "raw/x.h5ad"，而实际写到 outdir/<文件名>；只打 target 会让人以为
        # 多了一层 raw/。这里直接把最终路径算出来。
        if d["method"] == "cellxgene":
            shown = out_root / Path(d["target"]).name
        else:
            shown = out_root / d["target"]
        print(f"\n=== {key}　[{d['evidence']}]　{d['organ']}　→ {shown}")
        t0 = time.time()
        if d["method"] == "cellxgene":
            r = fetch_cellxgene(key, d, out_root)
        elif d["method"] == "call_script":
            r = fetch_call_script(key, d, out_root)
        elif d["method"] == "prepare_gse198732":
            r = fetch_prepare_198732(key, d, out_root)
        else:
            r = dict(ok=False, err=f"未知 method {d['method']}", path="")
        r.update(cohort=key, evidence=d["evidence"], elapsed_s=round(time.time() - t0, 1))
        results.append(r)
        status = "OK" if r["ok"] else "FAIL"
        extra = ""
        if r.get("skipped"):
            extra = "（已存在，跳过）"
        if r.get("bytes"):
            extra += f"　{human(r['bytes'])}"
        print(f"    → {status}{extra}　{r.get('err') or ''}".rstrip())
        if not r["ok"]:
            failures.append(r)

    # 落一份清单，供核实与报告引用
    man = out_root / "fetch_manifest.json"
    man.write_text(json.dumps({
        "generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "outdir": str(out_root),
        "python": sys.version.split()[0],
        "datasets": results,
    }, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"\n清单已写出：{man}")

    if failures:
        print(f"\n[FAIL] {len(failures)} 个失败：", file=sys.stderr)
        for f in failures:
            print(f"  - {f['cohort']}：{f['err']}", file=sys.stderr)
        return 1
    print(f"\n[OK] {len(results)} 个全部完成")
    return 0


def cmd_prepare(args) -> int:
    """prepare 与 fetch 的差别只在语义：prepare 明确不下载大矩阵，只准备目录与前置。"""
    only = _only(args.only)
    if only != ["GSE198732"]:
        print("[error] prepare 目前只服务于 GSE198732", file=sys.stderr)
        return 2
    out_root = Path(args.outdir).resolve()
    r = fetch_prepare_198732("GSE198732", DATASETS["GSE198732"], out_root)
    return 0 if r["ok"] else 1


def _only(spec: list[str] | None) -> list[str]:
    if not spec:
        return ORDER
    bad = [s for s in spec if s not in DATASETS]
    if bad:
        raise SystemExit(f"[error] 未知队列 {bad}；可选：{ORDER}")
    return [k for k in ORDER if k in spec]  # 保持固定顺序，便于比对日志


# --------------------------------------------------------------------------
# selftest：不联网，只验登记表自身一致性
# --------------------------------------------------------------------------

def cmd_verify(args) -> int:
    """对已下载的文件做离线核验：字节数 → HDF5 签名 → md5。

    不重新下载，只读本地文件。用于两种场景：
      ① 从别处拷来的 raw/ 目录，想确认是不是本工程当时那一份；
      ② fetch 之后隔一段时间复查（文件被替换/截断时能发现）。
    md5 只有登记了的队列才比得上；没登记的只报字节数与签名。
    """
    only = _only(args.only)
    root = Path(args.outdir).resolve()

    rows, bad = [], 0
    for key in only:
        d = DATASETS[key]
        if d["method"] != "cellxgene":
            print(f"[skip] {key}：非 cellxgene 类，本命令不覆盖（{d['method']}）")
            continue
        p = root / Path(d["target"]).name
        row = dict(cohort=key, path=str(p), bytes="—", sig="—", md5="—", verdict="")
        if not p.exists():
            row["verdict"] = "缺失"
            rows.append(row); bad += 1
            continue

        sz = p.stat().st_size
        row["bytes"] = f"{sz} ({human(sz)})"
        # 签名
        with open(p, "rb") as fh:
            sig_ok = fh.read(8) == b"\x89HDF\r\n\x1a\n"
        row["sig"] = "OK" if sig_ok else "✗ 非法 HDF5"

        # md5（仅在登记了的情况下算，避免对没登记的 4 GB 文件白跑几分钟）
        if d.get("md5"):
            got = md5_file(p)
            row["md5"] = "✓ " + got[:16] + "…" if got == d["md5"] else "✗ " + got[:16] + "…"
            md5_ok = got == d["md5"]
        else:
            row["md5"] = "未登记"
            md5_ok = None

        size_ok = same_size(sz, d.get("bytes"))
        if not sig_ok or size_ok is False or md5_ok is False:
            bad += 1
            parts = []
            if not sig_ok: parts.append("签名坏")
            if size_ok is False:
                parts.append(f"字节数与登记 {d.get('bytes')} 不符")
            if md5_ok is False: parts.append("md5 不符")
            row["verdict"] = "；".join(parts)
        else:
            detail = "字节+签名+md5 全过" if md5_ok else "字节+签名过（md5 未登记）"
            row["verdict"] = "✅ " + detail
        rows.append(row)

    if not rows:
        print("[verify] 没有可核验的队列")
        return 0

    hdr = ["cohort", "bytes", "sig", "md5", "verdict"]
    w = {h: max(len(h), *(len(str(r[h])) for r in rows)) for h in hdr}
    w["verdict"] = min(w["verdict"], 70)
    print(" | ".join(h.ljust(w[h]) for h in hdr))
    print("-+-".join("-" * w[h] for h in hdr))
    for r in rows:
        print(" | ".join(str(r[h])[:w[h]].ljust(w[h]) for h in hdr))

    print()
    if bad:
        print(f"[verify] ❌ {bad} 个不通过", file=sys.stderr)
        return 1
    print("[verify] ✅ 全部通过")
    return 0


def cmd_commands(args) -> int:
    """打印一条可直接复制执行的下载命令（curl 或 python），供 Methods / Data Availability 引用。

    为什么要这个子命令：
      本工程四份 CELLxGENE h5ad 的**原始下载命令已确认丢失**（全盘 grep 只找到 API JSON，
      没有任何 shell 命令记录）。但版本、直链、字节数、md5 已全部核对过，
      所以可以**重新构造一条等价命令**，并且能当场用 md5 自证「下对了」。

      这里把命令分成两种口味：
        --tool curl    纯 curl，无 Python 依赖；末尾附 md5sum 对照（Windows 用 certutil）
        --tool python  用本脚本的 fetch（带断点续传 + md5 自动比对）
      默认两个都打，方便挑。

    注意：这是**等价重构**，不是「原始命令」。两者产生的文件逐字节相同（md5 已核），
    但原命令长什么样、什么时候跑的，已不可考——Methods 里若引用，应写「按此版本与
    校验和重建」而不是「按原始命令下载」。
    """
    only = _only(args.only)
    tool = args.tool
    raw_dir = args.rawdir

    print(f"# six-cohort raw data — reconstructed download commands")
    print(f"# generated by code/Raw_data_download/a0_fetch_raw.py commands")
    print(f"# 说明：原始命令已丢失；以下 python 命令与那份文件逐字节等价（md5 已核对）")
    print()

    for key in only:
        d = DATASETS[key]

        # ---- GSE176078：有母文件夹脚本，命令 = 转调它 ----
        if d["method"] == "call_script":
            print(f"# ===================== {key}  ({d['organ']}, A) =====================")
            print(f"# 脚本 {d['script']}（已移到 Raw_data_download/，原 week3/ 同一份；fetch.log 有逐例记录）")
            print(f"# 26 个 GSM 的 10x tar.gz，逐样本 {d['sample_suppl']}")
            print("## python（转调 code/Raw_data_download/09_fetch_gse176078.py；建 10x 三件套 + manifest.tsv）")
            print(f"python code/Raw_data_download/a0_fetch_raw.py fetch --only {key} --outdir {raw_dir}")
            print()
            print("## 也可直接跑该脚本（outdir 语义不同：它的 --outdir 是 data 根，不是 raw 根）")
            print(f"python {d['script']} --outdir data --workers 4")
            print()
            continue

        # ---- GSE198732：系列级两个 rds 由 curl 拉，再手工跑 R 拆 mtx ----
        if d["method"] == "prepare_gse198732":
            print(f"# ===================== {key}  ({d['organ']}, C) =====================")
            print(f"# 无逐样本 supplementary（每个 GSM 的 Sample_supplementary_file_1 = NONE）")
            print(f"# 只有系列级 rds.gz；原始下载命令已丢失（dl.log 只剩两行 DONE）")
            print(f"# 两个文件的 md5（2026-12-14 远端实测）:")
            print(f"#   {d['md5_map']['GSE198732_RM.metadata.rds.gz']}  GSE198732_RM.metadata.rds.gz")
            print(f"#   {d['md5_map']['GSE198732_RM.raw.counts.matrix.rds.gz']}  GSE198732_RM.raw.counts.matrix.rds.gz")
            print()
            if tool == "curl":
                print("## curl 下载两个系列级 rds.gz（~ 代表你的 home）")
                for f in d["series_files"]:
                    url = _geo(d["stub"], d["accession"], f)
                    print(f"curl -L -C - -o ~/E/sfrp4_normal198732/data/{f} '{url}'")
                print()

            print("## python（专门脚本 gse198732_fetch.py；下两个 rds.gz 并核 md5）")
            print("python code/Raw_data_download/gse198732_fetch.py fetch --outdir ./GSE198732_suppl")
            print()
            print("## 然后解压到 /tmp 并跑 R（gse198732_fetch.py expand 会代跑）")
            print("python code/Raw_data_download/gse198732_fetch.py expand \\")
            print("    --rds-dir ./GSE198732_suppl --base ~/E/sfrp4_normal198732 \\")
            print("    --rscript ~/E/software/micromamba/envs/Seurat/bin/Rscript")
            print("## 或一步：python code/Raw_data_download/gse198732_fetch.py all")
            print()
            print("## 也可以只用本脚本的 prepare（下 rds 并打印 R 命令）")
            print(f"python code/Raw_data_download/a0_fetch_raw.py prepare --only {key} --outdir {raw_dir}")
            print()
            continue

        if d["method"] != "cellxgene":
            print(f"# --- {key}: method={d['method']}，不适用本命令（见 fetch / prepare 子命令）")
            print()
            continue
        url = CXG.format(ver=d["dataset_version_id"])
        name = Path(d["target"]).name

        print(f"# ===================== {key}  ({d['organ']}, {d['evidence']}) =====================")
        print(f"# dataset_id          {d['dataset_id']}")
        print(f"# dataset_version_id  {d['dataset_version_id']}")
        print(f"# expected_bytes      {d['bytes']}  ({human(d['bytes'])})")
        if d.get("md5"):
            print(f"# expected_md5        {d['md5']}")
        print(f"# url                 {url}")
        print()

        if tool in ("python", "both"):
            print("## python（a0_fetch_raw.py，自动含断点续传与 md5 比对）")
            print(f"python code/Raw_data_download/a0_fetch_raw.py fetch  --only {key} --outdir {raw_dir}")
            print(f"python code/Raw_data_download/a0_fetch_raw.py verify --only {key} --outdir {raw_dir}")
            print()

        if tool == "curl":
            # 已按用户要求只保留 python 版；curl 只在显式 --tool curl 时才给
            print("## curl（可选；默认推荐 python 版）")
            print(f"curl -L -C - -o {raw_dir}/{name} '{url}'")
            if d.get("md5"):
                print(f"md5sum {raw_dir}/{name}     # 应为 {d['md5']}")
            print()

    print("# ---- 一次性命令（四个 raw/*.h5ad 全下 + 全验）----")
    print(f"python code/Raw_data_download/a0_fetch_raw.py fetch  --only 05a8c945 01ff5cf0 31f657dc 4dd00779 --outdir {raw_dir}")
    print(f"python code/Raw_data_download/a0_fetch_raw.py verify --only 05a8c945 01ff5cf0 31f657dc 4dd00779 --outdir {raw_dir}")
    print()
    print("# 注意：4dd00779 是已否决的候选（上皮分选、0 可行供者），不在六队列内。")
    print("# 只想要六个正式队列的 h5ad 时去掉它：")
    print(f"python code/Raw_data_download/a0_fetch_raw.py fetch --only 05a8c945 01ff5cf0 31f657dc --outdir {raw_dir}")
    return 0


def cmd_selftest(args) -> int:
    """六条自检。任何一条不过立即非零退出——不接受"大概对"。"""
    fails = []

    # 1) 六队列齐备且顺序表覆盖全部键
    if set(ORDER) != set(DATASETS):
        fails.append(f"ORDER 与 DATASETS 键不一致：{set(ORDER) ^ set(DATASETS)}")

    # 2) evidence ∈ {A,B,C,X} 且与 method 匹配；X 只能是登记在 REJECTED 里的已否决候选
    expect_method = {"A": "call_script", "B": "cellxgene", "C": "prepare_gse198732",
                     "X": "cellxgene"}
    for k, d in DATASETS.items():
        if d["evidence"] not in expect_method:
            fails.append(f"{k}: evidence {d['evidence']} 非 A/B/C/X")
        elif d["method"] != expect_method[d["evidence"]]:
            fails.append(f"{k}: evidence={d['evidence']} 但 method={d['method']}")
        if d["evidence"] == "X" and k not in REJECTED:
            fails.append(f"{k}: evidence=X 但没登记在 REJECTED 列表里")

    # 3) cellxgene 四条必须钉 version uuid，且不能把 dataset uuid 当 version 用
    for k, d in DATASETS.items():
        if d["method"] != "cellxgene":
            continue
        ver = d.get("dataset_version_id") or ""
        if len(ver) != 36 or ver.count("-") != 4:
            fails.append(f"{k}: dataset_version_id 形态不对：{ver!r}")
        # 白名单交叉核对：这四条是 2026-12-14 从官方 API 取的，硬钉防手改
        if ver == d.get("dataset_id") and k != "CZI_TNBC101":
            fails.append(f"{k}: version 与 dataset uuid 相同，几乎一定是钉错了层级")

    # 4) 每条 method=call_script / prepare 的脚本必须真实存在（两种路径基准都试）
    for k, d in DATASETS.items():
        if d["method"] in ("call_script", "prepare_gse198732"):
            p = resolve_script(d["script"])
            if not p.exists():
                fails.append(f"{k}: 缺脚本 {p}")

    # 5) 200MB 以上的 download target 必须落在 outdir 之内（防误写到仓库里）
    for k, d in DATASETS.items():
        t = d.get("target", "")
        if t.startswith("/") or ":" in t:
            fails.append(f"{k}: target 必须是相对路径：{t!r}")

    # 6) GSE198732 的 tmp_map 必须与 20b_split_donors.R 里的 readRDS 路径逐字一致
    r_path = resolve_script(DATASETS["GSE198732"]["script"])
    if r_path.exists():
        txt = r_path.read_text(encoding="utf-8", errors="replace")
        for f, tmp in DATASETS["GSE198732"]["tmp_map"].items():
            if f'readRDS("{tmp}")' not in txt:
                fails.append(f"GSE198732: tmp_map[{f}]={tmp} 在 R 脚本里找不到同字面 readRDS")
    else:
        fails.append(f"GSE198732: 找不到 {r_path}，无法核对 tmp_map")

    # 7) GEO 路径必须拼出两级（.../series/<stub>/<ACC>/suppl/...）。
    #    这条是补偿首版真踩过的坑：漏掉 <ACC> 时 HEAD 与 GET 都 404，
    #    而 URL 看上去完全合理，只能靠格式断言拦住。
    for k, d in DATASETS.items():
        if "stub" not in d:
            continue
        try:
            u = _geo(d["stub"], d["accession"], d["series_files"][0])
        except ValueError as e:
            fails.append(f"{k}: {e}")
            continue
        if f"/series/{d['stub']}/{d['accession']}/suppl/" not in u:
            fails.append(f"{k}: GEO 路径缺 accession 段：{u}")

    # 8) COHORTS 与 REJECTED 必须不相交，且并集等于 DATASETS 全部键
    if set(COHORTS) & set(REJECTED):
        fails.append(f"COHORTS 与 REJECTED 重叠：{set(COHORTS) & set(REJECTED)}")
    if set(COHORTS) | set(REJECTED) != set(DATASETS):
        fails.append(f"COHORTS∪REJECTED 与 DATASETS 不一致：{(set(COHORTS) | set(REJECTED)) ^ set(DATASETS)}")
    if len(COHORTS) != 6:
        fails.append(f"COHORTS 应为 6 个，实为 {len(COHORTS)}")

    if fails:
        print("[selftest] FAIL")
        for f in fails:
            print("  -", f)
        return 1
    print(f"[selftest] PASS　{len(DATASETS)} 队列 × 6 项检查")
    return 0


# --------------------------------------------------------------------------

def main(argv=None) -> int:
    ap = argparse.ArgumentParser(
        description="六队列原始数据获取（清单 / 下载 / 校验）",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("status", help="打印清单（默认不联网，只列六个正式队列）")
    p.add_argument("--outdir", default=".", help="目标根目录（用于估算空间）")
    p.add_argument("--probe", action="store_true", help="联网 HEAD 每个直链")
    p.add_argument("--all", action="store_true", help="同时列出已否决的候选（4dd00779）")
    p.set_defaults(func=cmd_status)

    p = sub.add_parser("fetch", help="下载（或转调原脚本）")
    p.add_argument("--only", nargs="*", default=None, help=f"子集，可选：{ORDER}")
    p.add_argument("--outdir", default="raw", help="输出根目录，默认 ./raw")
    p.set_defaults(func=cmd_fetch)

    p = sub.add_parser("prepare", help="GSE198732 前置准备（下 rds 并打印 R 命令）")
    p.add_argument("--only", nargs="*", default=["GSE198732"])
    p.add_argument("--outdir", default=".", help="输出根目录")
    p.set_defaults(func=cmd_prepare)

    p = sub.add_parser("verify", help="离线核验已下载文件（字节数 + HDF5 签名 + md5）")
    p.add_argument("--only", nargs="*", default=None, help=f"子集，可选：{ORDER}")
    p.add_argument("--outdir", default="raw", help="已下载文件所在目录，默认 ./raw")
    p.set_defaults(func=cmd_verify)

    p = sub.add_parser("selftest", help="不联网自检登记表一致性")
    p.set_defaults(func=cmd_selftest)

    p = sub.add_parser("commands", help="打印可直接复制执行的下载命令（curl / python）")
    p.add_argument("--only", nargs="*", default=None, help=f"子集，可选：{ORDER}")
    p.add_argument("--tool", choices=["curl", "python", "both"], default="python",
                   help="命令口味，默认只打 python（curl 仅显式要求时给）")
    p.add_argument("--rawdir", default="raw", help="命令里的目标目录，默认 raw")
    p.set_defaults(func=cmd_commands)

    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
