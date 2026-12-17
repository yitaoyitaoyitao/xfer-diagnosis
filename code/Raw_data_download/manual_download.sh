#PaperA_manual_check is the root folder
#this script is in the code/00.raw_data_download/ folder
cd ../../raw

aria2c -x16 -s16 -c -o 01ff5cf0.h5ad "https://datasets.cellxgene.cziscience.com/229e74ee-9b3e-4ab2-bddb-9eccbac85b48.h5ad"

aria2c -x16 -s16 -c -o 31f657dc.h5ad "https://datasets.cellxgene.cziscience.com/30747cff-bc75-41f1-8d64-e6144075ff5a.h5ad"

aria2c -x16 -s16 -c -o 05a8c945.h5ad "https://datasets.cellxgene.cziscience.com/4a8b9568-965e-46b8-a427-baab6bf018e5.h5ad"

aria2c -x16 -s16 -c -o CZI_TNBC101.h5ad "https://datasets.cellxgene.cziscience.com/af8c4fce-4c63-4671-b339-91a383cf36f6.h5ad"

md5sum *.h5ad
# c87ff876073d46e9f0839b2b36908711  01ff5cf0.h5ad
# 2738c54c6328ea54d2275057a7f2ab5e  05a8c945.h5ad
# 6fed4b486749683c6fc93d183dc4ee06  31f657dc.h5ad
# 0a9dfadc36fb833a23170fcd63cd9e83  CZI_TNBC101.h5ad

ls -l *.h5ad
# -rwxr-xr-x 1 xiutao xiutao   670537560 12月 14 20:29 01ff5cf0.h5ad
# -rwxr-xr-x 1 xiutao xiutao 30875155333 12月 14 20:42 05a8c945.h5ad
# -rwxr-xr-x 1 xiutao xiutao   959554022 12月 14 20:31 31f657dc.h5ad
# -rwxr-xr-x 1 xiutao xiutao  4522979904 12月 15 04:51 CZI_TNBC101.h5ad


#GSE198732 download
aria2c -c -o GSE198732/GSE198732_RM.metadata.rds.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198732/suppl/GSE198732_RM.metadata.rds.gz"
aria2c -x16 -s16 -c -o GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198732/suppl/GSE198732_RM.raw.counts.matrix.rds.gz"

md5sum GSE198732/GSE198732_RM.*.rds.gz
# e0691b9b0bdc9494d3f4ed2cb0500e7c  GSE198732/GSE198732_RM.metadata.rds.gz
# 65f5fca2a325793896dbc5b53f0155f9  GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz
ls -l *.gz
# -rwxr-xr-x 1 xiutao xiutao   1734766 12月 14 21:02 GSE198732_RM.metadata.rds.gz
# -rwxr-xr-x 1 xiutao xiutao 462824910 12月 14 21:15 GSE198732_RM.raw.counts.matrix.rds.gz


gzip -dc GSE198732/GSE198732_RM.metadata.rds.gz > GSE198732/GSE198732_RM.metadata.rds
gzip -dc GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz > GSE198732/GSE198732_RM.raw.counts.matrix.rds
Rscript ../code/00.raw_data_download/GSE198732_split_donors.R

#GSE176078 download
/home/xiutao/E/venvs/p2traj/bin/python code/00.raw_data_download/09_fetch_gse176078.py --outdir raw/GSE176078 --workers 8

# ① 抓取 26 例的 clinical_subtype ...
#    GSM5354513 CID3586    HER2+/ER+      -> HER2plus_ERplus
#    GSM5354514 CID3838    HER2+          -> HER2plus
#    GSM5354515 CID3921    HER2+          -> HER2plus
#    GSM5354516 CID3941    ER+            -> ERplus
#    GSM5354517 CID3946    TNBC           -> TNBC
#    GSM5354518 CID3948    ER+            -> ERplus
#    GSM5354519 CID3963    ER+            -> ERplus
#    GSM5354520 CID4040    ER+            -> ERplus
#    GSM5354521 CID4066    HER2+/ER+      -> HER2plus_ERplus
#    GSM5354522 CID4067    ER+            -> ERplus
#    GSM5354523 CID4290A   ER+            -> ERplus
#    GSM5354524 CID4398    ER+            -> ERplus
#    GSM5354525 CID44041   TNBC           -> TNBC
#    GSM5354526 CID4461    ER+            -> ERplus
#    GSM5354527 CID4463    ER+            -> ERplus
#    GSM5354528 CID4465    TNBC           -> TNBC
#    GSM5354529 CID4471    ER+            -> ERplus
#    GSM5354530 CID4495    TNBC           -> TNBC
#    GSM5354531 CID44971   TNBC           -> TNBC
#    GSM5354532 CID44991   TNBC           -> TNBC
#    GSM5354533 CID4513    TNBC           -> TNBC
#    GSM5354534 CID4515    TNBC           -> TNBC
#    GSM5354535 CID45171   HER2+          -> HER2plus
#    GSM5354536 CID4523    TNBC           -> TNBC
#    GSM5354537 CID4530N   ER+            -> ERplus
#    GSM5354538 CID4535    ER+            -> ERplus

# ② 并发下载并整理（workers=8）...
#    [ok] GSM5354517 CID3946 1.6MB 774 cells
#    [ok] GSM5354516 CID3941 2.4MB 631 cells
#    [ok] GSM5354518 CID3948 6.5MB 2327 cells
#    [ok] GSM5354519 CID3963 14.8MB 3527 cells
#    [ok] GSM5354520 CID4040 17.4MB 2531 cells
#    [ok] GSM5354515 CID3921 17.4MB 3024 cells
#    [ok] GSM5354522 CID4067 16.9MB 3764 cells
#    [ok] GSM5354526 CID4461 1.4MB 631 cells
#    [ok] GSM5354513 CID3586 19.7MB 6178 cells
#    [ok] GSM5354528 CID4465 2.8MB 1564 cells
#    [ok] GSM5354514 CID3838 22.5MB 2353 cells
#    [ok] GSM5354524 CID4398 9.7MB 4451 cells
#    [ok] GSM5354525 CID44041 8.5MB 2131 cells
#    [ok] GSM5354521 CID4066 25.5MB 5309 cells
#    [ok] GSM5354527 CID4463 7.8MB 1138 cells
#    [ok] GSM5354523 CID4290A 32.1MB 5789 cells
#    [ok] GSM5354535 CID45171 12.4MB 2447 cells
#    [ok] GSM5354536 CID4523 12.0MB 1754 cells
#    [ok] GSM5354534 CID4515 33.3MB 4149 cells
#    [ok] GSM5354530 CID4495 40.0MB 7985 cells
#    [ok] GSM5354533 CID4513 40.1MB 5619 cells
#    [ok] GSM5354531 CID44971 45.0MB 7986 cells
#    [ok] GSM5354532 CID44991 43.2MB 7023 cells
#    [ok] GSM5354537 CID4530N 36.8MB 4409 cells
#    [ok] GSM5354529 CID4471 55.9MB 8609 cells
#    [ok] GSM5354538 CID4535 32.5MB 3961 cells

# ③ 队列构成（GEO clinical_subtype，四臂互斥）
#                   n  cells  median_cells
# label
# ERplus           12  41768        3646.0
# HER2plus          3   7824        2447.0
# HER2plus_ERplus   2  11487        5744.0
# TNBC              9  38985        4149.0

# 已写出 raw/GSE176078/manifest.tsv 与 raw/GSE176078/fetch_info.json
