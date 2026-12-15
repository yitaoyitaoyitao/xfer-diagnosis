# Run from the repository root (all paths below are relative to it).
# PY: interpreter with numpy / pandas / scipy / matplotlib (figures were rendered with matplotlib 3.10.9)
PY=${PY:-python3}
#region manual_download
cd raw

aria2c -x16 -s16 -c -o 01ff5cf0.h5ad "https://datasets.cellxgene.cziscience.com/229e74ee-9b3e-4ab2-bddb-9eccbac85b48.h5ad"

aria2c -x16 -s16 -c -o 31f657dc.h5ad "https://datasets.cellxgene.cziscience.com/30747cff-bc75-41f1-8d64-e6144075ff5a.h5ad"

aria2c -x16 -s16 -c -o 05a8c945.h5ad "https://datasets.cellxgene.cziscience.com/4a8b9568-965e-46b8-a427-baab6bf018e5.h5ad"

aria2c -x16 -s16 -c -o CZI_TNBC101.h5ad "https://datasets.cellxgene.cziscience.com/af8c4fce-4c63-4671-b339-91a383cf36f6.h5ad"

md5sum *.h5ad
# c87ff876073d46e9f0839b2b36908711  ./01ff5cf0.h5ad
# 2738c54c6328ea54d2275057a7f2ab5e  ./05a8c945.h5ad
# 6fed4b486749683c6fc93d183dc4ee06  ./31f657dc.h5ad
# 0a9dfadc36fb833a23170fcd63cd9e83  ./CZI_TNBC101.h5ad

#GSE198732 download
aria2c -c -o GSE198732/GSE198732_RM.metadata.rds.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198732/suppl/GSE198732_RM.metadata.rds.gz"
aria2c -x16 -s16 -c -o GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz \
  "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE198nnn/GSE198732/suppl/GSE198732_RM.raw.counts.matrix.rds.gz"

md5sum GSE198732/GSE198732_RM.*.rds.gz
# e0691b9b0bdc9494d3f4ed2cb0500e7c  GSE198732/GSE198732_RM.metadata.rds.gz
# 65f5fca2a325793896dbc5b53f0155f9  GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz

gzip -dc GSE198732/GSE198732_RM.metadata.rds.gz > GSE198732/GSE198732_RM.metadata.rds
gzip -dc GSE198732/GSE198732_RM.raw.counts.matrix.rds.gz > GSE198732/GSE198732_RM.raw.counts.matrix.rds
Rscript ../code/00.raw_data_download/GSE198732_split_donors.R

#GSE176078 download (26 GSM tar -> 10x triplets + manifest)
cd ..
$PY code/00.raw_data_download/09_fetch_gse176078.py --outdir raw/GSE176078 --workers 8

#endregion

#region 0b week3 上游逐样本表重算（6 张，供 Fig.1b 与第 5 步 30/31/32 的只读输入；输入为第 0 步 raw/）
#   另加 GSE161529 参照队列（第 7 个队列，只供 11 的 --ref-metrics，不并入主矩阵）
#   脚本原件在项目同级 week3/；复核目录在 code/week3_upstream/
#   冻结版由 micromamba scgpt_protocol 环境（python 3.10.22 / scanpy 1.11.5）生成，逐字节复现须同环境
UPY=~/E/software/micromamba/envs/scgpt_protocol/bin/python
W=results/week3
mkdir -p $W/logs
#   GSE161529：独立脚本一步完成 下载 → per_sample_metrics.csv（内部调 01 --include-er、02 并拷入 $W/gse161529/）
#   40 例（13 Normal / 8 TNBC / 19 ER+，约 1.4 GB）；raw 放 raw/GSE161529/data/ 不进 results/；已存在则跳过续跑
UPY="$UPY" bash code/week3_upstream/gse161529_to_per_sample_metrics.sh
#   GSE176078：02 双轨逐样本 → 11 annot_agreement() → 12 作者口径（主口径 23 例 + 小 CAF 补表 3 例）
OMP_NUM_THREADS=1 $UPY code/week3_upstream/02_process_samples.py --manifest raw/GSE176078/manifest.tsv \
    --outdir $W/gse176078/results --save-h5ad > $W/logs/02.log 2>&1
OMP_NUM_THREADS=1 $UPY code/week3_upstream/11_crosscohort.py \
    --new-metrics $W/gse176078/results/per_sample_metrics.csv \
    --new-manifest raw/GSE176078/manifest.tsv \
    --ref-metrics $W/gse161529/per_sample_metrics.csv \
    --outdir $W/gse176078/results_cross > $W/logs/11.log 2>&1
OMP_NUM_THREADS=1 $UPY code/week3_upstream/12_author_annot.py --manifest raw/GSE176078/manifest.tsv \
    --outdir $W/gse176078/results_author > $W/logs/12_author.log 2>&1
OMP_NUM_THREADS=1 $UPY code/week3_upstream/12_author_annot.py --manifest raw/GSE176078/manifest.tsv \
    --outdir $W/gse176078/results_author_smallcaf --min-caf 5 \
    --only GSM5354516,GSM5354518,GSM5354533 > $W/logs/12_smallcaf.log 2>&1
#   GSE198732：20b 拆分（第 0 步）→ 21 逐样本指标
OMP_NUM_THREADS=1 $UPY code/week3_upstream/21_process_198732.py --root raw/GSE198732 \
    --outdir $W/normal198732/results > $W/logs/21.log 2>&1
#   CZI_TNBC101：41 逐供者指标（29 供者）
OMP_NUM_THREADS=1 $UPY code/week3_upstream/41_process_tnbc101.py --h5ad raw/CZI_TNBC101.h5ad \
    --outdir $W/tnbc101/results_tnbc101 > $W/logs/41.log 2>&1
#   两张 natural 表 = 其中两表（逐字节同 md5）
cp $W/gse176078/results_cross/annotation_check.csv results/natural/176078_per_sample_precision.csv
cp $W/normal198732/results/per_sample_metrics.csv results/natural/198732_per_sample_metrics.csv
#endregion

#region 1 门控（5 条规则 × 6 队列）
systemd-run --user --scope -p MemoryMax=40G -p MemorySwapMax=0 \
  env OMP_NUM_THREADS=1 \
  ~/E/venvs/p2traj/bin/python code/a5_gate.py \
    --raw raw --outdir results \
    --datasets 01ff5cf0 31f657dc 05a8c945 --backed

$PY code/a6_breast_units.py --cohort gse198732 \
    --root raw/GSE198732 --outdir results/a6

$PY code/a6_breast_units.py --cohort gse176078 \
    --root raw/GSE176078/raw --outdir results/a6

$PY code/a6_breast_units.py --cohort czi \
    --root raw/CZI_TNBC101.h5ad --outdir results/a6

#endregion

#region 2 队列级汇总 + 位移分解 + q 离散/置换/项主导（冻结版位于 results/coupling/benchmark/a5_batch/）
$PY code/a5_summarize.py --per-donor results/gate_per_donor.csv --outdir results/q_analysis
$PY code/a5_q.py --per-donor results/gate_per_donor.csv --outdir results/q_analysis
$PY code/a_q_dispersion.py --per-donor results/gate_per_donor.csv --rules-dir results/q_analysis --outdir results/q_analysis
$PY code/a_q_shuffle.py    --per-donor results/gate_per_donor.csv --outdir results/q_analysis
$PY code/a_q_terms.py      --rules-dir results/q_analysis --summary results/q_analysis/summary_pooled.csv --outdir results/q_analysis
#   gate_per_donor_all.csv 为多队列并表历史产物（a_merge_cohorts.py --base <肺+胰> --add <结肠>）；
#   现行 a5_gate 三队列一次跑出的 results/gate_per_donor.csv 数值列与其逐格相同，仅旧 38 行 55 个审计列由空补齐
# 2b R2 标定（输入 gate_lung_panc.csv ≡ 第 1 步门控表中 dataset∈{01ff5cf0,31f657dc} 的 38 行，md5 43455e4b…）
$PY code/a_r2_calib.py --per-donor results/coupling/r2_calib/gate_lung_panc.csv --outdir results/coupling/r2_calib
#endregion

#region 3 乳腺并表 → 30 单元
mkdir -p results/a5
cp -p results/gate_per_donor.csv results/a5/gate_per_donor_all.csv
$PY code/a6_merge_units.py --a6 results/a6 --a5 results/a5 \
    --old176078 results/week3/gse176078/results/per_sample_metrics.csv \
    --old198732 results/week3/normal198732/results/per_sample_metrics.csv \
    --oldczi    results/week3/tnbc101/results_tnbc101/per_donor_metrics.csv
$PY code/a6_cross_unit.py --dir results/a6
#endregion

#region 4 CellTypist 对照
#make use of script: sparse_compat.py and a7_summarize.py
$PY code/a7_celltypist.py --dataset 01ff5cf0 --root raw/01ff5cf0.h5ad --outdir results/a7
$PY code/a7_celltypist.py --dataset 05a8c945 --root raw/05a8c945.h5ad --outdir results/a7
$PY code/a7_celltypist.py --dataset 31f657dc --root raw/31f657dc.h5ad --outdir results/a7
$PY code/a7_summarize.py

#endregion

#region 5 模拟与出图（Fig.2 / Fig.3 / Fig.4）
#   XFERSIM_INPUTS 指向上一步本地重算的上游表根（未设置则回退 ~/E 原路径，冻结口径不变）
export XFERSIM_ROOT=$PWD XFERSIM_INPUTS=$PWD/results/week3 OMP_NUM_THREADS=1
$PY code/30_dilution_sim.py  
$PY code/31_coupling_sim.py  
$PY code/32_figA2.py   # Fig.2；须在 30 之后（读 dilution_curves/real_points/sim_input_all26），需同目录 a_stats.py
#endregion

#region Fig.1 / Fig.5 / Fig.6
OMP_NUM_THREADS=1 $PY code/a_rho_floor_obs.py
OMP_NUM_THREADS=1 $PY code/a_report_fit_tables.py
OMP_NUM_THREADS=1 $PY code/a_report_corrections.py
OMP_NUM_THREADS=1 $PY code/a_text_support.py
OMP_NUM_THREADS=1 $PY code/a_coupling_fold.py
OMP_NUM_THREADS=1 $PY code/34_figA1.py
OMP_NUM_THREADS=1 $PY code/33_figA5.py
OMP_NUM_THREADS=1 $PY code/35_figA6.py
#endregion

#region # ---- 核验 ----
python code/freeze.py --audit          # 生成 FREEZE.md + 全树 md5（复核为实际扫描数）
python code/freeze.py --verify         # 146 assertions + full md5 check
#endregion