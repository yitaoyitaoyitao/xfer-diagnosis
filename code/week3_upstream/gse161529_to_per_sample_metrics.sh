#!/usr/bin/env bash
# =============================================================================
# gse161529_to_per_sample_metrics.sh
# GSE161529（第 7 个队列 / 参照臂）: GEO 原始下载 -> 逐样本 QC/定量 -> per_sample_metrics.csv
# 只做这两步（01_fetch_geo.py -> 02_process_samples.py）；不跑 03/04 判定脚本，
# 也不把该队列并入六队列主矩阵。
#
# 用法（在复核树根 PaperA_manual_check/ 下）：
#   bash code/week3_upstream/gse161529_to_per_sample_metrics.sh
#   bash code/week3_upstream/gse161529_to_per_sample_metrics.sh --list-only
#   bash code/week3_upstream/gse161529_to_per_sample_metrics.sh --jobs 4
#
# 环境变量：
#   UPY          python 解释器（默认 micromamba scgpt_protocol：py3.10.22 / scanpy 1.11.5）
#   XFERSIM_ROOT 复核树根（默认脚本所在目录的上两级）
#
# 输入：raw/GSE161529/data/raw/GSM*/（01 下载；已存在且 gzip 完整则跳过续跑）
# 输出：raw/GSE161529/data/manifest.tsv
#       raw/GSE161529/results/per_sample_metrics.csv + run_info.json
#       results/week3/gse161529/per_sample_metrics.csv + run_info.json（第 0b 步留档）
#       results/week3/logs/{01,02}_gse161529.log
# =============================================================================
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${XFERSIM_ROOT:-$(cd "$HERE/../.." && pwd)}"
PY="${UPY:-/home/xiutao/E/software/micromamba/envs/scgpt_protocol/bin/python}"
FETCH="$HERE/01_fetch_geo.py"
PROCESS="$HERE/02_process_samples.py"
RAW_DIR="$ROOT/raw/GSE161529"
OUT_DIR="$ROOT/results/week3/gse161529"
LOG_DIR="$ROOT/results/week3/logs"

LIST_ONLY=0
ARGS=()
for a in "$@"; do
  if [ "$a" = "--list-only" ]; then
    LIST_ONLY=1
  fi
  ARGS+=("$a")
done

[ -x "$PY" ] || { echo "找不到解释器：$PY（可用 UPY=/path/to/python 覆盖）" >&2; exit 1; }
[ -f "$FETCH" ] || { echo "缺少脚本：$FETCH" >&2; exit 1; }
[ -f "$PROCESS" ] || { echo "缺少脚本：$PROCESS" >&2; exit 1; }

mkdir -p "$RAW_DIR" "$OUT_DIR" "$LOG_DIR"
cd "$RAW_DIR"

echo "[1/2] GSE161529 下载 / 分类（--include-er：13 Normal + 8 TNBC + 19 ER+）"
OMP_NUM_THREADS=1 "$PY" "$FETCH" --outdir data --include-er "${ARGS[@]}" 2>&1 | tee "$LOG_DIR/01_gse161529.log"

if [ "$LIST_ONLY" = "1" ]; then
  echo "--list-only：结束（未下载、未计算指标）"
  exit 0
fi

[ -s "$RAW_DIR/data/manifest.tsv" ] || { echo "缺少 data/manifest.tsv" >&2; exit 1; }

echo "[2/2] 逐样本 QC / 归一化 / 区室注释 / SFRP4 定量（02_process_samples.py）"
OMP_NUM_THREADS=1 "$PY" "$PROCESS" --manifest data/manifest.tsv --outdir results 2>&1 | tee "$LOG_DIR/02_gse161529.log"

cp -p "$RAW_DIR/results/per_sample_metrics.csv" "$OUT_DIR/per_sample_metrics.csv"
cp -p "$RAW_DIR/results/run_info.json" "$OUT_DIR/run_info.json"

echo "完成：$OUT_DIR/per_sample_metrics.csv"
echo "行数（不含表头）：$(( $(wc -l < "$OUT_DIR/per_sample_metrics.csv") - 1 ))"
md5sum "$OUT_DIR/per_sample_metrics.csv" "$OUT_DIR/run_info.json"
echo "注：md5 每次运行会因 elapsed_s 与行序（01 并发下载完成序）不同；逐 GSM 数值应与冻结版 ~/E/sfrp4_week3/results/per_sample_metrics.csv 一致。"
