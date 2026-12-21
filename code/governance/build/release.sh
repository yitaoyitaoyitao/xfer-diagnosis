#!/usr/bin/env bash
# 全闸门（构建半程）：一条命令从 manuscript/ 源文本重建全部投稿交付物，再跑一遍写作闸门。
# 脚本位置：code/governance/build/release.sh；可从任意目录运行：
#   bash code/governance/build/release.sh [版本号，默认 v8]
#
# 顺序固定，避免"改了源文本但某份交付物还是旧的"：
#   1. 40_clean_submission.py    manuscript/*.md -> manuscript/submission/*.md（统一清洗/符号）
#   2. sync_inputs.py            submission/Manuscript.md -> manuscript_review/Manuscript.md
#                                figures/A*_caption.md   -> manuscript_review/legends_raw.json
#   3. build_submission.py VER   publication 版 docx/txt（去审稿头、行号、页码）
#   4. build_review.py VER       review_draft_VER.html（读 2 的产物）
#   5. build_docx.py VER         Manuscript_review_draft_VER.docx/txt（读 html）
#   6. a_suppl_pack.py           supplementary/ 的 xlsx/CSV（需 openpyxl；缺失则明确标 skipped）
#   7. gate.sh                   规则一致 + 冻结断言/md5 + 正文与图注编号 + 结论台账 + 检查器回归
#
# 1–6 在 code/governance/build/；7 在 code/governance/gate/。
# 不在本脚本内的一步：从原始输入重跑分析并与冻结 md5 比对（code/governance/repro/repro_check.py），
# 那是冻结之前的可复现性检查，见 README "Reproducing"。
set -u

ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$ROOT" || exit 2
VER="${1:-v8}"
BUILD="code/governance/build"
GATE="code/governance/gate"

step=0
fail=""
skip=""
run() {  # run <标签> <命令...>
  local label="$1"; shift
  step=$((step + 1))
  echo
  echo "=== $step. $label ==="
  "$@"
  local rc=$?
  if [ $rc -ne 0 ]; then
    echo "!! 第 $step 步失败（$label, rc=$rc）"
    fail="$fail $step:$label"
  fi
  return $rc
}

# 前置：构建文档需要 python-docx
if ! python -c "import docx" >/dev/null 2>&1; then
  echo "!! 缺 python-docx：先 pip install python-docx（本机若装在临时目录，请把该目录加进 PYTHONPATH 后重跑）"
  exit 2
fi

run "清洗投稿文本 (40_clean_submission.py)" python "$BUILD/40_clean_submission.py" || true
if [ -n "$fail" ]; then
  echo; echo "源文本清洗失败，停止后续构建。"; exit 1
fi

run "同步审稿版输入 (sync_inputs.py)" python "$BUILD/sync_inputs.py" || true
run "构建投稿版 docx/txt ($VER)" python "$BUILD/build_submission.py" "$VER" || true
run "构建审稿版 HTML ($VER)" python "$BUILD/build_review.py" "$VER" || true
run "构建审稿版 docx/txt ($VER)" python "$BUILD/build_docx.py" "$VER" || true

# 补充材料：缺 openpyxl 时明确跳过（不算通过，也不算失败）
step=$((step + 1))
echo
echo "=== $step. 重建补充材料 (a_suppl_pack.py) ==="
if python -c "import openpyxl" >/dev/null 2>&1; then
  python "$BUILD/a_suppl_pack.py"
  rc=$?
  if [ $rc -ne 0 ]; then echo "!! 第 $step 步失败（a_suppl_pack.py, rc=$rc）"; fail="$fail $step:suppl"; fi
else
  echo "⏭  skipped：缺 openpyxl（pip install openpyxl 后重跑可重建 supplementary/）"
  skip="$skip $step:suppl(缺openpyxl)"
fi

run "最终闸门 (gate.sh)" bash "$GATE/gate.sh" || true

echo
echo "=== 汇总 ==="
echo "版本: $VER"
ls -l --time-style=+%H:%M "manuscript_review/Manuscript_submission_${VER}.docx" \
      "manuscript_review/Manuscript_review_draft_${VER}.docx" \
      "manuscript_review/review_draft_${VER}.html" 2>/dev/null | awk '{print "  "$6" "$7}'
if [ -n "$skip" ]; then echo "跳过:$skip"; fi
if [ -z "$fail" ]; then
  echo "✅ 全部通过：投稿版、审稿版、补充材料（若运行）均由同一份源文本重建，闸门通过"
  exit 0
fi
echo "❌ 失败:$fail"
exit 1
