#!/usr/bin/env bash
# 每写完一节跑一次：数字没动 + 正文都标了编号。
# 用法（在 paperA_xfer_diagnosis/ 下）：bash code/gate.sh
set -u

echo "=== 0/3 规则一致性（AGENTS.md 与代码是否脱节） ==="
python code/check_writing.py --rules
rc0=$?

echo
echo "=== 1/3 冻结校验（数字是否被改动） ==="
python code/freeze.py --verify
rc1=$?

echo
echo "=== 2/3 正文编号检查（每段数字是否有 [Fn]） ==="
python code/check_writing.py --dir manuscript
rc2=$?

echo
echo
echo "=== 3/3 结论汇总 ==="
if [ $rc0 -eq 0 ] && [ $rc1 -eq 0 ] && [ $rc2 -eq 0 ]; then
  echo "✅ 本节通过：规则一致、数字未动、编号齐全"
  exit 0
fi
echo "❌ 未通过（rules=$rc0 freeze=$rc1 check=$rc2）—— 见 AGENTS.md §1 与 §7"
exit 1
