#!/usr/bin/env bash
# 快闸门（每写完一节跑一次 / 每次改稿改代码跑一次）：
# 规则没脱节 + 数字没动 + 正文与图注编号齐全 + 结论台账合规 + 检查器回归。
# 脚本位置：code/governance/gate/gate.sh；可从任意目录运行：
#   bash code/governance/gate/gate.sh
set -u

ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
cd "$ROOT" || exit 2
GATE="code/governance/gate"

n=6

echo "=== 0/$n 规则一致性（AGENTS.md 与代码是否脱节） ==="
python "$GATE/check_writing.py" --rules
rc0=$?

echo
echo "=== 1/$n 冻结校验（数字是否被改动） ==="
python "$GATE/freeze.py" --verify
rc1=$?

echo
echo "=== 2/$n 正文编号检查（每段数字是否有 [Fn]） ==="
python "$GATE/check_writing.py" --dir manuscript
rc2=$?

echo
echo "=== 3/$n 图注编号检查（图注与 Alt text 数字是否有 [Fn]） ==="
python "$GATE/check_writing.py" --dir figures
rc3=$?

echo
echo "=== 4/$n 结论台账检查（claims.json：证据编号/范围/失效条件/禁用表述） ==="
python "$GATE/check_claims.py"
rc4=$?

echo
echo "=== 5/$n 检查器回归测试（test_writing_rules.py + test_check_claims.py） ==="
python "$GATE/test_writing_rules.py"
rc5a=$?
echo
python "$GATE/test_check_claims.py"
rc5b=$?
rc5=$(( rc5a != 0 || rc5b != 0 ))

echo
echo "=== $n/$n 结论汇总 ==="
if [ $rc0 -eq 0 ] && [ $rc1 -eq 0 ] && [ $rc2 -eq 0 ] && [ $rc3 -eq 0 ] && [ $rc4 -eq 0 ] && [ $rc5 -eq 0 ]; then
  echo "✅ 本节通过：规则一致、数字未动、正文与图注编号齐全、结论台账合规、检查器回归通过"
  exit 0
fi
echo "❌ 未通过（rules=$rc0 freeze=$rc1 check=$rc2 figures=$rc3 claims=$rc4 tests=$rc5a/$rc5b）—— 见 AGENTS.md §1 与 §7"
exit 1
