#!/usr/bin/env python
"""
检查器回归：把「该拦」与「该放」的写法固化成可执行用例。

为什么单独一个文件
------------------
`check_writing.py` 的每条规则都在 2026-12-14 被改过 4 次（紧邻、词形后缀、CI 组、
元信息区、阈值定语、DOI、Unicode 负号、词串边界）。每次改动都能让旧的假错消失，
也都能让旧的**真错**悄悄溜走——前五轮就发生过一次（按「组」加换算值，放过真错）。
所以每次改规则都要跑这里：`python code/test_writing_rules.py`，非零即不许提交。

用例分两栏：
  BLOCK  —— 必须被拦（漏放 = 检查器失效）
  ALLOW  —— 必须放行（误拦 = 逼作者写反英语的句子，规则会被绕过）

用法：python code/test_writing_rules.py
"""

import re
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CHECKER = ROOT / "code" / "check_writing.py"

# (说明, 正文片段, 是否应被拦)
CASES = [
    # ---------------- 该拦 ----------------
    ("远距借号：0.270 后 40 字才是 [F41]", "precision 0.270 was reported across the three organs [F41]", True),
    ("二数一标：0.468 and 0.270 [F49]", "values 0.468 and 0.270 [F49]", True),
    ("区间一标：0.468 to 0.983 [F41]", "values 0.468 to 0.983 [F41]", True),
    ("中文二数一标：0.804、0.126 [F108]", "在 n=12 与 n=15 时为 0.804、0.126 [F108]", True),
    ("标错编号：0.270 标成 [F41]", "precision was 0.270 [F41]", True),
    ("词串过长（>40 字符）", "calls only 60% of the true domain in the fetal pancreatic islet atlas of the donor [F85]", True),
    ("词串中间夹数字（一标多值）", "calls only 60% of 12 the true domain [F85]", True),
    # ---------------- 该放 ----------------
    ("单值紧跟", "rho was 0.468 [F41] in lung", False),
    ("倍数词形后缀", "over-calls 4.21-fold in lung [F84]", False),
    ("中文倍数", "肺过判 4.21 倍 [F84]", False),
    ("多值各自紧跟", "from 0.468 [F41] to 0.983 [F46]", False),
    ("名词短语间隔（7 词）", "calls only 60% of the true domain in fetal pancreas [F85]", False),
    ("CI 三元组尾标", "in 96.7% [F24] of runs (95% CI 94.0-98.2%) [F27] [F28]", False),
    ("阈值作定语", "The 0.85 cut-off has no resolution at small n.", False),
    ("阈值不等式", "rho >= 0.85 treated as a pass", False),
    ("全角负号", "簇级门控 −0.43 [F115]、", False),
    ("DOI 不当统计量", "doi:10.1093/biomethods/bpag069", False),
    ("正文括号内引注", "（本地门控与 CellTypist）", False),
]

# 用一个已知存在的编号，取值取自 FREEZE.md；对不上的用例本来就会被「数值不符」拦下，
# 这里只看**紧邻**这一类问题是否与预期一致。
HEAD = """# 回归夹具

**Results.** {body}

"""


def run_one(body: str) -> str:
    with tempfile.TemporaryDirectory() as td:
        f = Path(td) / "case.md"
        f.write_text(HEAD.format(body=body), encoding="utf-8")
        r = subprocess.run([sys.executable, str(CHECKER), "--dir", td],
                           capture_output=True, text=True, cwd=str(ROOT))
        return r.stdout + r.stderr


def main() -> int:
    bad = 0
    for desc, body, should_block in CASES:
        out = run_one(body)
        blocked = "❌" in out
        # 数值一致性失败也会打 ❌，故只认「紧邻」与「二数一标」两类
        prox = "未紧邻" in out or "缺编号" in out
        if should_block:
            ok = blocked
            kind = "拦" if ok else "漏放"
        else:
            ok = not prox
            kind = "放行" if ok else "误拦"
        if not ok:
            bad += 1
        print("%s %-34s %s" % ("✅" if ok else "❌", desc, kind))
        if not ok:
            print("    " + out.strip().replace("\n", "\n    ")[:600])
    print()
    if bad:
        print("❌ %d 个用例不符预期" % bad)
        return 1
    print("✅ 全部 %d 个用例符合预期" % len(CASES))
    return 0


if __name__ == "__main__":
    sys.exit(main())
