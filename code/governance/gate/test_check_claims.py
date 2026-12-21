#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""check_claims.py 的回归测试：把「该拦」与「该放」的台账写法固化成可执行用例。

用法：python code/governance/gate/test_check_claims.py
退出码 0 表示全部用例符合预期。
"""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CHECKER = ROOT / "code" / "governance" / "gate" / "check_claims.py"

BASE = {
    "id": "C1",
    "text": "在 30 个主矩阵单元上，终点 rho 的上界为 0.998。",
    "evidence": ["F313"],
    "scope": "30 个数据集×规则单元；主终点口径",
    "falsifier": "若重算任一单元越出该范围，或单元不属于这 30 个单元，该表述失效。",
    "status": "supported",
}


def claim(**kw):
    c = copy.deepcopy(BASE)
    c.update(kw)
    return c


def run(claims, tmpdir, manuscript=None):
    p = Path(tmpdir) / "claims.json"
    p.write_text(json.dumps({"claims": claims}, ensure_ascii=False), encoding="utf-8")
    cmd = [sys.executable, str(CHECKER), "--claims", str(p)]
    if manuscript is None:
        cmd.append("--no-manuscript")
    else:
        cmd += ["--manuscript", str(manuscript)]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=str(ROOT))
    return r.returncode, r.stdout + r.stderr


# (说明, 台账条目列表, 期望是否通过)
CASES = [
    # ---------------- 该放 ----------------
    ("合法结论", [claim()], True),
    ("机制句 + 条件式 falsifier", [claim(
        text="这个区室的 rho 因为低 precision 而保持高位。",
        falsifier="若 precision 低于 0.60 或不一致性出现，该表述失效。")], True),
    ("英文机制句 + unless", [claim(
        text="rho always stays high because the ordering is preserved.",
        falsifier="This fails unless the ordering is preserved.")], True),
    ("limited 状态允许", [claim(status="limited")], True),
    ("withdrawn 状态允许并保留追溯", [claim(status="withdrawn")], True),
    ("多条不同编号", [claim(id="C1"), claim(id="C2", evidence=["F314"])], True),
    # ---------------- 该拦 ----------------
    ("缺 evidence 字段", [{k: v for k, v in BASE.items() if k != "evidence"}], False),
    ("evidence 为空", [claim(evidence=[])], False),
    ("evidence 查无此号", [claim(evidence=["F9999"])], False),
    ("evidence 写区间（须展开）", [claim(evidence=["F500–F503"])], False),
    ("evidence 非 Fn 形式", [claim(evidence=["F1a"])], False),
    ("scope 为空", [claim(scope="")], False),
    ("scope 泛化词「所有」", [claim(scope="所有")], False),
    ("scope 泛化词 all", [claim(scope="all")], False),
    ("scope 占位符 *", [claim(scope="*")], False),
    ("falsifier 为空", [claim(falsifier="")], False),
    ("falsifier 占位符 TBD", [claim(falsifier="TBD")], False),
    ("机制句「因为」但 falsifier 无条件写法", [claim(
        text="这个区室的 rho 因为低 precision 而保持高位。",
        falsifier="重算时数值会变化。")], False),
    ("英文必然词但 falsifier 无条件写法", [claim(
        text="rho always stays high across cohorts.",
        falsifier="It may change with a different cohort.")], False),
    ("value 含机制词「取决于」且 falsifier 无条件写法", [claim(
        text="这种压缩取决于参考丰度的分布。",
        falsifier="换数据就会不同。")], False),
    ("禁用表述 rho 与实现无关", [claim(text="rho 与实现无关，换实现也一样。")], False),
    ("禁用表述 稀释会扭曲组间差异", [claim(
        text="稀释的影响。", falsifier="若出现稀释会扭曲组间差异则失效。")], False),
    ("status 非法", [claim(status="pass")], False),
    ("重复编号", [claim(), claim()], False),
    ("id 格式非法", [claim(id="X1")], False),
    ("缺 text", [claim(text="")], False),
]


def manuscript_cases(tmpdir):
    """稿件扫描的 3 个用例：干净放行、命中禁用句拦截、引用块豁免。"""
    out = []
    d = Path(tmpdir) / "clean_ms"
    d.mkdir()
    (d / "body.md").write_text("正文没有任何禁用句，只有普通描述。\n", encoding="utf-8")
    out.append(("稿件干净", d, True))
    d2 = Path(tmpdir) / "dirty_ms"
    d2.mkdir()
    (d2 / "body.md").write_text("因此我们断言 rho 与实现无关。\n", encoding="utf-8")
    out.append(("稿件命中禁用表述", d2, False))
    d3 = Path(tmpdir) / "quote_ms"
    d3.mkdir()
    (d3 / "body.md").write_text("> 「rho 与实现无关」属于禁止表述\n", encoding="utf-8")
    out.append(("引用块内的禁用表述（豁免）", d3, True))
    return out


def main() -> int:
    bad = 0
    total = 0
    with tempfile.TemporaryDirectory() as td:
        for desc, claims, expect_pass in CASES:
            rc, out = run(claims, td)
            ok = (rc == 0) == expect_pass
            total += 1
            bad += 0 if ok else 1
            print("%s %-42s %s" % ("✅" if ok else "❌", desc,
                                   "放行" if rc == 0 else "拦"))
            if not ok:
                print("    " + out.strip().replace("\n", "\n    ")[:500])
        for desc, mdir, expect_pass in manuscript_cases(td):
            rc, out = run([claim()], td, manuscript=mdir)
            ok = (rc == 0) == expect_pass
            total += 1
            bad += 0 if ok else 1
            print("%s %-42s %s" % ("✅" if ok else "❌", desc,
                                   "放行" if rc == 0 else "拦"))
            if not ok:
                print("    " + out.strip().replace("\n", "\n    ")[:500])
    print()
    if bad:
        print("❌ %d 个用例不符预期" % bad)
        return 1
    print("✅ 全部 %d 个用例符合预期" % total)
    return 0


if __name__ == "__main__":
    sys.exit(main())
