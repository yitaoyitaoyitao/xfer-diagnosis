#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""结论台账检查器（claims ledger gate）。

管什么
------
`freeze.py` 把「数字 ←→ 断言」钉住，`check_writing.py` 把「正文数字 ←→ [Fn]」钉住；
两者都不管**结论句本身有没有证据链、范围与失效条件**（AGENTS.md R4–R6）。
本脚本把能机检的那部分落成执行检查：

1. 每条结论（`claims.json`）必须带：
   - `evidence`：至少一个已存在于 `FREEZE.md` 的断言编号 `[Fn]`；
   - `scope`：适用范围的限定（不许为空 / 不许是 "all" / "所有" / "*" 这类泛化词）；
   - `falsifier`：可被什么推翻（不许为空 / 占位符）；
   - `status` ∈ {supported, limited, open, withdrawn}。
2. **机制句规则（R5 的机检近似）**：结论文本若含机制/必然类提示词
   （机制/因为/取决于/必然/总是/一律/无关/不受…影响；英文 mechanism/because/
   depends on/necessarily/always/never/unrelated/independent of/unaffected），
   其 `falsifier` 必须写出条件式失效写法（若/如果/除非/一旦/不成立/失效/推翻/证伪/
   unless/would fail/falsif/if/when）。
3. **禁用表述（AGENTS.md §3）**：结论台账与稿件正文中都不得出现列出的禁用句。
4. 编号唯一、格式合法（`C<n>`）；`evidence` 只接受显式 `Fn`（区间写法自行展开）。

它管不了什么（须人工）
----------------------
- `falsifier` 写得是否**真的**能推翻该结论（只查形式，不查语义）；
- 正文某句是否其实在说机制但换了个说法绕开词表；
- 结论与证据的推理是否成立（R4–R6 的语义部分）。

用法
----
    python code/governance/gate/check_claims.py
    python code/governance/gate/check_claims.py --claims claims.json --manuscript manuscript
退出码：0 全部通过；1 有问题；2 缺文件。
"""
import argparse
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]   # code/governance/gate/check_claims.py -> 仓库根
DEFAULT_CLAIMS = ROOT / "claims.json"
DEFAULT_MANUSCRIPT = ROOT / "manuscript"
FREEZE_MD = ROOT / "FREEZE.md"

REQUIRED = ("id", "text", "evidence", "scope", "falsifier", "status")
ALLOWED_STATUS = {"supported", "limited", "open", "withdrawn"}

# AGENTS.md §3 禁止表述清单（左列原句）。命中即失败。
FORBIDDEN = [
    "rho 与实现无关",
    "与实现无关",
    "符号翻转本身就是结论",
    "rho 全部过线",
    "全部过线",
    "6 个肿瘤队列",
    "rho 对耦合免疫",
    "稀释会扭曲组间差异",
    "rho 已基本失效",
    "基本失效",
]

# R5 机制/必然类提示词
MECHANISM_CUE = re.compile(
    r"机制|因为|取决于|必然|总是|一律|与.{0,10}无关|不受.{0,10}影响"
    r"|mechanism|because|depends?\s+on|necessarily|always|never"
    r"|unrelated|independent\s+of|unaffected",
    re.I,
)
# 失效条件写法（R5 要求「下一句写明在什么条件下失效」；台账里写在 falsifier 字段）
INVALIDATOR_CUE = re.compile(
    r"若|如果|除非|一旦|不成立|失效|推翻|证伪|否则|当.{0,30}(?:时|则)"
    r"|unless|would\s+fail|falsif|\bif\b|\bwhen\b|only\s+if",
    re.I,
)

GENERIC_SCOPE = {"", "*", "all", "any", "everywhere", "所有", "全部", "通用", "任意"}
PLACEHOLDER = re.compile(r"^(?:tbd|todo|待补|待定|待写|n/?a|\?+|…+|\.{3,}|⟨.*⟩)$", re.I)


def freeze_ids():
    """从 FREEZE.md 断言表解析已冻结的编号集合。"""
    if not FREEZE_MD.is_file():
        return None
    txt = FREEZE_MD.read_text(encoding="utf-8")
    ids = set(re.findall(r"\|\s*\*\*(F\d+)\*\*\s*\|", txt))
    return ids or None


def load_claims(path):
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if isinstance(data, dict):
        claims = data.get("claims")
    elif isinstance(data, list):
        claims = data
    else:
        claims = None
    return claims


def _is_empty(s):
    return not isinstance(s, str) or not s.strip()


def check_claim(c, ids):
    """返回该条结论的问题列表 [(field, reason)]。"""
    probs = []
    if not isinstance(c, dict):
        return [("(entry)", "不是 JSON 对象")]
    for k in REQUIRED:
        if k not in c:
            probs.append((k, "缺少字段"))
    if probs:
        return probs

    cid = c.get("id")
    if not isinstance(cid, str) or not re.fullmatch(r"C\d+", cid):
        probs.append(("id", f"须形如 C1、C2：{cid!r}"))

    text = c.get("text")
    if _is_empty(text):
        probs.append(("text", "结论文本为空"))

    # ---- evidence：至少一个已冻结编号
    ev = c.get("evidence")
    if not isinstance(ev, list) or not ev:
        probs.append(("evidence", "必须是非空的 [Fn] 列表"))
    else:
        for e in ev:
            if not isinstance(e, str) or not re.fullmatch(r"F\d+", e):
                probs.append(("evidence", f"编号格式非法（只接受显式 Fn，区间请展开）：{e!r}"))
            elif ids is not None and e not in ids:
                probs.append(("evidence", f"{e} 不在 FREEZE.md 断言表中"))

    # ---- scope：非空且不得泛化
    scope = c.get("scope")
    if _is_empty(scope):
        probs.append(("scope", "缺少适用范围"))
    elif scope.strip().lower() in GENERIC_SCOPE or PLACEHOLDER.match(scope.strip()):
        probs.append(("scope", f"范围写成泛化/占位符：{scope!r}"))

    # ---- falsifier：非空、非占位符；机制句必须带失效条件写法
    fal = c.get("falsifier")
    if _is_empty(fal):
        probs.append(("falsifier", "缺少可推翻条件"))
    elif PLACEHOLDER.match(fal.strip()):
        probs.append(("falsifier", f"占位符：{fal!r}"))
    elif isinstance(text, str) and MECHANISM_CUE.search(text):
        if not INVALIDATOR_CUE.search(fal):
            probs.append(("falsifier", "结论含机制/必然提示词，但 falsifier 未写条件式失效写法（若/除非/不成立…）"))

    # ---- status
    st = c.get("status")
    if st not in ALLOWED_STATUS:
        probs.append(("status", f"须为 {sorted(ALLOWED_STATUS)} 之一：{st!r}"))

    # ---- 禁用表述
    for field in ("text", "scope", "falsifier"):
        v = c.get(field)
        if isinstance(v, str):
            for bad in FORBIDDEN:
                if bad in v:
                    probs.append((field, f"出现禁用表述「{bad}」"))

    return probs


def check_ledger(claims, ids):
    """对整本台账逐条检查；返回 (problems, n_ok)。problems 每项 (id, field, reason)。"""
    probs = []
    if not claims:
        return [("(ledger)", "claims", "台账为空或缺少 claims 列表")], 0
    seen = {}
    ok = 0
    for i, c in enumerate(claims):
        cid = c.get("id") if isinstance(c, dict) else None
        tag = cid if isinstance(cid, str) and cid else f"#{i + 1}"
        if isinstance(cid, str) and cid:
            if cid in seen:
                probs.append((tag, "id", f"重复编号（首次出现在第 {seen[cid] + 1} 条）"))
            else:
                seen[cid] = i
        cp = check_claim(c, ids)
        if cp:
            for field, why in cp:
                probs.append((tag, field, why))
        else:
            ok += 1
    return probs, ok


def scan_manuscript(dirpath):
    """扫稿件中的禁用表述。返回 [(file, lineno, phrase, line)]。"""
    hits = []
    d = Path(dirpath)
    if not d.is_absolute():
        d = ROOT / d
    if not d.exists():
        return hits
    for p in sorted(d.glob("*.md")):
        for ln, line in enumerate(p.read_text(encoding="utf-8").splitlines(), 1):
            if line.lstrip().startswith(">"):      # 引用块是 AGENTS/评审记录的口径说明
                continue
            for bad in FORBIDDEN:
                if bad in line:
                    hits.append((p.name, ln, bad, line.strip()))
                    break
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--claims", default=str(DEFAULT_CLAIMS))
    ap.add_argument("--manuscript", default=str(DEFAULT_MANUSCRIPT))
    ap.add_argument("--no-manuscript", action="store_true", help="只查台账，不扫稿件")
    args = ap.parse_args()

    ids = freeze_ids()
    if ids is None:
        print("!! 缺 FREEZE.md 或其中没有断言，先跑 python code/governance/gate/freeze.py --audit")
        return 2
    cp = Path(args.claims)
    if not cp.is_file():
        print(f"!! 缺结论台账 {cp}")
        return 2
    try:
        claims = load_claims(cp)
    except Exception as e:                                    # noqa: BLE001
        print(f"!! 无法解析 {cp}: {type(e).__name__}: {e}")
        return 2

    probs, n_ok = check_ledger(claims, ids)
    total = len(claims) if isinstance(claims, list) else 0
    print(f"[claims] 台账 {cp.name}: {n_ok}/{total} 条通过；FREEZE 现有 {len(ids)} 条断言")

    if probs:
        print(f"❌ 台账问题 {len(probs)} 处：")
        for cid, field, why in probs:
            print(f"   {cid}.{field}: {why}")
    else:
        print("✅ 结论台账：证据编号、范围、失效条件、状态、禁用表述全部合规")

    hits = []
    if not args.no_manuscript:
        hits = scan_manuscript(args.manuscript)
        if hits:
            print(f"❌ 稿件禁用表述 {len(hits)} 处：")
            for fn, ln, bad, line in hits[:20]:
                print(f"   {fn}:L{ln} 「{bad}」 | {line[:110]}")
            if len(hits) > 20:
                print(f"   … 另 {len(hits) - 20} 处")
        else:
            print("✅ 稿件正文未出现 AGENTS.md §3 禁用表述")

    if probs or hits:
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
