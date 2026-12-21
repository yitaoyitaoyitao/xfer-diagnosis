#!/usr/bin/env python
"""
写作期硬规则检查器：正文里的每个数字必须有 `[Fn]` 编号。

规则（2026-12-14 定，起因见 A_SUBMISSION_ASSESSMENT §「结论被推翻四次」）
------------------------------------------------------------------------
1. 正文（`manuscript/*.md` 或指定的 md）里出现的**统计数字**，必须同行带 `[F01]` 形式的编号，
   或紧邻上一行带编号的表格标题。
2. 编号必须存在于 `FREEZE.md` 的断言表（由 `freeze.py` 生成）。
3. 跑本检查前先跑 `freeze.py --verify`：数字变了就没意义了。

R2a 编号↔数值一致（2026-12-14 加，同日两次收紧）
--------------------------------------------------
只查「有编号」会放过「标错编号」。现在同时核对：正文 `[F02]` 邻近的数字必须是 0.582。
唯一的合法例外是**换算**：断言钉 log2FC、正文写倍数（F87–F90，2^lfc）。
例外登记在代码常量 `CONVERTED` 里，逐编号生效；未登记编号的倍数写法仍会被拦。

**归属规则（2026-12-14 收紧，取代旧的「120 字符内有任意编号」）**
数字之后必须**紧接**自己的编号，中间只允许标点/单位/空白（`GAP_CHARS`，≤12 字符）。
因此「0.270 …… 40 字 …… [F01]」与「0.468 and 0.270 [F41]」都会被拦。
旧规则的漏洞：未冻结的 0.270 借相邻 `[F01]` 过关（摘要实测漏过一次）。
代价：**一个编号只能管它前面那一个数字**。写「0.468 到 0.983 [F41]」会判 0.468 未标，
需写成「0.468 [F41] 到 0.983 [F46]」。这是有意为之——区间写法最容易让人只核首尾。

**仍拦不住的一种**：区间编号 `[F87–F92]` 是并集语义，组内任一值能解释邻近数字即通过。
若两个值凑巧接近，仍可能放过。正文尽量用单编号。

为什么要做成检查器而不是写在文档里
----------------------------------
「每次引用都记得核对」这种规则，在四次推翻里已经证明不成立——人脑不是可靠的绑定层。
本脚本把「数字←→断言编号」的关系变成可执行断言，漏标或多标都会退出码非零。

豁免（写在这里，避免每次都要讨论）
----------------------------------
- 年份、样本量 n、单元数、倍数符号 ×、圈号①②、基因名里的数字（COL1A1 / CD274 / 10x）
- p 值：p 值也要编号（它们是统计量），但若写成 `p<0.05` / `p=6.6e-10` 且该行已有编号则放过
- 以 `>` 开头的引用块：按正文同一规则处理
- 代码块、行内代码、URL：跳过

用法：
    python code/governance/gate/check_writing.py --dir manuscript
    python code/governance/gate/check_writing.py --dir paperA_xfer_diagnosis --glob "PAPER_*.md"
"""

import argparse
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]   # code/governance/gate/check_writing.py -> 仓库根
TOL_MATCH = 6e-3      # 编号↔数值比对容差（覆盖 3 位小数的四舍五入）
FREEZE_MD = ROOT / "FREEZE.md"


# ---------------------------------------------------------------- 换算声明
# 「正文写 A、断言钉 B」这类数字，检查器默认会判不符。已确认合法的只有一类：
#   断言钉的是 log2FC，正文写的是倍数 —— 合法换算 = 2^lfc。
# 2026-12-14 起因：F87–F90 断言指向源表 lfc（1.989），正文写 3.97×（= 2^1.989），
# 检查器如实报「不符」，但这是换算、不是错标。反过来，若把这条豁免开成
# 「任何倍数都放过」，就等于给「底数又用回 exp」这种错误开后门（上一版就是这么错的）。
# 所以：声明写在代码里（与 R3a 同理，不许写进 markdown），且只登记在册的编号；
# 未登记编号的倍数写法仍会被拦。
CONVERTED = {
    "base_field": "_lfc",        # 只对字段名以 _lfc 结尾的断言生效
    "base": 2.0,
    "symbol": "2^",
    "ids": {"F87", "F88", "F89", "F90", "F569", "F570"},   # 这些正文/摘要写倍数（3.97× …）
}

# 「统计数字」的判定：小数（至少 2 位）、或带正负号的小数、或形如 96.7% 的百分数
STAT = re.compile(r"""(?<![\w.])
    (?:
        [+-]?\d+\.\d{2,}          # 1.23 / -0.231 / 0.9348
      | [+-]?\d+\.\d+\s*%          # 96.7%
      | \d{1,3}(?:\.\d+)?\s*%      # 5% / 96.7%
      | [+-]?\d+\.\d+\s*×          # 0.73×
    )
    (?![\w])""", re.X)

# 明确豁免的模式（在这些上下文里出现的数字不算统计量）
# 阈值写法不算统计量：它们是检验水平/判据线，不是观测值。
# 覆盖 p<0.05、α=0.05，以及 rho≥0.85 / r>=0.8 / precision>0.9 这类指标阈值。
# 模拟参数（不是观测值）：β=…、k=…、res=…、n=… 等「参数名=数值」的写法。
# 它们描述"怎么设的"，不是"测到什么"，不应要求断言编号。
PARAM = re.compile(r"(?:β|beta|k|K|res|resolution|n|N|α|alpha|σ|sigma|φ|phi|θ|theta|margin)\s*=\s*[−\-]?\d+\.?\d*")
PVAL = re.compile(
    r"(?<![A-Za-z])(?:p|α|rho|r|P)\s*(?:>=|<=|>|<|=|≥|≤)\s*[−\-]?\d+\.?\d+"
    r"|\d+\.\d+\s*这条线"
    # 阈值作定语：「the 0.85 cut-off」「the 0.85 threshold」「0.85 这条线」
    # 它们描述判据，不是观测值，不应要求编号（与「rho≥0.85」同类，只是语序不同）。
    r"|(?:the\s+)?\d+\.\d+\s*(?:-|\s)?(?:cut-?off|threshold|这条线)")
# 置信水平标注（`95% CI`、`95% confidence interval`、`95% 置信区间`）是检验口径，不是观测统计量。
# 区间端点仍须编号或落在 CI 括号豁免内；这里只豁免「95%」这个水平词本身。
# 2026-12-18 加：图注（Fig. 4e、Fig. 5b）写「95% CI」时被当成未标统计量。
CILEVEL = re.compile(r"\d+(?:\.\d+)?\s*%\s*(?:CI\b|confidence interval|置信区间)")

# 2026-12-14 加：中文稿用的是**全角负号/减号**（U+2212 −、U+FF0D －、U+30FC ー）。
# 原 STAT 只认 ASCII 的 [+-]，于是「簇级门控 −0.43」被切成 0.43，
# 与断言的 −0.4286 对不上，报「编号↔数值不符」——错在检查器、不在稿子。
# 这里把三个 Unicode 负号预映射成 ASCII，位置全程不变（1 字符→1 字符），
# 映射后的文本同时供 STAT 与取值解析使用，避免两处口径不一。
UNI_MINUS = str.maketrans({"\u2212": "-", "\uff0d": "-", "\u30fc": "-"})


def norm_minus(t):
    return t.translate(UNI_MINUS)


EXEMPT_LINE = [
    re.compile(r"COL1A1|COL1A2|COL3A1|COL6A1|CD274|PDGFRA|SFRP4|CDH5|PECAM1|NKG7|CD68"),
    re.compile(r"\b10x\b|\b10×\b|10x\s*(?:3|5)"),
    re.compile(r"^\s*```"),                      # 代码块边界（下面还有状态机）
    re.compile(r"ex.?:|FREEZE|freeze\.py|manifest|md5"),
]

# 「数字 → 编号」之间允许出现的字符：标点、空白、常见单位/连接符。
# 软换行被 " ".join(blk) 变成空格，所以只需管空格。
# 不含字母、数字、中文实词——出现这些就说明中间隔了别的内容，编号不属于前面的数字。
GAP_CHARS = set(" \t\u3000\u00a0,.;:)]}）】」』、，。；：·*-–—×%≥≤><=/〔（）")
# 「至多 2 个纯字母词」原本是**全局计数**，导致 "60% of the true domain in fetal pancreas [F85]"
# 被判「未紧邻」——英文里数字与编号之间夹一个名词短语是常态，但「实词累计 2 个」这条线
# 与名词短语的长度无关，纯属数字巧合（3 个词的短语就不过）。
# 2026-12-14 改为**连续词块**：允许一串纯字母词，但总长 ≤ 40 字符，
# 且块内不得出现数字（出现数字即判「一标多值」，这是本规则真正要防的）。
MAX_WORDS_RUN = 40
MAX_GAP = 12          # 间隔超过 12 字符即使全是允许字符，也判「未紧邻」
MAX_RUN = MAX_GAP + MAX_WORDS_RUN   # 间隔 + 词串，唯一边界（见下方注释）

# 「4.21-fold [F84]」「3.97 倍 [F87]」这类**词形后缀**是数字的一部分，不是间隔内容。
# 不加这条会逼作者写成「4.21 [F84]-fold」这种反英语的句子。
# 只放行封闭列表里的量词，防止「0.270 in pancreas [F01]」借这个词表蒙混。
# 置信区间括号：`(95% CI 94.0-98.2%)` / `(95% CI 94.0–98.2%)` 里的数字是一个整体，
# 后接一组编号即可，不要求逐个数标号（否则每篇摘要都要写成「96.7% [F26], 94.0% [F27]-98.2% [F28]」）。
CI_BLOCK = re.compile(r"[(（][^()（）]{0,30}?CI[^()（）]{0,40}?[)）]")

# DOI（`10.1093/bib/bbag496`）不是统计量，不该要求断言编号。
DOI = re.compile(r"10\.\d{4,9}/[-._;()/:A-Za-z0-9]+")
# 软件版本号（`Python 3.10.22`、`scanpy 1.10.4`）是环境标识，不是观测统计量。
# 只认三段式 x.y.z（正文统计值不会写成三段），避免放过 0.60 这类阈值/观测值。
VERSION = re.compile(r"\b\d+\.\d+\.\d+\b")

# 词形后缀：`4.21-fold` / `3.97 倍` / `96.7%` 里的后缀属于数字本身，不是间隔内容。
# 只放行封闭列表里的量词，防止「0.270 in pancreas」借这个词表蒙混。
NUM_SUFFIX = re.compile(r"^[\s\-–]*(?:-?fold|倍|times|x\b|%|‰)", re.I)


# 两者都要认：读 FREEZE.md 用 BOLD，扫正文用 TAG。
BOLD = re.compile(r"\*\*F(\d{2,3})\*\*")
# 支持单编号 [F01] 与区间编号 [F26–F28]（正文常把一族数字共用一个区间编号）
TAG = re.compile(r"\[(F\d{2,3})(?:[–\-]F(\d{2,3}))?\]")
POS_ALL = re.compile(r"\[F\d{2,3}(?:[–\-]F\d{2,3})?\]")


def expand_tag(tag: str):
    """'[F26–F28]' → ['F26','F27','F28']；'[F01]' → ['F01']"""
    g = TAG.findall(tag)
    if not g:
        return []
    lo, hi = g[0]
    # 注意：捕获组 (F\d{2,3}) 与 (\d{2,3}) 不对称 —— lo 带 "F"，hi 不带。
    # 曾因此写成 int(hi[1:])，把 "90" 切成 "0"，range(89, 1) 得空集，
    # 区间编号被静默判成「无编号」。
    if hi:
        start, end = int(lo[1:]), int(hi)
        if end < start:          # 容错：写反了也按升序展开
            start, end = end, start
        return [f"F{n:02d}" for n in range(start, end + 1)]
    return [lo]
# 必须带捕获组：findall 返回的才是 "F01" 而不是 "[F01]"
TAGLINE = re.compile(r"\[(F\d{2,3})\]")

# R5（AGENTS.md §2）：机制句必须跟一句失效条件。
# 机器只能查「有没有限定语」，查不出「限定得对不对」——后者靠人工复核。
MECH = re.compile(r"机制|取决于|必然|总是|一律|普遍成立|证明了|"
                  r"与[^，。；]{0,10}无关|不受[^，。；]{0,10}影响")
LIMIT_WORDS = re.compile(r"若|如果|失效|推翻|证伪|仅在|在此样本量|不适用|"
                         r"可被|反例|边界|限定|当[^。]{0,16}时|n\s*≤|n\s*=")


def freeze_ids():
    """返回 (ids, values, fields)。values 是 {F02: 0.582}，fields 是 {F87: 'comp_true_lfc'}。"""
    if not FREEZE_MD.exists():
        return None, {}, {}
    txt = FREEZE_MD.read_text(encoding="utf-8")
    ids = {f"F{m}" for m in BOLD.findall(txt)}
    # 解析断言表行：| **F02** | 0.582 | `file`<br>... · `field` | ...
    values, fields = {}, {}
    for line in txt.split("\n"):
        m = re.match(r"\|\s*\*\*(F\d{2,3})\*\*\s*\|\s*([-−]?\d+\.?\d*)\s*\|", line)
        if m:
            try:
                values[m.group(1)] = float(m.group(2).replace("−", "-"))
                ids.add(m.group(1))
            except ValueError:
                pass
            fm = re.search(r"·\s*`([A-Za-z_][\w]*)`", line)
            if fm:
                fields[m.group(1)] = fm.group(1)
    return ids, values, fields


def scan_file(p: Path, ids: set, values: dict = None, fields: dict = None):
    """按**段落**判定编号归属。

    为什么不是逐行：正文在编辑器里会软换行，同一句话会被切成多行，
    要求「编号必须与数字同一行」会逼作者为了过检查而破坏断行。
    段落（连续的非空、非标题、非表格行）才是语义单位。
    """
    problems = []
    # 统一换行：Windows 下是 CRLF，用 split("\n") 会在每行尾留 "\r"，
    # 导致 "]。\r" 这类组合让正则与位置判断错位（实测踩过）。
    raw = p.read_bytes().decode("utf-8-sig").replace("\r\n", "\n").replace("\r", "\n")
    lines = raw.split("\n")

    # 1) 切段：代码块整块跳过；表格单独成段
    blocks = []          # (start_line_no, [lines])
    cur, cur_start = [], None
    in_code = False
    # 稿件的**元信息区**不参与正文判定：从 `## 写作自检` 起（含变更记录、未解决清单）
    # 到文件结尾都不投给审稿人。这些段落里会出现"旧值→新值"的对照数字（如 v1 的 7.31），
    # 按正文规则要求编号既无意义、也会掩盖真正的正文问题。
    cutoff = None
    for i, line in enumerate(lines, 1):
        if line.strip().startswith("## 写作自检"):
            cutoff = i
            break
    for i, line in enumerate(lines, 1):
        t = line.strip()
        if t.startswith("```"):
            in_code = not in_code
            if cur:
                blocks.append((cur_start, cur))
                cur, cur_start = [], None
            continue
        if in_code:
            continue
        if not t:
            if cur:
                blocks.append((cur_start, cur))
                cur, cur_start = [], None
            continue
        # 有序列表每一项单独成段：否则「1. xxx」会把上一段和自己并起来，
        # 导致上一段的编号被误算到本段（实测报出「整段缺编号」的假错）。
        if re.match(r"^\s*\d+\.\s", line):
            if cur:
                blocks.append((cur_start, cur))
            cur, cur_start = [line], i
            continue
        # 列表项的缩进续行（"   xxx"）并入当前列表项
        if cur and re.match(r"^\s{2,}\S", line) and re.match(r"^\s*\d+\.\s", cur[0]):
            cur.append(line)
            continue
        if cur_start is None:
            cur_start = i
        cur.append(line)
    if cur:
        blocks.append((cur_start, cur))

    for start, blk in blocks:
        if cutoff is not None and start >= cutoff:
            continue
        # 标题行、自检清单、元信息不算正文
        head = blk[0].strip()
        if head.startswith("#") or head.startswith("- ["):
            continue
        if head.startswith("> 目标期刊") or head.startswith("> 结构") or head.startswith("> 当前词数"):
            continue
        text = " ".join(blk)
        # 统一走 expand_tag：此前这里有一份**内联的拷贝**，修了 expand_tag 却没修它，
        # 导致区间编号在这里仍被算成空集（`int(hi[1:])` 把 "92" 切成 "2"）。
        # 教训：重复逻辑必须收拢成一个函数，否则「修一处、漏一处」是必然的。
        tags = set()
        for m_tag in POS_ALL.finditer(text):
            tags.update(expand_tag(m_tag.group(0)))
        text = norm_minus(text)
        scan = VERSION.sub(" ", DOI.sub(" ", PVAL.sub(" ", CILEVEL.sub(" ", PARAM.sub(" ", text)))))
        nums = [m.group(0).strip() for m in STAT.finditer(scan)]
        if not nums:
            continue
        if not tags:
            problems.append((start, "整段缺编号", head[:110], nums[:4]))
            continue
        # tags 里已经是 "F02" 形式（含区间展开），不要再加前缀
        bad = sorted(m for m in tags if m not in ids)
        if bad:
            problems.append((start, f"编号不在 FREEZE.md：{','.join(bad)}", head[:110], nums[:4]))
        # 注：旧版这里还有「覆盖比例」（编号数 ≥ 数字数的一半）一条。
        # 紧邻规则上线后它已完全被覆盖（每个数字都要独立的紧邻编号 ⇒ 覆盖必然充分），
        # 留着只会多一处可能失效的近似判据，故删除。
        # 归属检查：每个数字必须有**属于自己**的编号，编号要紧跟在数字后。
        # 2026-12-14 收紧（原为「120 字符内有任意编号」）：旧规则会放过
        #   「precision 0.270 ……（40 字）…… [F01]」这种借邻居过关的情况，
        #   摘要里未冻结的 0.270 就是这么漏过去的。
        # 现在：数字与编号之间只允许 标点/单位/乘号/空白（含软换行），
        # 中间只要出现别的数字或实词，就判「未紧邻」。
        # 这一步取代了旧的「覆盖比例」与「距离」两条——它们都是紧邻规则的松弛近似。
        POS = re.compile(r"\[F\d{2,3}(?:[–\-]F\d{2,3})?\]")
        pos_tags = [m.start() for m in POS.finditer(scan)]
        # 2026-12-14 加：紧邻规则必须在**同一份掩蔽文本**上走。
        # 掩蔽（PVAL/PARAM/DOI）会把「60% of the true domain in fetal pancreas [F85]」整段吃掉——
        # PVAL 的 `\d+\.\d+\s*这条线` 与 `\d+\.\d+\s*cut-?off` 分支是**开放结尾**，
        # `0.85 cut-off has no resolution ... 60% of the true domain in fetal pancreas [F85]`
        # 被连吞成一段，之后所有偏移都错位：数字仍能匹配，但它后面的编号已不在，
        # 于是报「编号未紧邻」。数值一致性检查（第 2 层）本来就另算一份 scan_txt，
        # 这里直接复用同一份，既消掉错位、也避免两处口径不一。
        scan_gap = scan
        if not pos_tags:
            problems.append((start, "整段缺编号", head[:110], nums[:4]))
            continue
        # 归属规则（三级，2026-12-14 定稿）：
        #   ① 数字 + 词形后缀（-fold/倍/%）；
        #   ② 之后只允许标点/空白；
        #   ③ 或者允许**至多 2 个纯字母词**（如 "over-call in"）——英文里数字与编号之间
        #      常夹一个名词短语，纯紧邻会逼出 "4.21 [F84]-fold over-call" 这种反英语写法。
        #   只要中间出现**另一个数字**就立即判违规——这正是要防的「一标多值」。
        # 为此，先按编号把段落切开，每个编号只服务它前面那一段里的数字。
        loose = []
        # CI 括号内整体豁免：先记录这些区间，里面的数字不逐个要求编号
        ci_spans = [(x.start(), x.end()) for x in CI_BLOCK.finditer(scan_gap)]
        for m in STAT.finditer(scan_gap):
            if any(a <= m.start() < b for a, b in ci_spans):
                continue
            n_end = m.end()
            sfx = NUM_SUFFIX.match(scan_gap[n_end:n_end + 10])
            if sfx:
                n_end += sfx.end()
            rest = scan_gap[n_end:]
            # 从数字后往后找：跳过空白标点 + 至多 2 个纯字母词，看是否很快遇到编号
            ok = False
            j = 0
            words = 0
            while j < len(rest) and j <= MAX_RUN:
                # 循环边界只能用「词串长度」这一个尺度。
                # 原来用 `MAX_GAP + 24`（36）＝纯标点间隔的上限，可词串本身允许到 40，
                # 于是「60% of the true domain in fetal pancreas [F85]」在 j=37 被**循环边界**
                # 提前截断，报「编号未紧邻」——规则允许、边界不允许，自相矛盾。
                # 现统一为 MAX_RUN = MAX_GAP + MAX_WORDS_RUN（间隔 + 词串）。
                c = rest[j]
                if c in GAP_CHARS:
                    j += 1
                    continue
                if re.match(r"\[F\d{2,3}", rest[j:j + 6]):
                    ok = True
                    break
                # 纯字母词（不含数字）：允许一串，但累计长度 ≤ MAX_WORDS_RUN
                wm = re.match(r"[A-Za-z][A-Za-z\-]*", rest[j:])
                if wm and words + wm.end() <= MAX_WORDS_RUN:
                    words += wm.end()
                    j += wm.end()
                    continue
                break                      # 遇到数字/其他符号/词串过长 → 判违规
            if not ok:
                loose.append(m.group(0).strip())
        if loose:
            problems.append((start,
                             f"编号未紧邻数字（{len(loose)} 处）：{','.join(loose[:3])}",
                             head[:110], loose[:3]))

    # 2) 编号↔数值一致性：正文里 `[F02]` 邻近的数字必须是 0.582。
    #    这一层抓「标错编号」——上一版只查「有没有编号」，把 0.582 标成 [F01] 也放行。
    if values:
        for start, blk in blocks:
            if cutoff is not None and start >= cutoff:
                continue
            text = " ".join(blk)
            head = blk[0].strip()
            if head.startswith("#") or head.startswith("- ["):
                continue
            scan_txt = VERSION.sub(" ", DOI.sub(" ", PVAL.sub(" ", CILEVEL.sub(" ", PARAM.sub(" ", norm_minus(text))))))
            ci2 = [(x.start(), x.end()) for x in CI_BLOCK.finditer(scan_txt)]
            tag_spans = [(x.start(), x.end()) for x in POS_ALL.finditer(scan_txt)]
            for m in POS_ALL.finditer(scan_txt):
                tag_ids = expand_tag(m.group(0))
                want = [values[t] for t in tag_ids if t in values]
                if not want:
                    continue

                # ① 常规情形：取「本编号之前、且中间无其它编号」的最近数字。
                #    原为 ±60 字符窗口，会把邻编号的数字算进来（[F86] 旁边是 F85 的 0.603）。
                lo = max([e for _, e in tag_spans if e <= m.start()] or [0])
                owns = [x for x in STAT.finditer(scan_txt, lo, m.start())
                        if not any(a <= x.start() < b for a, b in ci2)]
                if owns:
                    near, accept = [owns[-1].group(0).strip()], want
                else:
                    # ② CI 组尾标：`96.7% [F26] of runs (95% CI 94.0-98.2%) [F27] [F28]`
                    #    其中 F28 前面没有自己的数字。这类编号与它前面那串编号**同属一个 CI 三元组**，
                    #    故接受该串所有编号的值。串从「最近一个 CI 括号」往前回溯到段落开头。
                    prev_ci = [b for a, b in ci2 if b <= m.start()]
                    if not prev_ci:
                        continue
                    grp_ids = []
                    for g in POS_ALL.finditer(scan_txt, 0, m.start() + 1):
                        grp_ids.extend(expand_tag(g.group(0)))
                    near = [x.group(0).strip() for x in
                            STAT.finditer(scan_txt, prev_ci[-1] - 40, prev_ci[-1])]
                    accept = [values[t] for t in dict.fromkeys(grp_ids) if t in values] or want
                if not near:
                    continue

                # 换算：若该编号声明在 CONVERTED 里且其断言字段是 log2FC，
                # 正文写倍数时接受 2^want。**按编号逐个**加，不整组加——
                # 否则 [F87–F92] 里只要有一个换算编号，整组的 2^w 都会进来
                # （实测：[F87–F92] 混着 lfc 断言 F91/F92，2^1.534=2.90 恰好等于
                #  正文比值 2.54 的邻域，把真错放过了）。未登记编号仍按 lfc 原值比对。
                accept_c = list(accept)
                if fields:
                    for t in tag_ids:
                        fld = fields.get(t, "")
                        if t in CONVERTED["ids"] and fld.endswith(CONVERTED["base_field"]):
                            accept_c.append(CONVERTED["base"] ** values[t])

                # 只要邻近数字能被该组某个编号解释，就算一致
                def to_num(txt):
                    """'96.7%' → 0.967；'0.73×' → 0.73；'-0.231' → -0.231"""
                    t = txt.replace("−", "-").strip()
                    pct = t.endswith("%")
                    t = t.rstrip("%×").strip()
                    v = float(t)
                    return v / 100.0 if pct else v
                # 2026-12-14 加：比对前先按**正文写法**取整。
                # 起因：摘要写「−1.59 [F105] … −0.15 [F106]」被判不符——
                # 断言存 -1.5881，而 -0.1451 在正文只能写成 -0.15（两位小数），
                # |−0.1451 − (−0.15)| = 0.0049 ≤ TOL_MATCH(6e-3) 却因符号/舍入累积到
                # 0.005～0.006 时擦边失败；两位小数的舍入上限是 0.005，旧容差只多给 0.001。
                # 现按正文与断言两侧各自的显示精度取整后再比：正文两位就舍到两位，
                # 断言四位就舍到四位，再按「较小精度」统一——等价于「显示值相同即视为一致」。
                def _round_like(v, nd):
                    return round(v, nd)

                def _ok_one(n, w):
                    if abs(to_num(n) - w) <= TOL_MATCH:
                        return True
                    txt = n.replace("−", "-").strip().rstrip("%×").strip()
                    nd = len(txt.split(".")[1]) if "." in txt else 0
                    nv = to_num(n)
                    return abs(_round_like(nv, nd) - _round_like(w, nd)) <= 1e-9

                ok = any(_ok_one(n, w) for n in near for w in accept_c)
                if not ok:
                    problems.append((start,
                                     f"编号↔数值不符：{m.group(0)} 期望 {accept}，邻近实为 {near[:3]}",
                                     head[:110], near[:3]))

    # 3) R5：机制句必须跟一句失效条件（在段落内判断）
    for start, blk in blocks:
        if cutoff is not None and start >= cutoff:
            continue
        text = " ".join(blk).strip()
        if not text or text.startswith("#") or text.startswith("- ["):
            continue
        for sent in re.split(r"(?<=[。.!？?])", text):
            if not MECH.search(sent):
                continue
            # 本句或下一句含限定语
            idx = text.find(sent)
            window = text[idx: idx + len(sent) + 160]
            if not LIMIT_WORDS.search(window):
                problems.append((start, "机制句缺失效条件（R5）", sent.strip()[:110], []))

    problems.sort(key=lambda x: x[0])
    return problems


def check_rules_consistency():
    """检查 AGENTS.md 与代码事实是否一致（R3b 分段）。

    规则文件最容易的失效方式不是被违反，而是**与实际代码脱节**：
    文档里写「F70–F79 是跨单元相关」，代码里却把新断言放进了 F60 段。
    这里把两边的编号分段对一遍，不一致就报出来。
    """
    import importlib.util
    agents = ROOT.parent / "AGENTS.md"
    fz = ROOT / "code" / "governance" / "gate" / "freeze.py"
    if not agents.exists() or not fz.exists():
        return [("AGENTS.md", "无法检查：文件缺失")]
    spec = importlib.util.spec_from_file_location("fz", fz)
    try:
        m = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(m)
    except Exception as e:                                   # noqa: BLE001
        return [("AGENTS.md", f"无法导入 freeze.py：{type(e).__name__}")]
    probs = []
    txt = agents.read_text(encoding="utf-8")
    for lo, hi, label, _ in m.BANDS:
        if f"`{lo}–{hi}`" not in txt and f"{lo}–{hi}" not in txt:
            probs.append((f"{lo}–{hi}", f"AGENTS.md R3b 未列出该分段（{label}）"))
    # 反向：只检查 **R3b 分段表内**的 Fxx–Fyy，不看示例代码块与正文里出现的区间编号
    # （R2a 的示例 `[F26–F28]` 是用法演示，不是分段声明）
    import re as _re
    band_section = ""
    mm = _re.search(r"### R3b.*?(?=\n### )", txt, _re.S)
    if mm:
        band_section = mm.group(0)
    for lo, hi in _re.findall(r"F(\d{2})–F(\d{2})", band_section):
        if not any(b[0] == f"F{lo}" and b[1] == f"F{hi}" for b in m.BANDS):
            probs.append((f"F{lo}–F{hi}", "R3b 分段表写了但 freeze.py BANDS 里没有"))
    return probs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default="manuscript")
    ap.add_argument("--glob", default="*.md")
    ap.add_argument("--rules", action="store_true", help="只检查 AGENTS.md 与代码一致性")
    args = ap.parse_args()

    if args.rules:
        rule_probs = check_rules_consistency()
        if rule_probs:
            print("❌ 规则文件与代码不一致：")
            for a, b in rule_probs:
                print(f"   {a}: {b}")
            return 1
        print("✅ AGENTS.md 分段与 freeze.py BANDS 一致")
        return 0

    ids, values, fields = freeze_ids()
    if ids is None:
        print("!! 缺 FREEZE.md，先跑 python code/governance/gate/freeze.py --audit")
        return 2

    d = Path(args.dir)
    if not d.is_absolute():
        d = ROOT / d
    files = sorted(d.glob(args.glob)) if d.exists() else []
    if not files:
        print(f"[check] {d} 下没有 {args.glob} —— 正文尚未开始，视为通过")
        print(f"[check] FREEZE.md 现有 {len(ids)} 条断言可用")
        return 0

    total = 0
    for p in files:
        probs = scan_file(p, ids, values, fields)
        if probs:
            print(f"\n❌ {p.name}：{len(probs)} 处")
            for ln, why, txt, nums in probs[:15]:
                print(f"   L{ln}: {why} | 数字 {nums} | {txt}")
            if len(probs) > 15:
                print(f"   … 另 {len(probs) - 15} 处")
            total += len(probs)
        else:
            print(f"✅ {p.name}")
    print(f"\n[check] {'❌ 共 %d 处待修' % total if total else '✅ 全部数字都有编号'}")
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
