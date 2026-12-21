# Submission upload guide（v47，2026-12-21）

> 目标期刊：**Genome Biology**，Research article。
> 本文件只列当前授权版本与投稿系统实际要上传的文件；历史版本（v8–v46）不作为投稿依据。
> 内容定稿已冻结：freeze `--audit` 600/600、`--verify` 0/0/0，claims 19/19，`gate.sh` 6/6。

## 1. 主稿件与投稿信

| 项目 | 文件 |
|---|---|
| 主稿件（投稿版，无审阅页眉、无内嵌图、连续行号） | `manuscript_review/Manuscript_submission_v47.docx` |
| 纯文本孪生（检索/核对用，不上传） | `manuscript_review/Manuscript_submission_v47.txt` |
| 投稿信（已清除 `[Fn]` 与内部自查段，可直接粘贴） | `manuscript/submission/07_cover_letter.md` |

**不要上传** `Manuscript_review_draft_v*.docx`、`review_draft_v*.html` 或 `manuscript/07_cover_letter.md`（后者含内部自查清单）。

投稿版依次包含：题名页 → 摘要 + 关键词 → 正文 §1–§6 → 参考文献（41 篇）→ Declarations → Figure legends（含七张图的 Alt text）。

投稿系统填写值：Abstract 238 词（不含节标签）/ 241（含节标签，上限 250）；Main text 6,020 词；Methods 5,913 词；Figures 7；Tables 4；References 41；Additional files 7。通讯作者 Xiutao Lu，ORCID `https://orcid.org/0009-0001-0235-6057`。

## 2. 图（Figure 1–7，单独上传）

优先上传 PDF 矢量版；PNG 为 300–320 dpi 预览，可按系统要求补传。均位于 `manuscript/submission/figures_upload/`：

| 上传名 | PDF | PNG |
|---|---|---|
| Figure 1 | `Figure_1.pdf` | `Figure_1.png` |
| Figure 2 | `Figure_2.pdf` | `Figure_2.png` |
| Figure 3 | `Figure_3.pdf` | `Figure_3.png` |
| Figure 4 | `Figure_4.pdf` | `Figure_4.png` |
| Figure 5 | `Figure_5.pdf` | `Figure_5.png` |
| Figure 6 | `Figure_6.pdf` | `Figure_6.png` |
| Figure 7 | `Figure_7.pdf` | `Figure_7.png` |

图注与 Alt text 已在主稿件 Figure legends 节；Figure 1 面板 b 标题为 “resolving power at the donor counts in use”。

## 3. 补充文件（Additional files 1–7，单独上传）

全部位于 `supplementary/`，由冻结产物只读拼装：

| 上传名 | 文件 | 内容 |
|---|---|---|
| Additional file 1 | `Additional_file_1.xlsx` | Tables S1–S6 |
| Additional file 2 | `Additional_file_2.pdf` | 规则定义与面板基因列表 |
| Additional file 3 | `Additional_file_3.csv` | 逐样本混合身份表（1,459 行） |
| Additional file 4 | `Additional_file_4.xlsx` | Table S7，第三界工作点 |
| Additional file 5 | `Additional_file_5.xlsx` | Table S8，队列纳入 |
| Additional file 6 | `Additional_file_6.xlsx` | Tables S9–S23（含参考标签构成与窄参考敏感性） |
| Additional file 7 | `Additional_file_7.pdf` | Fig. S1 及图注 |

逐表口径与来源见 `supplementary/README.md`；Methods 5.1 已引用 S1–S23。

## 4. 投稿前仍需作者本人完成的四类事项

1. **归档并回填占位（硬性阻断项，共 5 处 `⟨…⟩`）**
   - 将当前分析代码推到 GitHub `main`（当前本机工作区不是 Git 仓库，需在有仓库的机器/克隆上操作），记录完整 commit hash。
   - 在同一 Zenodo concept DOI `10.5281/zenodo.25238310` 下新建版本，取得新版本 DOI（操作步骤见 `manuscript_review/Zenodo_v1.1.0_release_steps.md` 的 §2–§4，元数据须更新为 v47 对应的断言数 600 与登记文件数 357）。
   - 回填位置：`manuscript/03_methods.md`（Methods 4.6 与 5，共 3 处）和 `manuscript/06_declarations.md`（资料可用性，2 处）；旧 DOI `10.5281/zenodo.25313950` 是 v1.1.0 的历史引用，**保留不改**。
   - 回填后重跑 `bash code/governance/build/release.sh v48` 与 `bash code/governance/gate/gate.sh`（须 6/6），以新生成的 `Manuscript_submission_v48.docx` 为最终上传件。
2. **元数据同步**：`CITATION.cff` 的 `doi` 与 `code/governance/build/build_review.py` 页眉 DOI 改为新版本 DOI；`README.md` 增加新版本行，保留 v1.1.0 历史行。
3. **费用与预印本决定**：确认 APC 支付路径（Genome Biology 为全开放获取；机构 Read & Publish 协议可能覆盖），以及是否先挂 bioRxiv（期刊支持预印本与 scoop protection）。
4. **版本唯一性**：关闭旧版预览锁，确保投稿系统只使用最终版本；不要混用 v46 / v47 的 docx。

完成 1–2 后须再次核对：投稿版 `[Fn]` = 0、`⟨…⟩` = 0，闸门 6/6。
