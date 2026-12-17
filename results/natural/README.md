# natural/ · 自然实验的逐样本表（上游副本）

这两张表是 **week3 上游产物的逐字节副本**，不是本子项目重新计算的产物。放在这里只为一件事：
让 `paperA_xfer_diagnosis/` 在没有 week3 目录的情况下也能自证每个数字的来源。

| 文件 | 上游来源 | 校验 | 行 × 列 |
|---|---|---|---|
| `176078_per_sample_precision.csv` | `week3/results_176078/results_cross/annotation_check.csv` | md5 `445e4b7dded0c64a6247c5fd3e042115`（与上游一致） | 26 × 5 |
| `198732_per_sample_metrics.csv` | `week3/results_198732/per_sample_metrics.csv` | md5 `fbe4588bf3a006898cf79e36174bd961`（与上游一致） | 26 × 30 |

## 谁在读它

- **A-3 / A-4（`30_dilution_sim.py`、`31_coupling_sim.py`）不读本地副本**：它们跑在远端，直接读
  `/home/xiutao/E/sfrp4_gse176078/results_cross/annotation_check.csv` 与
  `/home/xiutao/E/sfrp4_normal198732/results_per_sample_metrics.csv`。
- **A2（`32_figA2.py`）也不读这里**：它读的是经 `30_dilution_sim.py` 加工后的
  `results/dilution/sim_input_all26.csv`（含 `tp`、`ratio`、TP 口径 `precision`）。
- 本目录供**人工核对与投稿附材**使用：审稿人要逐样本值时，给的是这两张表。

## 口径提醒（2026-12-13）

- 176078 的 `n_author_caf` 是**真阳**（作者 CAF ∩ 门控），不是作者 CAF 总数；作者总数见
  `week3/results_176078/results_author/per_sample_metrics.csv` 的 `n_caf`。
- 176078 的 `n_my_fib` 是门控判出数（called）；`n_author_caf / n_my_fib` 才是实测 precision。
- `annotation_check.csv` 里的 `frac_author_fibro` 等于 **TP / called**，不是 a / called，也不是细胞占比。
- 198732 的 `fib_rule_precision` / `fib_rule_recall` 已是实测口径，可直接用。
