# 009 · 跨算法与跨患者轨迹稳健性（含 CAPITAL）

实际运行的范围与结论见《实验报告》。`reports/smoke/` 保存两位患者的技术试跑汇总，完整本地结果位于 `results/`。
输入：002_single_cell/tumor_processed.h5ad，layers['counts']；003_trajectory/hvg.tsv（可选冻结面板）。旧阶段不覆盖。
主队列 17 患者、25944 候选；CNV-supported 10477 作为敏感性（不把 uncertain 当正常）。Grade 不参与建图、定根、匹配、参数挑选。

## 本地执行（从仓库根目录，Windows PowerShell 或 Linux shell）
先创建独立环境。拟合环境使用 `requirements-fit.txt`，用 AnnData 0.11 读取输入文件的新字符串编码。CAPITAL 1.1.2 单独用 Python 3.10 安装 `requirements-capital.txt`，保留上游声明的 Scanpy 1.9.1、Matplotlib 3.5.2 和 NetworkX 要求；Palantir 1.4.4 要求 Matplotlib ≥3.8。Monocle 3 使用本任务的独立 R 包库。Windows 可用 `run_windows.ps1` 选取对应解释器，便携 R 路径以本机实际安装为准。记录 `pip freeze` 和 R 的 `sessionInfo()`。
```powershell
& 009_trajectory_robustness/run_windows.ps1 --stage audit
& 009_trajectory_robustness/run_windows.ps1 --stage fit --scope individual --patients P698 P711 --tag smoke
& 009_trajectory_robustness/run_windows.ps1 --stage capital --pairs P698 P711 --dtw --tag smoke
& 009_trajectory_robustness/run_windows.ps1 --stage fit --scope pooled
& 009_trajectory_robustness/run_windows.ps1 --stage fit --scope pooled --adjust --tag adjusted
& 009_trajectory_robustness/run_windows.ps1 --stage fit --scope individual
& 009_trajectory_robustness/run_windows.ps1 --stage capital --all-pairs
python 009_trajectory_robustness/summarize.py
```
默认执行不带患者校正的 Monocle3、Palantir、CAPITAL native tree。若环境未安装 Rscript，先安装；失败会记录状态，绝不静默伪造结果。每个 run 自有目录，重新执行相同参数会拒绝覆盖；用 --tag 指定新名字。smoke 与正式 baseline 分开存储。--resume 仅跳过同参数已完成的 fit（算法子阶段报错仍需检查 status 并新 tag 重跑）。所有敏感性实验必须指定不同 --tag。
第二轮：使用 --adjust（仅 pooled/loso），--cap 500/1000/2000 --seed 1..10，--depth N（固定 UMI 无放回抽样，N 由 audit 决定），--depth N --no-thin（完全相同资格细胞对照），--cnv-only，--hvg frozen 或 local。--scope loso 对每名患者排除后独立拟合。--skip-r 或 --skip-palantir 只用于调试；不算完整复现。
CAPITAL 的 --tree m3 尝试直接接收 Monocle3 主图，只有单连通无环且所有节点有细胞时才运行，其他情况记录不适用；native 是主要分析，不将 Palantir 概率伪装为树。--tag 与 fit 一致。--all-pairs 默认所有独立患者间配对（最多136对）；--dtw 在初筛后对指定代表性配对运行，不应默认全量 DTW。

`--tree euclidean` 调用 CAPITAL 原生欧氏距离建树。先用独立标签运行 `--scope loso`，然后在独立患者结果的标签下执行 `--stage capital --all-pairs --loso-reference-tag <留一标签>`，以配对每位患者和排除该患者的参考轨迹。CARE 使用 `--stage fit --scope care --tag care` 从 006 作者标注矩阵逐标本读取，不并入发现队列。

两种 pooled 和全部个体拟合都记录状态后，运行 `run_phase1_summary.ps1` 生成患者间和同患者跨算法统计。后续使用 `run_sensitivity.ps1 -Section loso`、`depth`、`caps` 或 `care` 执行各自的实验分组。
详见 METHODS.md 与 CODEX.md。结果位于 results/<tag>/；不要上传 h5ad、MTX、逐核矩阵、患者敏感信息。提交汇总表、图、脚本、版本、错误与完整报告。
