# 009 · 跨算法与跨患者轨迹稳健性（含 CAPITAL）

状态：执行方案及可运行入口已提交；尚未在本地真实矩阵运行。不得将本目录视为新结果。
输入：002_single_cell/tumor_processed.h5ad，layers['counts']；003_trajectory/hvg.tsv（可选冻结面板）。旧阶段不覆盖。
主队列 17 患者、25944 候选；CNV-supported 10477 作为敏感性（不把 uncertain 当正常）。Grade 不参与建图、定根、匹配、参数挑选。

## 本地执行（从仓库根目录，Windows PowerShell 或 Linux shell）
先创建隔离 Python 环境（推荐 Python 3.10），安装 requirements.txt；Monocle3 单独 R 环境安装 monocle3、Matrix、igraph、ggplot2。CAPITAL 兼容性先用两患者 smoke test；若版本冲突另建环境，不修改既有环境。保存 pip freeze 和 R sessionInfo。
```powershell
python -m pip install -r 009_trajectory_robustness/requirements.txt
python 009_trajectory_robustness/run.py --stage audit
python 009_trajectory_robustness/run.py --stage fit --scope individual --patients P698 P711 --tag smoke
python 009_trajectory_robustness/run.py --stage capital --pairs P698 P711 --dtw --tag smoke
python 009_trajectory_robustness/run.py --stage fit --scope pooled
python 009_trajectory_robustness/run.py --stage fit --scope individual
python 009_trajectory_robustness/run.py --stage capital --all-pairs
python 009_trajectory_robustness/summarize.py
```
默认执行不带患者校正的 Monocle3、Palantir、CAPITAL native tree。若环境未安装 Rscript，先安装；失败会记录状态，绝不静默伪造结果。每个 run 自有目录，重新执行相同参数会拒绝覆盖；用 --tag 指定新名字。smoke 与正式 baseline 分开存储。--resume 仅跳过同参数已完成的 fit（算法子阶段报错仍需检查 status 并新 tag 重跑）。所有敏感性实验必须指定不同 --tag。
第二轮：使用 --adjust（仅 pooled/loso），--cap 500/1000/2000 --seed 1..10，--depth N（固定 UMI 无放回抽样，N 由 audit 决定），--depth N --no-thin（完全相同资格细胞对照），--cnv-only，--hvg frozen 或 local。--scope loso 对每名患者排除后独立拟合。--skip-r 或 --skip-palantir 只用于调试；不算完整复现。
CAPITAL 的 --tree m3 尝试直接接收 Monocle3 主图，只有单连通无环且所有节点有细胞时才运行，其他情况记录不适用；native 是主要分析，不将 Palantir 概率伪装为树。--tag 与 fit 一致。--all-pairs 默认所有独立患者间配对（最多136对）；--dtw 在初筛后对指定代表性配对运行，不应默认全量 DTW。
详见 METHODS.md 与 CODEX.md。结果位于 results/<tag>/；不要上传 h5ad、MTX、逐核矩阵、患者敏感信息。提交汇总表、图、脚本、版本、错误与完整报告。