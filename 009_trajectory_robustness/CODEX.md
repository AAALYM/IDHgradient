# 本地 Codex 执行任务
在 C:\IDHgradient 工作目录读取本 README、METHODS、源记录本；先检查输入和环境，禁止改写 001–008。先运行 audit 和两位独立患者 smoke test，检查 R/Python/CAPITAL 版本及输出结构，修复实际兼容性问题并记录；真实数据不能访问时停止并说明，不编造结果。
先跑 pooled 未校正/校正和17个患者独立方案，逐个记录失败原因和根身份。运行 CAPITAL 独立患者全部配对，另对可导入 M3 图运行 CAPITAL；先用少量配对检查 DPT/DTW，选择有充分覆盖的代表性配对（预先按细胞数和技术指标选，非按结果好坏）运行，输出失败及 gap。输出 pairwise 矩阵与患者支持表，人工核对同源端点与中间路径，再实现 METHODS 中未自动化的路径匹配、负对照、根敏感性、患者级汇总和 LOSO reference alignment。不得将全局 rho 或 gap coverage 当最终验证。 
再做 cap/seed、深度配对和 CNV 子集敏感性；对每个患者同源路径输出原始效应、人数、不可评价理由，最后 CARE 独立验证并在预先冻结的模型上解盲 Grade。先提交第一轮报告，再按实际计算资源扩展；不得声称未执行阶段完成。
最终提交：中文报告、方法、参数与版本、样本级 QC 汇总、患者支持表、终末 identity 表、CAPITAL pairwise/gap/路径趋势图、LOSO/深度表、失败清单，附确切命令及日志摘要。不要提交大矩阵和原始临床数据；检查 git diff，提交 main 并报告 commit。