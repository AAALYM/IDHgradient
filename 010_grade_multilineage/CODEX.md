# 本地 Codex 执行任务书

从 C:\IDHgradient 拉取 grade-multilineage-mainline，阅读 README/METHODS。先用 prepare.py 核对所有谱系真实细胞数、患者数、Grade表及P1088排除；原始输入和001–009不修改。若源注释拼写不同，明确映射后保存记录。
使用009已验证的fit环境、R解释器，007 cNMF环境，优先 Tumor / Myeloid；其余谱系依规模执行。运行 trajectory.py 未校正和 --adjust 两版（Grade2富集定根仅描述），保留009及003-2参考结果，在报告中比较。执行 cnmf_lineage.py，先单谱系检查K扫描及全细胞投射；如果API兼容性有问题复用007已验证的函数并记录修改。不要为得到指定形状强行连接轨迹。
运行 grade_analysis.py 生成每谱系患者级程序、轨迹、pseudobulk、单蛋白及蛋白程序 Grade 结果；运行新增 route_analysis.py、enrichment.py、fgsea_grade.R、integrate.py；再补充尚未自动化的GAM、图形和外部PXD验证。008已有35份独立蛋白谱和额外18份发现/17份投射可复用；先完成独立蛋白路线，再匹配RNA。外部PXD数据如本地可用则复核，不可用则说明。
按优先级逐个运行，遇到小谱系或图不连通仅记录，不阻断其他谱系。全部输出中文报告：真实细胞数/患者数、程序及代表基因、Grade效应和p/FDR、蛋白对应证据、未完成项目；保留原始中间结果本地，提交汇总CSV和图（reports/），提交 grade-multilineage-mainline 并给出commit，不合并main。

使用 run_mainline.ps1 分段执行，README 有具体命令。各谱系失败单列，不阻断其他谱系，但应修复可修复的问题、核对输出再归档。保留009原结果；不必重新完成009的全部稳健性分析。将reports汇总及修复脚本仅提交本分支，不自动合并。
