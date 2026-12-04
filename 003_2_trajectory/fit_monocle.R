.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))

# 复用 003-1 的原始计数、尺寸因子、离散度和排序基因。
cds <- readRDS("003_trajectory/monocle_ddrtree.rds")
pData(cds)$patient <- factor(pData(cds)$patient)

# 使用 Monocle 2 官方残差模型回归患者效应，再重新拟合 DDRTree。
message("Patient-adjusted DDRTree: ", ncol(cds), " cells")
cds <- reduceDimension(cds, reduction_method="DDRTree",
  residualModelFormulaStr="~ patient", verbose=TRUE)
saveRDS(cds, "003_2_trajectory/monocle_ddrtree.rds", compress=FALSE)
message("DDRTree fit finished, Monocle ", packageVersion("monocle"))
