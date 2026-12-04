.libPaths(c("004-1_branch_proteomics/.R","003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
suppressPackageStartupMessages(library(tradeSeq))
# 读取校正树、新拟时序和分支标签。首轮沿用 004-1 的预设蛋白可映射面板。
out <- "004-2_branch_genes"
obs <- read.csv("003_2_trajectory/monocle_path_segments.csv", row.names=1)
time <- read.csv("003_2_trajectory/monocle_cells.csv", row.names=1)
qc <- read.csv("003_trajectory/cells.csv", row.names=1)
panel <- read.csv("004-1_branch_proteomics/branch_gene_panel.csv")
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
counts <- Biobase::exprs(cds)[panel$Genes,rownames(obs),drop=FALSE]

# 以唯一的 DDRTree 分岔顶点定位拟时序。使用映射到该顶点且在嵌入中最近的细胞。
graph <- minSpanningTree(cds)
fork <- which(igraph::degree(graph) > 2L)
stopifnot(length(fork) == 1L)
fork_cells <- rownames(obs)[obs$vertex == fork]
xy <- as.matrix(time[fork_cells, c("DDRTree1","DDRTree2")])
center <- reducedDimK(cds)[, fork]
fork_cell <- fork_cells[which.min(rowSums(sweep(xy, 2L, center)^2))]
fork_time <- time[fork_cell, "Pseudotime"]
rm(cds)
gc()

# 共享主干属于两条路径。专属分支只对应其自己的末端。
shared <- obs$TrajectoryPath == "Shared trunk"
w <- cbind(Leaf70=shared | obs$TrajectoryPath == "Leaf 70",
           Leaf102=shared | obs$TrajectoryPath == "Leaf 102") * 1
t <- matrix(time[rownames(obs),"Pseudotime"], nrow=nrow(obs), ncol=ncol(w),
            dimnames=list(rownames(obs), colnames(w)))
for (i in seq_len(ncol(w))) t[w[,i]==0,i] <- max(t[w[,i]>0,i])
patient <- factor(obs$patient)
U <- model.matrix(~patient)[,-1,drop=FALSE]
offset <- log(qc[rownames(obs),"total_counts"])
# 沿用 004-2 的节点、随机种子和并行设置，返回原生 mgcv 模型。
out <- file.path(out,"gam_trends")
dir.create(out,showWarnings=FALSE)
k_table <- read.csv("004-2_branch_genes/evaluateK_summary.csv")
k <- k_table$knots[which.min(k_table$mean_AIC)]
param <- BiocParallel::SnowParam(workers=4,type="SOCK",progressbar=FALSE)
set.seed(8)
models <- tradeSeq::fitGAM(counts,pseudotime=t,cellWeights=w,U=U,offset=offset,
  nknots=k,sce=FALSE,parallel=TRUE,BPPARAM=param,verbose=FALSE)
names(models) <- rownames(counts)
models <- models[vapply(models, function(m) inherits(m,"gam") && isTRUE(m$converged),logical(1))]
saveRDS(list(models=models,fork_time=fork_time),file.path(out,"models.rds"),compress=FALSE)
message("GAM fitting complete: ", length(models), " genes")