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
write.csv(data.frame(cell=rownames(obs), patient=obs$patient, branch=obs$TrajectoryPath,
                     pseudotime=time[rownames(obs),"Pseudotime"], w),
          file.path(out,"branch_cell_inputs.csv"), row.names=FALSE)

# 复用 004-1 的工作进程数与随机种子。节点范围来自 tradeSeq 官方 evaluateK 示例。
param <- BiocParallel::SnowParam(workers=4,type="SOCK",progressbar=FALSE)
set.seed(8)
message("tradeSeq ", packageVersion("tradeSeq"), ": ",nrow(counts)," genes x ",ncol(counts)," cells")
# Official evaluateK example uses 100 genes and k=3:5.
aic_path <- file.path(out,"evaluateK_aic.csv")
if ("--reuse-aic" %in% commandArgs(trailingOnly=TRUE)) {
  aic <- read.csv(aic_path,row.names=1,check.names=FALSE)
} else {
  aic <- evaluateK(counts,k=3:5,nGenes=min(100,nrow(counts)),pseudotime=t,cellWeights=w,
    U=U,offset=offset,plot=FALSE,parallel=TRUE,BPPARAM=param,verbose=FALSE)
  write.csv(aic,aic_path)
}
valid <- aic[complete.cases(aic),,drop=FALSE]
if (!nrow(valid)) stop("No gene converged at all evaluated knots")
avg <- colMeans(valid)
k <- (3:5)[which.min(avg)]
write.csv(data.frame(knots=3:5,mean_AIC=avg,n_complete=nrow(valid)),
          file.path(out,"evaluateK_summary.csv"),row.names=FALSE)
message("Selected knots: ",k)
set.seed(8)
gam <- fitGAM(counts,pseudotime=t,cellWeights=w,U=U,offset=offset,nknots=k,
  parallel=TRUE,BPPARAM=param,verbose=FALSE)
message("Model fitted. Computing contrasts")
conv <- SummarizedExperiment::rowData(gam)$tradeSeq$converged
write.csv(data.frame(gene=rownames(gam),converged=conv),
          file.path(out,"tradeseq_convergence.csv"),row.names=FALSE)
gam <- gam[which(conv),]
# 从分岔代理之后的第一个节点开始，选两条分支均覆盖的相邻节点区间。
knots <- S4Vectors::metadata(gam)$tradeSeq$knots
lower <- which(knots >= fork_time)[1]
lineage_end <- vapply(seq_len(ncol(w)), function(i) max(t[w[,i]>0,i]), numeric(1))
stopifnot(!is.na(lower), lower < length(knots), knots[lower+1L] <= min(lineage_end))
early_window <- c(lower, lower + 1L)
write.csv(data.frame(fork_vertex=fork, proxy_cell=fork_cell, fork_pseudotime=fork_time,
                     lower_knot=lower, upper_knot=lower+1L,
                     window_start=knots[lower],window_end=knots[lower+1L]),
          file.path(out,"early_window.csv"), row.names=FALSE)
# 分开比较早期、末端与全程。每项检验单独做 BH 校正。
tests <- list(early=earlyDETest(gam,knots=early_window),
              end=diffEndTest(gam),pattern=patternTest(gam))
for (name in names(tests)) {
  z <- as.data.frame(tests[[name]])
  for (col in grep("^pvalue",names(z),value=TRUE)) z[[paste0(col,"_BH")]] <- p.adjust(z[[col]],"BH")
  z$gene <- rownames(z)
  write.csv(z,file.path(out,paste0("tradeseq_",name,".csv")),row.names=FALSE)
}
# 导出拟合曲线，供后续查看方向及作图。
sm <- predictSmooth(gam,gene=rownames(gam))
write.csv(sm,file.path(out,"tradeseq_smoothers.csv"),row.names=FALSE)
print(colnames(sm))
print(head(sm))
