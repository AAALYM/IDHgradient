suppressPackageStartupMessages(library(monocle))
out <- "003_trajectory"
read_array <- function(name, type, size) {
  file <- file.path(out, paste0("counts.", name, ".bin"))
  readBin(file, what=type, n=file.size(file)/size, size=size, endian="little")
}
obs <- read.csv(file.path(out, "cells.csv"), row.names=1, check.names=FALSE)
genes <- readLines(file.path(out, "genes.tsv"))
hvg <- readLines(file.path(out, "hvg.tsv"))
# Python 的细胞 × 基因 CSR 与 R 的基因 × 细胞 CSC 复用同一稀疏数组。
mat <- Matrix::sparseMatrix(i=read_array("i", integer(), 4),
  p=read_array("p", integer(), 4), x=read_array("x", double(), 8),
  dims=c(length(genes), nrow(obs)), dimnames=list(genes, rownames(obs)), index1=FALSE)
feature_data <- data.frame(gene_short_name=genes, row.names=genes)
cds <- newCellDataSet(mat, phenoData=new("AnnotatedDataFrame", data=obs),
  featureData=new("AnnotatedDataFrame", data=feature_data), expressionFamily=negbinomial.size())
rm(mat)
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)
cds <- setOrderingFilter(cds, hvg)
message("DDRTree: starting on ", ncol(cds), " cells")
cds <- reduceDimension(cds, reduction_method="DDRTree", verbose=TRUE)
saveRDS(cds, file.path(out,"monocle_ddrtree.rds"), compress=FALSE)
message("DDRTree fit finished, Monocle ", packageVersion("monocle"))
