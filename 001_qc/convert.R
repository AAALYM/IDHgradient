e <- new.env()
load("merged_seurat.Rdata/merged_seurat.Rdata", envir=e)
obj <- e$merged_seurat
rna <- attr(obj, "assays")[["RNA"]]
layers <- attr(rna, "layers")
out <- "001_qc"
# 按 Seurat Assay5 的 LogMap 为 counts 恢复细胞名和基因名。
layer_ids <- function(axis, layer) {
  map <- attr(rna, axis)
  { dn <- attr(map, "dimnames"); attr(map, "class") <- NULL; dn[[1]][map[, layer]] }
}
cells <- layer_ids("cells", "counts")
genes <- layer_ids("features", "counts")
writeLines(genes, file.path(out, "genes.txt"))
write.csv(attr(obj, "meta.data")[cells, , drop=FALSE],
          file.path(out, "obs.csv"), fileEncoding="UTF-8")

# 基因 × 细胞 CSC 转置为细胞 × 基因 CSR 时，稀疏数组可原样存储。
for (layer in c("counts", "data")) {
  mat <- layers[[layer]]
  if (!inherits(mat, "dgCMatrix") ||
      !identical(cells, layer_ids("cells", layer)) ||
      !identical(genes, layer_ids("features", layer))) stop("Unsupported layer layout")
  for (part in c("p", "i", "x")) {
    writeBin(attr(mat, part), file.path(out, paste0(layer, ".", part, ".bin")),
             endian="little")
  }
}
for (key in names(attr(obj, "reductions"))) {
  embedding <- attr(attr(obj, "reductions")[[key]], "cell.embeddings")
  write.csv(embedding[cells, , drop=FALSE], file.path(out, paste0(key, ".csv")))
}

