suppressPackageStartupMessages({
  library(monocle3)
  library(Matrix)
  library(igraph)
  library(ggplot2)
})
args <- commandArgs(trailingOnly=TRUE)
out <- args[1]; root <- args[2]; adjust <- args[3]=="TRUE"
seed <- as.integer(args[4]); set.seed(seed)
meta <- read.csv(file.path(out,"cells.csv"),row.names=1,check.names=FALSE)
genes <- readLines(file.path(out,"genes.tsv"))
hvg <- readLines(file.path(out,"hvg.tsv"))
# Reconstruct the exact transposed counts in Matrix's compressed-column format.
# Accept Matrix Market for runs already initialized with the older transfer.
pointer_file <- file.path(out, "counts.p.bin")
if (file.exists(pointer_file)) {
  pointer <- readBin(pointer_file, "integer", n=nrow(meta)+1L, size=4L, endian="little")
  entries <- tail(pointer, 1L)
  indices <- readBin(file.path(out,"counts.i.bin"), "integer", n=entries, size=4L, endian="little")
  values <- readBin(file.path(out,"counts.x.bin"), "integer", n=entries, size=4L, endian="little")
  x <- Matrix::sparseMatrix(i=indices, p=pointer, x=as.numeric(values),
                            dims=c(length(genes), nrow(meta)), index1=FALSE, repr="C")
  rm(indices, values)
} else {
  x <- as(readMM(file.path(out,"counts.mtx")),"CsparseMatrix")
}
stopifnot(nrow(x)==length(genes),ncol(x)==nrow(meta),root %in% rownames(meta))
rownames(x) <- genes; colnames(x) <- rownames(meta)
gm <- data.frame(gene_short_name=genes,row.names=genes)
cds <- new_cell_data_set(x,cell_metadata=meta,gene_metadata=gm)
cds <- preprocess_cds(cds,num_dim=min(30,length(hvg)-1,ncol(x)-1),use_genes=hvg)
if(adjust && length(unique(meta$patient))>1) {
  colData(cds)$patient <- factor(colData(cds)$patient)
  cds <- align_cds(cds,alignment_group="patient")
}
cds <- reduce_dimension(cds)
cds <- cluster_cells(cds,random_seed=seed)
cds <- learn_graph(cds,use_partition=TRUE,close_loop=FALSE)
cds <- order_cells(cds,root_cells=root)
g <- principal_graph(cds)[["UMAP"]]
aux <- principal_graph_aux(cds)[["UMAP"]]
closest <- as.matrix(aux$pr_graph_cell_proj_closest_vertex)[colnames(cds),1]
node <- as.character(closest)
if (!all(node %in% V(g)$name)) {
  j <- as.integer(node)
  stopifnot(all(j>=1 & j<=vcount(g)))
  node <- V(g)$name[j]
}
res <- data.frame(cell=colnames(cds),pseudotime=as.numeric(pseudotime(cds)),
                  partition=as.character(partitions(cds)[colnames(cds)]),
                  node=node, stringsAsFactors=FALSE)
write.csv(res,file.path(out,"monocle3_cells.csv"),row.names=FALSE)
write.csv(as_data_frame(g,what="edges"),file.path(out,"monocle3_edges.csv"),row.names=FALSE)
write.csv(data.frame(node=V(g)$name,degree=degree(g)),file.path(out,"monocle3_nodes.csv"),row.names=FALSE)
write.csv(data.frame(cell=root,node=res$node[match(root,res$cell)]),file.path(out,"monocle3_root.csv"),row.names=FALSE)
for (color in c("pseudotime","patient","root_score")) {
  p <- plot_cells(cds,color_cells_by=color,label_cell_groups=FALSE,
                  label_leaves=TRUE,label_branch_points=TRUE)
  ggsave(file.path(out,paste0("monocle3_",color,".png")),p,width=8,height=6,dpi=150)
}
# Export exact Monocle3 geometry for post-hoc plots; leave fit unchanged.
tryCatch({
  this_script <- sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])
  source(file.path(dirname(normalizePath(this_script)),"export_monocle3_coordinates.R"))
  export_monocle3_coordinates(cds,out)
},error=function(e)writeLines(conditionMessage(e),file.path(out,"monocle3_coordinate_export_error.txt")))
capture.output(sessionInfo(),file=file.path(out,"R_sessionInfo.txt"))
