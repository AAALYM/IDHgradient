# Export fitted coordinates without changing the CDS.
export_monocle3_coordinates <- function(cds,out) {
  g <- monocle3::principal_graph(cds)[["UMAP"]]
  aux <- monocle3::principal_graph_aux(cds)[["UMAP"]]
  xy <- as.matrix(SingleCellExperiment::reducedDims(cds)[["UMAP"]])
  stopifnot(nrow(xy)==ncol(cds),ncol(xy)==2,all(is.finite(xy)))
  if(is.null(rownames(xy))) rownames(xy) <- colnames(cds)
  stopifnot(setequal(rownames(xy),colnames(cds)))
  xy <- xy[colnames(cds),,drop=FALSE]
  nodes <- as.matrix(aux$dp_mst)
  ids <- igraph::V(g)$name
  stopifnot(nrow(nodes)==2,ncol(nodes)==length(ids),all(is.finite(nodes)))
  if(is.null(colnames(nodes))) {
    expected <- paste0("Y_",seq_len(ncol(nodes)))
    stopifnot(setequal(ids,expected))
    colnames(nodes) <- expected
  }
  stopifnot(setequal(colnames(nodes),ids),!anyDuplicated(ids))
  nodes <- nodes[,ids,drop=FALSE]
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  write.csv(data.frame(cell=rownames(xy),UMAP1=xy[,1],UMAP2=xy[,2]),
            file.path(out,"monocle3_umap.csv"),row.names=FALSE)
  write.csv(data.frame(node=ids,UMAP1=nodes[1,],UMAP2=nodes[2,]),
            file.path(out,"monocle3_node_coordinates.csv"),row.names=FALSE)
}
if(sys.nframe()==0L) {
  args <- commandArgs(TRUE)
  if(length(args)!=2L)stop("Usage: Rscript export_monocle3_coordinates.R CDS.rds FIT_DIR")
  suppressPackageStartupMessages(library(monocle3))
  export_monocle3_coordinates(readRDS(args[1]),args[2])
}
