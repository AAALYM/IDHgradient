# Export native principal-tree vertex IDs and coordinates for the curve preview.
.libPaths(c("003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
xy <- t(reducedDimK(cds))
edges <- igraph::as_edgelist(minSpanningTree(cds),names=FALSE)
out <- "004-2_branch_genes/branch_25d_preview"
write.csv(data.frame(vertex=seq_len(nrow(xy)),x=xy[,1],y=xy[,2]),
          file.path(out,"tree_vertices.csv"),row.names=FALSE)
write.csv(data.frame(source=edges[,1],target=edges[,2]),
          file.path(out,"tree_edge_ids.csv"),row.names=FALSE)
