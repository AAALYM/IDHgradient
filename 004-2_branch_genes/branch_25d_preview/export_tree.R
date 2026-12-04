# Export the fitted DDRTree edges in their native x-y coordinates.
.libPaths(c("003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
xy <- t(reducedDimK(cds))
edges <- igraph::as_edgelist(minSpanningTree(cds),names=FALSE)
write.csv(data.frame(x=xy[edges[,1],1],y=xy[edges[,1],2],
                     xend=xy[edges[,2],1],yend=xy[edges[,2],2]),
          "004-2_branch_genes/branch_25d_preview/tree_edges.csv",row.names=FALSE)
