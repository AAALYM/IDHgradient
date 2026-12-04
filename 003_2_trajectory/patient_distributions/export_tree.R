# Export the saved patient-adjusted 003-2 principal tree for plotting.
.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
out <- "003_2_trajectory/patient_distributions"
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
graph <- minSpanningTree(cds)
edges <- igraph::as_edgelist(graph, names=FALSE)
coords <- t(reducedDimK(cds))
write.csv(data.frame(source=edges[,1L], target=edges[,2L]),
          file.path(out, "edges.csv"), row.names=FALSE)
write.csv(data.frame(vertex=seq_len(nrow(coords)), x=coords[,1L], y=coords[,2L],
          degree=igraph::degree(graph)),
          file.path(out, "vertices.csv"), row.names=FALSE)
