.libPaths(c("003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
out <- "004-1_branch_proteomics"
cds <- readRDS("003_trajectory/monocle_ddrtree.rds")
cells <- read.csv("003_trajectory/monocle_cells.csv")
roots <- read.csv("003_trajectory/monocle_root.csv")
obs <- read.csv("003_trajectory/cells.csv",row.names=1)
graph <- minSpanningTree(cds)
# 用 Monocle 的原生最近主图顶点投影，沿既有根到树叶读取路径。
cds <- monocle:::findNearestPointOnMST(cds)
vertex <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
node <- setNames(as.integer(vertex[,1]),rownames(vertex))
root <- node[roots$cell]
leaves <- setdiff(which(igraph::degree(graph)==1),root)
walks <- setNames(lapply(leaves,function(leaf)
  as.integer(igraph::shortest_paths(graph,from=root,to=leaf)$vpath[[1]])),paste0("leaf_",leaves))
node_cells <- split(names(node),node)
rows <- lapply(names(walks), function(key) {
  walk <- walks[[key]]
  leaf <- tail(walk,1)
  member <- node %in% walk
  leaf_cells <- node_cells[[as.character(leaf)]]
  endpoint <- cells$State[match(leaf_cells,cells$cell)]
  data.frame(path=key,leaf_vertex=leaf,terminal_state=paste(unique(endpoint),collapse=";"),
    vertices=paste(walk,collapse=";"),cells=sum(member),terminal_cells=length(leaf_cells),
    patients=length(unique(obs[names(node)[member],"patient"])),
    terminal_patients=length(unique(obs[leaf_cells,"patient"])))
})
paths <- do.call(rbind,rows)
write.csv(paths,file.path(out,"ddrtree_paths.csv"),row.names=FALSE)
m <- vapply(walks,function(path)node %in% path,logical(length(node)))
rownames(m) <- names(node)
write.csv(m,file.path(out,"ddrtree_path_membership.csv"))
print(paths[,setdiff(names(paths),"vertices")],row.names=FALSE)
