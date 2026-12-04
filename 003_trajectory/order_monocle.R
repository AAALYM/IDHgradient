.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
args <- commandArgs(trailingOnly=TRUE)
out <- if ("--patient-corrected" %in% args) "003_2_trajectory" else "003_trajectory"
cds <- readRDS(file.path(out,"monocle_ddrtree.rds"))
if ("--compact-mst" %in% commandArgs(trailingOnly=TRUE)) {
  source("003_trajectory/compact_mst.R")
  install_compact_projection()
}
# 先以拓扑分配 State，再用树叶映射识别可定根的 State。
cds <- orderCells(cds)
meta <- pData(cds)
graph <- minSpanningTree(cds)
leaves <- which(igraph::degree(graph) == 1)
closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
is_leaf <- as.integer(closest[rownames(meta), 1]) %in% leaves
eligible <- sort(unique(meta$State[is_leaf]))
if (!length(eligible)) stop("No terminal states were identified")
grade2 <- meta$Grade %in% c("P2", "R2")
patient_weight <- 1 / as.numeric(table(meta$patient)[meta$patient])
enrichment <- function(root, cohort, target, weight) {
  weighted.mean(target[root & cohort], weight[root & cohort]) /
    weighted.mean(target[cohort], weight[cohort])
}
all_cells <- rep(TRUE, nrow(meta))
unit <- rep(1, nrow(meta))
ranks <- do.call(rbind, lapply(eligible, function(s) {
  ix <- meta$State == s
  data.frame(state=s, cells=sum(ix), grade2_cells=sum(ix & grade2),
    enrichment=enrichment(ix, all_cells, grade2, unit),
    equal_patient=enrichment(ix, all_cells, grade2, patient_weight),
    without_P660=enrichment(ix, meta$patient!="P660", grade2, unit),
    without_P736=enrichment(ix, meta$patient!="P736", grade2, unit),
    P2_only=enrichment(ix, all_cells, meta$Grade=="P2", unit),
    grade2_patients=length(unique(meta$patient[ix & grade2])))
}))
ranks <- ranks[order(-ranks$enrichment, -ranks$cells, ranks$state), ]
write.csv(ranks, file.path(out,"monocle_root_ranks.csv"), row.names=FALSE)
root <- ranks$state[1]
message("Monocle root State: ", root)
cds <- orderCells(cds, root_state=root)
meta <- pData(cds)
xy <- t(reducedDimS(cds))
meta$cell <- rownames(meta)
meta$DDRTree1 <- xy[meta$cell, 1]
meta$DDRTree2 <- xy[meta$cell, 2]
write.csv(meta[,c("cell","State","Pseudotime","DDRTree1","DDRTree2")],
  file.path(out,"monocle_cells.csv"), row.names=FALSE)
write.csv(data.frame(root_state=root, cell=meta$cell[which.min(meta$Pseudotime)],
  patient=meta$patient[which.min(meta$Pseudotime)]), file.path(out,"monocle_root.csv"), row.names=FALSE)
for (key in c("Pseudotime","State","Grade","orig.ident","malignancy_002")) {
  plot <- plot_cell_trajectory(cds, color_by=key)
  ggplot2::ggsave(file.path(out,paste0("monocle_",key,".png")), plot,
    width=8, height=6, dpi=160)
}

if ("--patient-corrected" %in% args) {
  # 从已定向树的根顶点到各叶顶点提取唯一路径，按下游叶集合标注细胞。
  closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  root_vertex <- as.integer(closest[meta$cell[which.min(meta$Pseudotime)], 1])
  downstream <- setdiff(leaves, root_vertex)
  paths <- igraph::shortest_paths(graph, from=root_vertex, to=downstream)$vpath
  path_membership <- vapply(paths, function(path) {
    seq_len(igraph::vcount(graph)) %in% as.integer(path)
  }, logical(igraph::vcount(graph)))
  terminal_names <- paste("Leaf", downstream)
  segment_by_vertex <- apply(path_membership, 1, function(row) {
    if (length(row) == 1L) return("Main path")
    if (all(row)) return("Shared trunk")
    if (sum(row) == 1L) return(terminal_names[row])
    paste(terminal_names[row], collapse=" + ")
  })
  meta$vertex <- as.integer(closest[meta$cell, 1])
  meta$TrajectoryPath <- segment_by_vertex[meta$vertex]
  write.csv(data.frame(vertices=igraph::vcount(graph), leaves=length(leaves),
    branch_points=sum(igraph::degree(graph) > 2), root_vertex=root_vertex,
    downstream_leaves=length(downstream)),
    file.path(out, "monocle_topology.csv"), row.names=FALSE)
  pData(cds)$TrajectoryPath <- factor(meta$TrajectoryPath)
  write.csv(meta[, c("cell","patient","State","vertex","TrajectoryPath")],
    file.path(out, "monocle_path_segments.csv"), row.names=FALSE)
  segments <- plot_cell_trajectory(cds, color_by="TrajectoryPath")
  ggplot2::ggsave(file.path(out, "monocle_TrajectoryPath.png"), segments,
    width=8, height=6, dpi=160)
}


