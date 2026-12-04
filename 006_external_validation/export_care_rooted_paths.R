# Interpret the native principal tree using the root-to-leaf path method in 003-2.
export_care_rooted_paths <- function(cds, tree, out, version) {
  meta <- pData(cds)
  cells <- rownames(meta)
  closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  vertex <- as.integer(closest[cells, 1L])
  root <- which.min(meta$Pseudotime)
  root_vertex <- vertex[root]
  leaves <- which(igraph::degree(tree) == 1)
  if (!root_vertex %in% leaves) stop("The selected root does not map to a terminal vertex")
  downstream <- setdiff(leaves, root_vertex)

  # Vertices shared by all downstream paths form the trunk. A vertex shared by
  # only some paths belongs to a shared branch, and each terminal limb is unique.
  paths <- igraph::shortest_paths(tree, from=root_vertex, to=downstream)$vpath
  membership <- vapply(paths, function(path) {
    seq_len(igraph::vcount(tree)) %in% as.integer(path)
  }, logical(igraph::vcount(tree)))
  leaf_names <- paste("Leaf", downstream)
  segment <- apply(membership, 1L, function(row) {
    if (all(row)) return("Shared trunk")
    if (sum(row) == 1L) return(leaf_names[row])
    paste("Shared branch", paste(downstream[row], collapse=" + "))
  })
  meta$Segment <- factor(segment[vertex])
  prefix <- file.path(out, paste0(version, ".rooted"))
  write.csv(data.frame(cell=cells, vertex=vertex, meta[,c(
    "patient","orig.ident","grade","State","Pseudotime","Segment")]),
    paste0(prefix, ".cells.csv"), row.names=FALSE)
  write.csv(data.frame(cell=cells[root], vertex=root_vertex,
                       patient=meta$patient[root], specimen=meta$orig.ident[root],
                       grade=meta$grade[root], state=meta$State[root]),
            paste0(prefix, ".root.csv"), row.names=FALSE)
  write.csv(data.frame(vertex=seq_along(segment), segment=segment,
                       n_downstream_leaves=rowSums(membership)),
            paste0(prefix, ".vertices.csv"), row.names=FALSE)

  # Reuse the native Monocle coordinates and overlay the selected root nucleus.
  pData(cds)$Segment <- meta$Segment
  xy <- reducedDimS(cds)[, cells[root]]
  marker <- data.frame(x=xy[1L], y=xy[2L])
  title <- if (version == "uncorrected") "Uncorrected DDRTree" else "Patient-adjusted DDRTree"
  source("006_external_validation/care_plot_size.R")
  plot <- plot_cell_trajectory(cds, color_by="Segment",
                               cell_size=care_plot_size(nrow(meta))) +
    ggplot2::geom_point(data=marker, ggplot2::aes(x=x, y=y), inherit.aes=FALSE,
                        shape=21, fill="white", color="black", size=3) +
    ggplot2::geom_text(data=marker, ggplot2::aes(x=x, y=y, label="Root"),
                       inherit.aes=FALSE, hjust=-0.5) +
    ggplot2::labs(title=title, color="Rooted tree segment") +
    ggplot2::guides(color=ggplot2::guide_legend(nrow=2))
  ggplot2::ggsave(paste0(prefix, ".png"), plot, width=8, height=6, dpi=160)
}
