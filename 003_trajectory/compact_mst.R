# Retain Monocle's DDRTree projections and official orderCells traversal.
# Replace only the dense complete-graph MST with vegan's exact Prim MST on dist.
install_compact_projection <- function() {
  ns <- asNamespace("monocle")
  original <- get("project2MST", envir=ns)
  body_parts <- as.list(body(original))
  end <- which(vapply(body_parts, function(expr) {
    is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name("dp")) &&
      identical(expr[[3]], quote(as.matrix(dist(t(P)))))
  }, logical(1)))
  stopifnot(length(end)==1)
  cache <- new.env(parent=emptyenv())
  calc <- function(P, cds, closest_vertex) {
    if (!is.null(cache$distances)) {
      cds@cellPairwiseDistances <- cache$distances
      cds@auxOrderingData[["DDRTree"]] <- cache$projection
      return(cds)
    }
    d <- stats::dist(t(P))
    offset <- min(d[d > 0])
    # The common offset adds the same total to every spanning tree.
    mst <- vegan::spantree(d)
    cells <- colnames(P)
    edge_data <- data.frame(from=cells[mst$kid], to=cells[-1], weight=mst$dist + offset)
    graph <- igraph::graph_from_data_frame(edge_data, directed=FALSE, vertices=data.frame(name=cells))
    cache$distances <- as.matrix(d) + offset
    diag(cache$distances) <- 0
    closest_vertex_df <- as.matrix(closest_vertex)
    rownames(closest_vertex_df) <- cells
    cache$projection <- list(pr_graph_cell_proj_tree=graph,
      pr_graph_cell_proj_dist=P, pr_graph_cell_proj_closest_vertex=closest_vertex_df)
    cds@cellPairwiseDistances <- cache$distances
    cds@auxOrderingData[["DDRTree"]] <- cache$projection
    cds
  }
  # Use the package's own coordinate projection statements without modification.
  shim <- original
  env <- new.env(parent=environment(original))
  env$compact_mst <- calc
  environment(shim) <- env
  body(shim) <- as.call(c(body_parts[seq_len(end-1)], list(quote(compact_mst(P, cds, closest_vertex)))))
  unlockBinding("project2MST", ns)
  assign("project2MST", shim, envir=ns)
  lockBinding("project2MST", ns)
}
