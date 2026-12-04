# Preserve Monocle's projection, State assignment, and rooting.
# Compute Euclidean MSTs using the official exact mlpack algorithm:
# March, Ram & Gray, KDD 2010, https://www.mlpack.org/papers/emst.pdf.
install_scalable_care_order <- function() {
  ns <- asNamespace("monocle")
  python <- Sys.getenv("CARE_PYTHON")
  if (!nzchar(python)) stop("Set CARE_PYTHON to the project's Python executable")

  # The input must still be the same Euclidean metric used by Monocle's dist().
  exact_tree <- function(points, shift=FALSE) {
    if (ncol(points) != 2L) stop("CARE DDRTree requires two principal dimensions")
    input <- tempfile(fileext=".bin")
    output <- tempfile(fileext=".bin")
    on.exit(unlink(c(input, output)))
    writeBin(as.double(t(points)), input, size=8, endian="little")
    result <- system2(python, shQuote(c("006_external_validation/care_exact_emst.py",
                                      input, output)))
    if (!identical(result, 0L)) stop("mlpack exact Euclidean MST failed")
    edges <- matrix(readBin(output, double(), n=3L * (nrow(points) - 1L),
                            size=8, endian="little"), ncol=3L, byrow=TRUE)
    weight <- edges[,3L]
    if (shift) {
      # The minimum positive pair distance appears on at least one MST edge.
      # Adding Monocle's common offset preserves all minimum spanning trees,
      # and keeps coincident projected nuclei as separate vertices.
      weight <- weight + min(weight[weight > 0])
    } else if (any(weight == 0)) {
      stop("Duplicated candidate coordinates require Monocle's zero-edge convention")
    }
    ids <- rownames(points)
    igraph::graph_from_data_frame(
      data.frame(from=ids[as.integer(edges[,1L]) + 1L],
                 to=ids[as.integer(edges[,2L]) + 1L], weight=weight),
      directed=FALSE, vertices=data.frame(name=ids)
    )
  }

  project <- get("project2MST", envir=ns)
  project_body <- as.list(body(project))
  dense_index <- which(vapply(project_body, function(expr) {
    is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      identical(expr[[2L]], as.name("dp")) &&
      identical(expr[[3L]], quote(as.matrix(dist(t(P)))))
  }, logical(1L)))
  if (length(dense_index) != 1L) stop("Unexpected Monocle projection source")
  cache <- new.env(parent=emptyenv())
  save_projection <- function(cds, P, closest_vertex_df) {
    if (is.null(cache$projection)) {
      cache$projection <- list(pr_graph_cell_proj_tree=exact_tree(t(P), shift=TRUE),
        pr_graph_cell_proj_dist=P,
        pr_graph_cell_proj_closest_vertex=closest_vertex_df)
    }
    cds@auxOrderingData[["DDRTree"]] <- cache$projection
    cds
  }
  environment(project) <- list2env(list(save_projection=save_projection), parent=ns)
  body(project) <- as.call(c(project_body[seq_len(dense_index-1L)],
                            list(quote(save_projection(cds, P, closest_vertex_df)))))

  # Keep Monocle's exact root-state rule. Substitute only the dense spanning
  # tree of the candidate nuclei used to obtain the diameter endpoints.
  select <- get("select_root_cell", envir=ns)
  select_body <- as.list(body(select))
  branch <- as.list(select_body[[2L]][[3L]])
  tree_index <- which(vapply(branch, identical, logical(1L),
                             quote(dp_mst <- minimum.spanning.tree(gp))))
  if (length(tree_index) != 1L ||
      !identical(branch[[tree_index - 1L]],
                 quote(gp <- graph.adjacency(dp, mode="undirected", weighted=TRUE)))) {
    stop("Unexpected Monocle root selection source")
  }
  branch[[tree_index - 2L]] <- quote(points <- t(reducedDimS(cds)[, row.names(root_cell_candidates), drop=FALSE]))
  branch[[tree_index - 1L]] <- quote(dp_mst <- exact_tree(points))
  branch[[tree_index]] <- quote(NULL)
  select_body[[2L]][[3L]] <- as.call(branch)
  body(select) <- as.call(select_body)
  environment(select) <- list2env(list(exact_tree=exact_tree), parent=ns)

  # The original DFS reads a distance only on a parent edge. Use that same
  # metric from the MST weights, rather than allocating a cell-by-cell matrix.
  original_order <- get("extract_ddrtree_ordering", envir=ns)
  order <- function(cds, root_cell, verbose=TRUE) {
    tree <- minSpanningTree(cds)
    n <- igraph::vcount(tree)
    if (ncol(cellPairwiseDistances(cds)) == n) {
      return(original_order(cds, root_cell, verbose))
    }
    dfs <- igraph::dfs(tree, root=root_cell, mode="all", unreachable=FALSE,
                       father=TRUE)
    parent <- as.integer(dfs$father)
    children <- which(!is.na(parent) & parent > 0)
    edges <- igraph::get.edge.ids(tree, as.vector(rbind(children, parent[children])))
    weight <- numeric(n)
    weight[children] <- igraph::edge_attr(tree, "weight", index=edges)
    pseudo <- numeric(n)
    states <- integer(n)
    degrees <- igraph::degree(tree)
    state <- 1L
    for (node in as.integer(dfs$order)) {
      previous <- parent[node]
      if (!is.na(previous) && previous > 0) {
        state <- state + (degrees[previous] > 2L)
        pseudo[node] <- pseudo[previous] + weight[node]
      }
      states[node] <- state
    }
    ids <- igraph::vertex_attr(tree, "name")
    data.frame(sample_name=ids, cell_state=factor(states), pseudo_time=pseudo,
               parent=ids[replace(parent, parent == 0L, NA_integer_)], row.names=ids)
  }

  # Override only session-local functions in the dedicated ordering process.
  replacements <- list(project2MST=project, select_root_cell=select,
                       extract_ddrtree_ordering=order)
  for (name in names(replacements)) {
    unlockBinding(name, ns)
    assign(name, replacements[[name]], envir=ns)
    lockBinding(name, ns)
  }
}
