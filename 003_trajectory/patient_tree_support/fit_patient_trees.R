# Reuse the CGGA input and the existing native, BLAS-linked DDRTree build.
.libPaths(c("006_external_validation/.R_native_blas", "003_trajectory/.Rlegacy",
            "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
out <- "003_trajectory/patient_tree_support"
base <- readRDS("003_trajectory/monocle_ddrtree.rds")

# Export native tree edges and Monocle's nearest-principal-vertex projection.
# Coordinates are used only to draw the original reference tree.
save_tree <- function(cds, directory) {
  dir.create(directory, showWarnings=FALSE)
  graph <- minSpanningTree(cds)
  edge <- igraph::as_edgelist(graph, names=FALSE)
  write.csv(data.frame(source=edge[,1L], target=edge[,2L]),
            file.path(directory, "edges.csv"), row.names=FALSE)
  coords <- t(reducedDimK(cds))
  write.csv(data.frame(vertex=seq_len(nrow(coords)), x=coords[,1L], y=coords[,2L]),
            file.path(directory, "vertices.csv"), row.names=FALSE)
  cds <- monocle:::findNearestPointOnMST(cds)
  projection <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  meta <- pData(cds)
  write.csv(data.frame(cell=rownames(meta), patient=meta$patient, sample=meta$orig.ident,
    grade=meta$Grade, malignancy=meta$malignancy_002,
    vertex=as.integer(projection[rownames(meta),1L])),
    file.path(directory, "cells.csv"), row.names=FALSE)
}

# Fit each patient independently without a residual model or a root.
# Reuse the original ordering genes and count normalization; do not pool patients.
save_tree(base, file.path(out, "reference"))
patients <- sort(unique(as.character(base$patient)))
for (patient in patients) {
  directory <- file.path(out, patient)
  dir.create(directory, showWarnings=FALSE)
  status_file <- file.path(directory, "fit.csv")
  previous <- if (file.exists(status_file)) read.csv(status_file) else NULL
  if (!is.null(previous) && isTRUE(previous$converged[1L])) next
  # At a native iteration limit, replay the same initialization with twice the
  # previous budget. Retain the package's objective convergence tolerance.
  defaults <- formals(DDRTree::DDRTree)
  budget <- defaults$maxIter
  if (!is.null(previous) && !is.na(previous$iterations[1L])) {
    budget <- previous$iterations[1L] + previous$iterations[1L]
  }
  message("Fitting ", patient)
  cds <- base[, base$patient == patient]
  fit_warnings <- character()
  result <- tryCatch(withCallingHandlers({
    fit <- reduceDimension(cds, reduction_method="DDRTree", maxIter=budget, verbose=FALSE)
    objective <- fit@auxOrderingData[["DDRTree"]]$objective_vals
    relative <- abs(diff(objective)) / abs(head(objective, -1L))
    converged <- isTRUE(tail(relative, 1L) < defaults$tol)
    write.csv(data.frame(iteration=seq_along(objective), objective=objective,
              relative_change=c(NA_real_, relative)),
              file.path(directory, "objective.csv"), row.names=FALSE)
    save_tree(fit, directory)
    graph <- minSpanningTree(fit)
    data.frame(cells=ncol(cds), vertices=igraph::vcount(graph),
      leaves=sum(igraph::degree(graph) == 1L), forks=sum(igraph::degree(graph) > 2L),
      iterations=length(objective), converged=converged, error="")
  }, warning=function(w) {
    fit_warnings <<- c(fit_warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  }), error=function(e) {
    data.frame(cells=ncol(cds), vertices=NA_integer_, leaves=NA_integer_, forks=NA_integer_,
      iterations=NA_integer_, converged=FALSE, error=conditionMessage(e))
  })
  result$warnings <- paste(unique(fit_warnings), collapse=" | ")
  write.csv(result, status_file, row.names=FALSE)
  print(result)
}
