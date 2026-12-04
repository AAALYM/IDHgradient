# Keep the CGGA 003-2 Monocle 2 runtime and fixed ordering genes.
.libPaths(c(Sys.getenv("LOSO_DDRTREE_LIB"), "003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
held_out <- commandArgs(TRUE)[[1L]]
out <- file.path("003_2_trajectory/loso", held_out)
dir.create(out, showWarnings=FALSE)
reference <- identical(held_out, "reference")

# Rebuild the principal tree after removing all cells of one patient.
# Reuse the original library size factors and the official residual model.
cds <- readRDS(if (reference) "003_2_trajectory/monocle_ddrtree.rds" else
  "003_trajectory/monocle_ddrtree.rds")
if (!reference) {
  if (held_out != "reference_refit") cds <- cds[, cds$patient != held_out]
  cds$patient <- factor(cds$patient)
  cds <- reduceDimension(cds, reduction_method="DDRTree",
    residualModelFormulaStr="~ patient", verbose=TRUE)
}
objectives <- cds@auxOrderingData[["DDRTree"]]$objective_vals
relative <- abs(diff(objectives)) / abs(head(objectives, -1L))
tolerance <- formals(DDRTree::DDRTree)$tol
write.csv(data.frame(iteration=seq_along(objectives), objective=objectives,
  relative_change=c(NA_real_, relative)), file.path(out, "objective.csv"), row.names=FALSE)

# Use the project's existing exact mlpack Euclidean MST ordering.
# Monocle's native principal tree, point projection and root rule are retained.
source("006_external_validation/scalable_care_monocle_order.R")
install_scalable_care_order()
initial <- orderCells(cds)
meta <- pData(initial)
graph <- minSpanningTree(initial)
degrees <- igraph::degree(graph)
leaves <- which(degrees == 1L)
forks <- which(degrees > 2L)
closest <- initial@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
vertices <- as.integer(closest[rownames(meta), 1])
eligible <- sort(unique(meta$State[vertices %in% leaves]))
grade2 <- meta$Grade %in% c("P2", "R2")
weights <- 1 / as.numeric(table(meta$patient)[meta$patient])

# Label undirected arms by the terminal vertex reached before a fork.
# A vertex at a fork, or on an edge segment between forks, is kept separately.
vertex_ids <- seq_along(degrees)
components <- igraph::components(igraph::delete_vertices(graph, forks))$membership
arm <- rep("Fork", length(degrees))
remaining <- vertex_ids[!vertex_ids %in% forks]
for (group in unique(components)) {
  members <- remaining[components == group]
  tips <- intersect(members, leaves)
  arm[members] <- if (length(tips) == 1L) paste("Tip", tips) else
    if (length(tips) == 2L) "Unbranched" else paste("Internal", group)
}
write.csv(data.frame(cell=rownames(meta), patient=meta$patient, vertex=vertices,
  arm=arm[vertices]), file.path(out, "unrooted.csv"), row.names=FALSE)
write.csv(data.frame(cells=nrow(meta), patients=length(unique(meta$patient)),
  vertices=length(degrees), leaves=length(leaves), forks=length(forks),
  root_candidates=length(eligible), iterations=length(objectives),
  final_relative_change=tail(relative,1L), converged=tail(relative,1L) < tolerance,
  ddrtree_library=find.package("DDRTree"),
  monocle=as.character(packageVersion("monocle")),
  ddrtree=as.character(packageVersion("DDRTree"))),
  file.path(out, "topology.csv"), row.names=FALSE)

# Apply the same P2/R2 enrichment ranking under both weighting schemes.
ranks <- do.call(rbind, lapply(eligible, function(state) {
  ix <- meta$State == state
  data.frame(state=state, cells=sum(ix), cell_weighted=mean(grade2[ix])/mean(grade2),
    patient_weighted=weighted.mean(grade2[ix], weights[ix])/weighted.mean(grade2, weights))
}))
write.csv(ranks, file.path(out, "root_ranks.csv"), row.names=FALSE)
roots <- vapply(c("cell_weighted", "patient_weighted"), function(mode) {
  as.character(ranks$state[order(-ranks[[mode]], -ranks$cells, ranks$state)][1L])
}, character(1L))

# Save assignments for both roots. Reuse ordering if they choose the same State.
for (state in unique(roots)) {
  ordered <- orderCells(initial, root_state=state)
  obs <- pData(ordered)
  zero <- which.min(obs$Pseudotime)
  root_vertex <- vertices[zero]
  tips <- setdiff(leaves, root_vertex)
  paths <- igraph::shortest_paths(graph, from=root_vertex, to=tips)$vpath
  membership <- vapply(paths, function(path) vertex_ids %in% as.integer(path),
                       logical(length(degrees)))
  segment <- apply(membership, 1L, function(row) {
    if (length(tips) == 1L) return("Main path")
    if (all(row)) return("Shared trunk")
    paste(paste("Leaf", tips[row]), collapse=" + ")
  })
  for (mode in names(roots)[roots == state]) {
    write.csv(data.frame(cell=rownames(obs), pseudotime=obs$Pseudotime,
      segment=segment[vertices]), file.path(out, paste0(mode, "_cells.csv")), row.names=FALSE)
    write.csv(data.frame(state=state, cell=rownames(obs)[zero], patient=obs$patient[zero],
      grade=obs$Grade[zero], vertex=root_vertex, arm=arm[root_vertex]),
      file.path(out, paste0(mode, "_root.csv")), row.names=FALSE)
  }
  rm(ordered)
  gc()
}
message("LOSO ordering complete: ", held_out)

