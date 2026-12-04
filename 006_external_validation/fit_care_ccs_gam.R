# Reuse the CGGA 004-2 tradeSeq setup and its selected knot count.
.libPaths(c("004-2_branch_genes/.R", "004-1_branch_proteomics/.R",
            "003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
suppressPackageStartupMessages(library(tradeSeq))
run <- "006_external_validation/care_monocle_author_full_uncorrected"
out <- file.path(run, "ccs_gam")
dir.create(out, showWarnings=FALSE)
obs <- read.csv(file.path(run, "ccs.gam_input.csv"))
root <- read.csv(file.path(run, "uncorrected.rooted.root.csv"))
cds <- readRDS(file.path(run, "monocle_uncorrected.rds"))
graph <- minSpanningTree(cds)
degrees <- igraph::degree(graph)
leaves <- setdiff(which(degrees == 1L), root$vertex)
paths <- igraph::shortest_paths(graph, from=root$vertex, to=leaves)$vpath

# Include every ancestor vertex and locate each terminal limb's last split.
# At each split, use the nucleus nearest its vertex as in CGGA 004-2.
w <- matrix(0, nrow(obs), length(leaves), dimnames=list(obs$cell, paste("Leaf", leaves)))
fork_time <- setNames(numeric(length(leaves)), colnames(w))
for (i in seq_along(paths)) {
  vertices <- as.integer(paths[[i]])
  w[,i] <- as.integer(obs$vertex %in% vertices)
  fork <- tail(vertices[degrees[vertices] > 2L], 1L)
  ids <- which(obs$vertex == fork)
  xy <- t(reducedDimS(cds)[,obs$cell[ids],drop=FALSE])
  center <- reducedDimK(cds)[,fork]
  fork_time[i] <- obs$Pseudotime[ids[which.min(rowSums(sweep(xy,2L,center)^2))]]
}
rm(cds)
gc()
t <- matrix(obs$Pseudotime, nrow(obs), length(leaves), dimnames=dimnames(w))
for (i in seq_along(leaves)) t[w[,i]==0,i] <- max(t[w[,i]>0,i])
patient <- factor(obs$patient)
U <- model.matrix(~patient)[,-1L,drop=FALSE]
# This tradeSeq release drops the dimension of a single gene row. Include
# GRM5, another CGGA panel gene, to preserve shape. Fits are gene independent.
counts <- t(as.matrix(obs[,c("CCS","GRM5")]))
colnames(counts) <- obs$cell
k_table <- read.csv("004-2_branch_genes/evaluateK_summary.csv")
k <- k_table$knots[which.min(k_table$mean_AIC)]

# Fit with the same NB GAM, offset and seed as CGGA, then retain CCS only.
set.seed(8)
models <- tradeSeq::fitGAM(counts, pseudotime=t, cellWeights=w, U=U,
  offset=log(obs$full_umi), nknots=k, sce=FALSE, parallel=FALSE, verbose=FALSE)
names(models) <- rownames(counts)
models <- models["CCS"]
if (inherits(models[[1]], "try-error")) stop(as.character(models[[1]]))
if (!inherits(models[[1]], "gam")) print(models[[1]])
stopifnot(inherits(models[[1]],"gam"), isTRUE(models[[1]]$converged))
saveRDS(list(models=models,fork_time=fork_time), file.path(out,"models.rds"),compress=FALSE)
write.csv(data.frame(branch=obs$Segment,pseudotime=obs$Pseudotime),
          file.path(out,"branch_cell_inputs.csv"),row.names=FALSE)
message("CCS GAM converged")
