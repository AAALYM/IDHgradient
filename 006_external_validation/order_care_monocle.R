# Apply the recorded 003 Monocle 2 ordering and grade 2 root rule to CARE.
.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
source("003_trajectory/compact_mst.R")
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: Rscript order_care_monocle.R <run_directory>")
out <- args[[1L]]

order_fit <- function(version) {
  # Reinstall the exact Prim implementation for each fit to reset its cache.
  # Run each version in a separate R process.
  if (identical(Sys.getenv("CARE_SCALABLE_ORDER"), "true")) {
    source("006_external_validation/scalable_care_monocle_order.R")
    install_scalable_care_order()
  } else {
    install_compact_projection()
  }
  cds <- readRDS(file.path(out, paste0("monocle_", version, ".rds")))
  cds <- orderCells(cds)
  meta <- pData(cds)
  tree <- minSpanningTree(cds)
  degree <- igraph::degree(tree)
  leaves <- which(degree == 1)
  closest <- cds@auxOrderingData[["DDRTree"]]$pr_graph_cell_proj_closest_vertex
  at_leaf <- as.integer(closest[rownames(meta), 1]) %in% leaves
  states <- sort(unique(meta$State[at_leaf]))
  grade2 <- meta$grade == "G2"
  patient_weight <- 1 / as.numeric(table(meta$patient)[meta$patient])
  if (!length(states) || !any(grade2)) stop("Grade 2 root cannot be estimated")
  ranks <- do.call(rbind, lapply(states, function(state) {
    ix <- meta$State == state
    data.frame(state=state, cells=sum(ix), grade2_cells=sum(ix & grade2),
               enrichment=mean(grade2[ix]) / mean(grade2),
               equal_patient=weighted.mean(grade2[ix], patient_weight[ix]) /
                 weighted.mean(grade2, patient_weight))
  }))
  ranks <- ranks[order(-ranks$enrichment, -ranks$cells, ranks$state), ]
  write.csv(ranks, file.path(out, paste0(version, ".root_ranks.csv")), row.names=FALSE)
  cds <- orderCells(cds, root_state=ranks$state[1])

  # Export per-cell order and the same principal-tree topology used for plots.
  meta <- pData(cds)
  meta$cell <- rownames(meta)
  write.csv(meta[,c("cell","patient","grade","orig.ident","State","Pseudotime")],
            file.path(out, paste0(version, ".cells.csv")), row.names=FALSE)
  write.csv(data.frame(version=version, nuclei=nrow(meta), states=length(unique(meta$State)),
                       leaves=length(leaves), branch_points=sum(degree > 2),
                       root_state=ranks$state[1], grade2_fraction=mean(grade2)),
            file.path(out, paste0(version, ".topology.csv")), row.names=FALSE)
  # For the interpretation run, retain the prior plots and export principal paths.
  if (identical(Sys.getenv("CARE_EXPORT_ROOTED_PATHS"), "true")) {
    source("006_external_validation/export_care_rooted_paths.R")
    export_care_rooted_paths(cds, tree, out, version)
    return(invisible(NULL))
  }
  for (color in c("Pseudotime", "State")) {
    plot <- plot_cell_trajectory(cds, color_by=color)
    ggplot2::ggsave(file.path(out, paste(version, color, "png", sep=".")), plot,
                    width=8, height=6, dpi=160)
  }
}

# Each process owns one fit and one projection cache.
version <- Sys.getenv("CARE_MONOCLE_VERSION")
if (!version %in% c("uncorrected", "patient_adjusted")) stop("Set CARE_MONOCLE_VERSION")
order_fit(version)
