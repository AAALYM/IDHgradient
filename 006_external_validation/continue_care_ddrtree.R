# Continue the official DDRTree 0.1.6 solver from its saved W, Z and Y.
# Native stopping rule and state interface: CRAN DDRTree, R/DDRTree.R and
# src/DDRTree.cpp (https://github.com/cran/DDRTree).
.libPaths(c(Sys.getenv("CARE_DDRTREE_LIB"), "003_trajectory/.Rlegacy",
            "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: Rscript continue_care_ddrtree.R <previous_run> <output>")
out <- args[[2L]]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
version <- Sys.getenv("CARE_MONOCLE_VERSION", unset="patient_adjusted")
if (!version %in% c("uncorrected", "patient_adjusted")) stop("Unknown CARE_MONOCLE_VERSION")
fit_name <- paste0("monocle_", version, ".rds")
fit_path <- file.path(out, fit_name)
checkpoint <- file.path(out, "native_ddrtree_checkpoint.rds")
previous <- readRDS(file.path(args[[1L]], fit_name))

# Reuse Monocle preprocessing and graph construction, replacing only DDRTree's
# initialization with its saved native state. The installed package computes
# every objective and performs every update through its own C++ entry point.
continue_native <- function(X, dimensions, verbose=FALSE, ncenter=NULL, ...) {
  defaults <- formals(DDRTree::DDRTree)
  tolerance <- defaults$tol
  native <- DDRTree:::DDRTree_reduce_dim
  state <- if (file.exists(checkpoint)) readRDS(checkpoint) else list(
    W=reducedDimW(previous), Z=reducedDimS(previous), Y=reducedDimK(previous),
    objective_vals=previous@auxOrderingData[["DDRTree"]]$objective_vals
  )
  if (!identical(colnames(X), colnames(state$Z)) || nrow(X) != nrow(state$W) ||
      dimensions != nrow(state$Z) || ncenter != ncol(state$Y)) {
    stop("Saved DDRTree state does not correspond to Monocle's fit input")
  }
  repeat {
    # One native call per objective allows the comparison with the last
    # objective from the saved run. DDRTree checks convergence before updating.
    candidate <- native(X, state$Z, state$Y, state$W, dimensions, 1L,
                        ncenter, defaults$sigma, 5 * ncol(X),
                        defaults$param.gamma, tolerance, verbose)
    old <- tail(state$objective_vals, 1L)
    objective <- candidate$objective_vals[[1L]]
    relative <- abs(objective - old) / abs(old)
    if (!is.finite(relative)) stop("Non-finite native objective change")
    history <- c(state$objective_vals, objective)
    message("CARE native iteration ", length(history),
            ": objective=", format(objective, digits=12),
            ", relative change=", format(relative, digits=9))
    if (relative < tolerance) {
      # The native call returns the MST before the step. Keep the embedding
      # from before that step, exactly as the C++ break branch does.
      state$stree <- candidate$stree
      state$X <- X
      state$objective_vals <- history
      return(state)
    }
    state <- list(W=candidate$W, Z=candidate$Z, Y=candidate$Y,
                  objective_vals=history)
    dimnames(state$Z) <- list(NULL, colnames(X))
    saveRDS(state, checkpoint)
  }
}

# Use the original Monocle residual model for this version. Bind the continuation function
# only to this local copy of the official reduceDimension closure.
fit_with_checkpoint <- monocle::reduceDimension
environment(fit_with_checkpoint) <- list2env(
  list(DDRTree=continue_native), parent=environment(monocle::reduceDimension)
)
previous$patient <- factor(previous$patient)
formula <- if (version == "patient_adjusted") "~ patient" else NULL
fit <- fit_with_checkpoint(previous, reduction_method="DDRTree",
                           residualModelFormulaStr=formula, verbose=TRUE)
saveRDS(fit, fit_path, compress=FALSE)

# Save the objective history and native diagnostic plots for the new fit only.
objectives <- fit@auxOrderingData[["DDRTree"]]$objective_vals
write.csv(data.frame(iteration=seq_along(objectives), objective=objectives,
  relative_change=c(NA_real_, abs(diff(objectives)) / abs(head(objectives, -1L)))),
  file.path(out, "ddrtree_objective.csv"), row.names=FALSE)
source("006_external_validation/care_plot_size.R")
for (color in c("grade", "patient")) {
  plot <- plot_cell_trajectory(fit, color_by=color, show_state_number=FALSE,
                               cell_size=care_plot_size(ncol(fit)))
  ggplot2::ggsave(file.path(out, paste(version, color, "png", sep=".")),
                  plot, width=8, height=6, dpi=160)
}
