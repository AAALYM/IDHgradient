# Purpose: test exploratory within-route program curves using official mgcv GAMs.
# Blocks follow the same 10-bin path summaries and patient support rules in METHODS.md.

args <- commandArgs(trailingOnly = TRUE)
root <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
base <- file.path(root, "010_grade_multilineage", "results")
dest <- file.path(root, "010_grade_multilineage", "reports", "gam")
dir.create(dest, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(mgcv))

# Discover the precomputed patient-by-common-bin cNMF summaries.
files <- list.files(base, pattern = "_program_bins\\.csv$", recursive = TRUE, full.names = TRUE)
all_results <- list()
all_curves <- list()

# Fit one patient-adjusted smooth per route/program after the Methods support filters.
for (path in files) {
  dat <- tryCatch(read.csv(path, check.names = FALSE), error = function(e) NULL)
  if (is.null(dat) || !all(c("patient", "grade", "bin", "n") %in% names(dat))) next
  route_dir <- basename(dirname(path))
  lineage <- basename(dirname(dirname(path)))
  route <- sub("_program_bins\\.csv$", "", basename(path))
  route_counts_path <- file.path(base, lineage, route_dir, "route_patient_counts.csv")
  if (!file.exists(route_counts_path)) next
  route_counts <- read.csv(route_counts_path, check.names = FALSE)
  patient_key <- if ("patient" %in% names(route_counts)) "patient" else "trajectory_patient"
  if (!route %in% names(route_counts) || !patient_key %in% names(route_counts)) next
  eligible <- route_counts[[patient_key]][route_counts[[route]] >= 30]
  dat <- dat[dat$patient %in% eligible & dat$n >= 5, , drop = FALSE]
  if (!nrow(dat)) next
  supported <- aggregate(bin ~ patient, dat, function(x) length(unique(x)))
  eligible <- supported$patient[supported$bin >= 3]
  dat <- dat[dat$patient %in% eligible, , drop = FALSE]
  if (length(unique(dat$patient)) < 3 || length(unique(dat$bin)) < 3) next
  dat$patient <- factor(dat$patient)
  dat$bin <- as.numeric(dat$bin)
  program_cols <- grep("^(usage|score)_P[0-9]+$", names(dat), value = TRUE)
  for (program in program_cols) {
    model_data <- dat
    model_data$value <- as.numeric(model_data[[program]])
    model_data <- model_data[is.finite(model_data$value), , drop = FALSE]
    if (length(unique(model_data$value)) < 3) next
    # k=10 is the number of common path bins fixed in METHODS.md; use observed support if smaller.
    k_value <- min(10L, length(unique(model_data$bin)))
    fit <- tryCatch(
      mgcv::gam(value ~ s(bin, bs = "cr", k = k_value) + s(patient, bs = "re"),
                data = model_data, method = "REML"),
      error = function(e) NULL
    )
    if (is.null(fit)) next
    smooth <- summary(fit)$s.table
    if (!nrow(smooth)) next
    grid <- data.frame(bin = seq(min(model_data$bin), max(model_data$bin), length.out = 100),
                       patient = model_data$patient[1])
    pred <- predict(fit, newdata = grid, se.fit = TRUE, exclude = "s(patient)")
    key <- paste(lineage, route_dir, route, program, sep = "|")
    p_value <- as.numeric(smooth[1, "p-value"])
    p_value <- max(min(abs(p_value), 1), .Machine$double.xmin)
    all_results[[key]] <- data.frame(
      lineage = lineage, trajectory = route_dir, route = route, program = program,
      n_patients = length(unique(model_data$patient)), n_bins = length(unique(model_data$bin)),
      n_patient_bins = nrow(model_data), edf = smooth[1, "edf"], F = smooth[1, "F"],
      p = p_value, deviance_explained = summary(fit)$dev.expl,
      stringsAsFactors = FALSE
    )
    all_curves[[key]] <- data.frame(
      lineage = lineage, trajectory = route_dir, route = route, program = program,
      bin = grid$bin, fit = as.numeric(pred$fit), se = as.numeric(pred$se.fit),
      stringsAsFactors = FALSE
    )
  }
}

# Adjust the exploratory smooth tests within each lineage and trajectory representation.
if (length(all_results)) {
  results <- do.call(rbind, all_results)
  results$q_bh <- ave(results$p, interaction(results$lineage, results$trajectory),
                      FUN = function(x) p.adjust(x, method = "BH"))
  write.csv(results, file.path(dest, "gam_program_results.csv"), row.names = FALSE)
  write.csv(do.call(rbind, all_curves), file.path(dest, "gam_program_curves.csv"), row.names = FALSE)
} else {
  write.csv(data.frame(), file.path(dest, "gam_program_results.csv"), row.names = FALSE)
  write.csv(data.frame(), file.path(dest, "gam_program_curves.csv"), row.names = FALSE)
}
