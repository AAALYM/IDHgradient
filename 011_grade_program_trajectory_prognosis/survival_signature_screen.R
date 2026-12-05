# Continuous score-based Cox screen for TCGA-LGG, using existing survival package.
# Scores are standardized with the independent CARE discovery pseudobulk only.
# This is an independent-cohort association screen, not a frozen-coefficient model.

suppressPackageStartupMessages(library(survival))

# Read the two frozen-score tables and the curated TCGA survival cohort.
args <- commandArgs(TRUE)
if (length(args) != 3) {
  stop("Usage: Rscript survival_signature_screen.R DISCOVERY_SCORES TCGA_SURVIVAL OUT")
}
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
discovery <- read_tsv(args[1])
tcga <- read_tsv(args[2])
out <- args[3]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Use only score columns measured in both cohorts and keep the frozen values.
score_cols <- intersect(setdiff(names(discovery), "patient_id"), names(tcga))
if (anyDuplicated(discovery$patient_id) || anyDuplicated(tcga$patient_id)) {
  stop("Patient IDs must be unique in both cohorts")
}
if (any(discovery$patient_id %in% tcga$patient_id)) {
  stop("Discovery and validation patients overlap")
}
if (!all(na.omit(tcga$OS_event) %in% c(0, 1)) || any(tcga$OS_time <= 0, na.rm = TRUE)) {
  stop("Invalid OS event or follow-up time")
}

# Fit continuous per-SD score models in G2 and G2/G3, following the core event gate.
model_rows <- list()
status_rows <- list()
scopes <- c("G2_only", "all_grade_G2_G3")
for (scope in scopes) {
  cohort <- if (scope == "G2_only") tcga[tcga$grade == 2, ] else tcga
  for (signature in score_cols) {
    # Freeze score scaling in the discovery cohort; do not standardize on TCGA.
    train_score <- suppressWarnings(as.numeric(discovery[[signature]]))
    center <- mean(train_score, na.rm = TRUE)
    spread <- sd(train_score, na.rm = TRUE)
    if (!is.finite(center) || !is.finite(spread) || spread <= 0) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        scope = scope, signature = signature, status = "discovery_scale_unavailable",
        n = NA_integer_, events = NA_integer_
      )
      next
    }

    data <- cohort
    data$score_z <- (suppressWarnings(as.numeric(data[[signature]])) - center) / spread
    base_terms <- "Age"
    if (scope == "all_grade_G2_G3") base_terms <- c(base_terms, "factor(grade)")
    needed <- c("OS_time", "OS_event", "Age", "score_z", if (scope == "all_grade_G2_G3") "grade")
    data <- data[complete.cases(data[, needed, drop = FALSE]), , drop = FALSE]
    event_count <- sum(data$OS_event == 1)
    coefficient_count <- 1 + if (scope == "all_grade_G2_G3") 2 else 1

    # Keep the event-to-parameter rule already used by the repository Cox script.
    adjusted_minimum <- max(10, 10 * coefficient_count)
    if (scope == "G2_only" && event_count < adjusted_minimum) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        scope = scope, signature = signature, status = "age_adjusted_model_insufficient_events",
        n = nrow(data), events = event_count
      )
    }

    # Use an unadjusted score-only Cox model for G2 only when age-adjusted fit
    # exceeds the event gate; label this limited estimate exploratory.
    unadjusted_g2 <- scope == "G2_only" && event_count < adjusted_minimum
    model_minimum <- if (unadjusted_g2) 10 else adjusted_minimum
    if (event_count < model_minimum) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        scope = scope, signature = signature, status = "insufficient_events_for_any_model",
        n = nrow(data), events = event_count
      )
      next
    }

    # Compare age/grade baseline to score model unless the exploratory G2 fallback applies.
    if (unadjusted_g2) {
      baseline_fit <- NULL
      score_formula <- Surv(OS_time, OS_event) ~ score_z
      model_name <- "unadjusted_score_only_exploratory"
    } else {
      baseline_formula <- as.formula(paste("Surv(OS_time, OS_event) ~", paste(base_terms, collapse = "+")))
      score_formula <- update(baseline_formula, . ~ . + score_z)
      baseline_fit <- tryCatch(coxph(baseline_formula, data = data, x = TRUE), error = function(e) NULL)
      model_name <- if (scope == "G2_only") "age_adjusted" else "age_and_grade_adjusted"
    }
    score_fit <- tryCatch(coxph(score_formula, data = data, x = TRUE), error = function(e) NULL)
    fit_ok <- !is.null(score_fit) && is.finite(coef(score_fit)["score_z"])
    if (!unadjusted_g2) fit_ok <- fit_ok && !is.null(baseline_fit)
    if (!fit_ok) {
      status_rows[[length(status_rows) + 1]] <- data.frame(
        scope = scope, signature = signature, status = "fit_failed_or_singular",
        n = nrow(data), events = event_count
      )
      next
    }

    # Extract per-SD HR, uncertainty, PH test, partial LRT, and apparent C-index.
    model_summary <- summary(score_fit)
    score_index <- which(rownames(model_summary$coefficients) == "score_z")
    confidence <- model_summary$conf.int[score_index, ]
    coefficient <- model_summary$coefficients[score_index, ]
    ph <- tryCatch(cox.zph(score_fit)$table, error = function(e) NULL)
    lrt <- if (is.null(baseline_fit)) NULL else tryCatch(anova(baseline_fit, score_fit, test = "LRT"), error = function(e) NULL)
    lrt_p_column <- if (is.null(lrt)) character(0) else grep("Chi", colnames(lrt), value = TRUE)
    lrt_p <- if (length(lrt_p_column) == 0) NA_real_ else lrt[2, lrt_p_column[1]]
    model_rows[[length(model_rows) + 1]] <- data.frame(
      cohort = "TCGA-LGG_IDHmut_non_codel_primary",
      grade_scope = scope,
      endpoint = "OS",
      model = model_name,
      signature = signature,
      n = nrow(data),
      events = event_count,
      HR_per_discovery_SD = confidence["exp(coef)"],
      CI_low = confidence["lower .95"],
      CI_high = confidence["upper .95"],
      p = coefficient["Pr(>|z|)"],
      LRT_p = lrt_p,
      PH_global_p = if (is.null(ph)) NA_real_ else ph["GLOBAL", "p"],
      C_index_baseline_apparent = if (is.null(baseline_fit)) NA_real_ else unname(summary(baseline_fit)$concordance[1]),
      C_index_score_model_apparent = unname(model_summary$concordance[1]),
      discovery_mean = center,
      discovery_sd = spread,
      stringsAsFactors = FALSE
    )
    status_rows[[length(status_rows) + 1]] <- data.frame(
      scope = scope, signature = signature, status = model_name,
      n = nrow(data), events = event_count
    )
  }
}

# Correct the family of measurable frozen-signature tests within each grade scope.
if (length(model_rows)) {
  models <- do.call(rbind, model_rows)
  models$q <- ave(models$p, models$grade_scope, FUN = function(x) p.adjust(x, method = "BH"))
  write.table(models, file.path(out, "tcga_survival_models.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

  # Draw the G2-only continuous Cox estimates without dichotomizing patients.
  plot_data <- models[models$grade_scope == "G2_only", , drop = FALSE]
  if (nrow(plot_data)) {
    plot_data <- plot_data[order(plot_data$HR_per_discovery_SD), , drop = FALSE]
    png(file.path(out, "tcga_g2_survival_forest.png"), width = 1800, height = 1200, res = 180)
    old_par <- par(mar = c(5, 24, 4, 2))
    y <- seq_len(nrow(plot_data))
    xlim <- range(c(plot_data$CI_low, plot_data$CI_high, 1), finite = TRUE)
    plot(plot_data$HR_per_discovery_SD, y, log = "x", xlim = xlim,
         yaxt = "n", ylab = "", xlab = "Hazard ratio per discovery-cohort SD",
         main = "TCGA-LGG Grade 2 continuous signature Cox screen", pch = 19)
    axis(2, at = y, labels = plot_data$signature, las = 1, cex.axis = 0.8)
    segments(plot_data$CI_low, y, plot_data$CI_high, y, lwd = 2)
    abline(v = 1, lty = 2, col = "grey40")
    par(old_par)
    dev.off()
  }

  # Draw the grade-adjusted all-grade models used for the independent cohort screen.
  all_grade <- models[models$grade_scope == "all_grade_G2_G3", , drop = FALSE]
  if (nrow(all_grade)) {
    all_grade <- all_grade[order(all_grade$HR_per_discovery_SD), , drop = FALSE]
    png(file.path(out, "tcga_all_grade_survival_forest.png"), width = 1800, height = 1200, res = 180)
    old_par <- par(mar = c(5, 24, 4, 2))
    y <- seq_len(nrow(all_grade))
    xlim <- range(c(all_grade$CI_low, all_grade$CI_high, 1), finite = TRUE)
    plot(all_grade$HR_per_discovery_SD, y, log = "x", xlim = xlim,
         yaxt = "n", ylab = "", xlab = "Hazard ratio per discovery-cohort SD",
         main = "TCGA-LGG Grade-adjusted Cox screen", pch = 19)
    axis(2, at = y, labels = all_grade$signature, las = 1, cex.axis = 0.8)
    segments(all_grade$CI_low, y, all_grade$CI_high, y, lwd = 2)
    abline(v = 1, lty = 2, col = "grey40")
    par(old_par)
    dev.off()
  }
}
if (length(status_rows)) {
  write.table(do.call(rbind, status_rows), file.path(out, "tcga_survival_status.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}
