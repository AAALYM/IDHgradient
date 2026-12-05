# Prepare a covariate-adjusted, independent TCGA expression matrix for WGCNA.
# Expression and the continuous HTS trait are both residualized for age and grade.

suppressPackageStartupMessages(library(WGCNA))

# Read curated primary TCGA samples, their shared-background RSEM expression, and the frozen panel.
args <- commandArgs(TRUE)
if (length(args) != 4) {
  stop("Usage: Rscript prepare_tcga_hub_inputs.R EXPRESSION COHORT SIGNATURE OUT")
}
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, na.strings = c("NA", ""))
}
expression <- read_tsv(args[1])
cohort <- read_tsv(args[2])
panel <- read_tsv(args[3])
out <- args[4]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# The cBioPortal RSEM file has genes in rows and sample barcodes in columns.
# Keep only unique Hugo symbols, transpose to sample-by-gene, and match primary samples.
if (!"Hugo_Symbol" %in% names(expression)) stop("Expected cBioPortal Hugo_Symbol gene column")
gene_ids <- as.character(expression$Hugo_Symbol)
valid_label <- !is.na(gene_ids) & nzchar(gene_ids)
symbol_counts <- table(gene_ids[valid_label])
valid_gene <- valid_label & unname(symbol_counts[gene_ids]) == 1
expression <- expression[valid_gene, , drop = FALSE]
rownames(expression) <- gene_ids[valid_gene]
expression$Hugo_Symbol <- NULL
if ("Entrez_Gene_Id" %in% names(expression)) expression$Entrez_Gene_Id <- NULL
expression <- as.data.frame(t(as.matrix(expression)), check.names = FALSE)
rownames(cohort) <- cohort$sample_id
ids <- intersect(rownames(cohort), rownames(expression))
cohort <- cohort[ids, , drop = FALSE]
expression <- expression[ids, , drop = FALSE]
if (length(ids) < 50 || any(!is.finite(cohort$Age)) || any(!is.finite(cohort$grade))) {
  stop("Insufficient or incomplete independent TCGA cohort for network analysis")
}

# Convert RSEM to log2 scale and remove the tested signature genes to avoid self-correlation.
panel_genes <- unique(as.character(panel$gene))
expression <- as.matrix(expression)
storage.mode(expression) <- "numeric"
expression <- log2(expression + 1)
expression <- expression[, !colnames(expression) %in% panel_genes, drop = FALSE]

# Remove the known age and historical-grade linear effects from expression and trait.
design <- model.matrix(~ Age + factor(grade), data = cohort)
expression_residuals <- lm.fit(x = design, y = expression)$residuals
trait <- as.numeric(cohort$Tumor_HTS_M3_trajectory_adjusted_G2)
trait_residual <- lm.fit(x = design, y = trait)$residuals

# Reject non-finite residuals and save row-keyed inputs for the existing hub.R core.
keep <- is.finite(trait_residual) & apply(expression_residuals, 1, function(x) all(is.finite(x)))
expression_residuals <- expression_residuals[keep, , drop = FALSE]
traits <- data.frame(
  patient_id = rownames(expression_residuals),
  Tumor_HTS_M3_trajectory_adjusted_G2 = trait_residual[keep],
  Age = cohort$Age[keep],
  grade = cohort$grade[keep],
  stringsAsFactors = FALSE
)
write.table(
  data.frame(patient_id = rownames(expression_residuals), expression_residuals, check.names = FALSE),
  file.path(out, "wgcna_expression.tsv"), sep = "\t", row.names = FALSE, quote = FALSE
)
write.table(traits, file.path(out, "wgcna_traits.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(
  data.frame(
    n_patients = nrow(expression_residuals),
    n_genes = ncol(expression_residuals),
    panel_genes_removed = sum(panel_genes %in% gene_ids[valid_gene]),
    covariates_removed = "Age+historical_grade",
    expression_transform = "log2(RSEM+1)",
    trait = "residualized_frozen_Tumor_HTS_M3",
    stringsAsFactors = FALSE
  ),
  file.path(out, "wgcna_input_status.tsv"), sep = "\t", row.names = FALSE, quote = FALSE
)

# Reuse the candidate powers and signed network setting in hub.R, then save diagnostics.
powers <- c(1:10, 12, 14, 16, 18, 20)
diagnostics <- pickSoftThreshold(expression_residuals, powerVector = powers, networkType = "signed", verbose = 0)
write.table(diagnostics$fitIndices, file.path(out, "soft_threshold.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
write.table(
  data.frame(power_estimate = diagnostics$powerEstimate),
  file.path(out, "soft_threshold_estimate.tsv"), sep = "\t", row.names = FALSE, quote = FALSE
)
