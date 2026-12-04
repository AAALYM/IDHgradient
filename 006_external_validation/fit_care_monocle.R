# Match the native Monocle 2 / DDRTree fit from sections 003-1 and 003-2.
.libPaths(c(Sys.getenv("CARE_DDRTREE_LIB"), "003_trajectory/.Rlegacy",
            "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))

# Read the sparse export in the 003 format and optionally write to a separate run.
args <- commandArgs(trailingOnly=TRUE)
if (!length(args) %in% c(1L, 2L)) {
  stop("Usage: Rscript fit_care_monocle.R <input_directory> [output_directory]")
}
input <- args[[1L]]
out <- if (length(args) == 2L) args[[2L]] else input
dir.create(out, recursive=TRUE, showWarnings=FALSE)
read_array <- function(name, type, size) {
  file <- file.path(input, paste0("counts.", name, ".bin"))
  readBin(file, what=type, n=file.size(file)/size, size=size, endian="little")
}
obs <- read.csv(file.path(input, "cells.csv"), row.names=1, check.names=FALSE)
genes <- readLines(file.path(input, "genes.tsv"))
hvg <- readLines(file.path(input, "hvg.tsv"))
mat <- Matrix::sparseMatrix(
  i=read_array("i", integer(), 4), p=read_array("p", integer(), 4),
  x=read_array("x", double(), 8), dims=c(length(genes), nrow(obs)),
  dimnames=list(genes, rownames(obs)), index1=FALSE
)
feature_data <- data.frame(gene_short_name=genes, row.names=genes)
cds <- newCellDataSet(
  mat, phenoData=new("AnnotatedDataFrame", data=obs),
  featureData=new("AnnotatedDataFrame", data=feature_data),
  expressionFamily=negbinomial.size()
)
rm(mat)
if ("full_umi" %in% names(obs)) {
  # For the default log-normalized fit, Monocle uses only the ordering counts
  # and full-library size factors. The official size-factor method on a matrix
  # of library totals is equivalent to applying it to the full count matrix.
  # Dispersion estimates are used for vstExprs, which this fit does not use.
  sizeFactors(cds) <- monocle:::estimateSizeFactorsForMatrix(
    Matrix::Matrix(matrix(obs$full_umi, nrow=1L), sparse=TRUE)
  )
} else {
  cds <- estimateSizeFactors(cds)
  cds <- estimateDispersions(cds)
}
cds <- setOrderingFilter(cds, hvg)

# Fit both versions on the same counts and ordering features. Save each native
# DDRTree object separately so a later orderCells failure cannot discard the fit.
cds$patient <- factor(cds$patient)
source("006_external_validation/care_plot_size.R")
versions <- c("uncorrected", "patient_adjusted")
requested_version <- Sys.getenv("CARE_MONOCLE_VERSION")
if (nzchar(requested_version)) {
  if (!requested_version %in% versions) stop("Unknown CARE_MONOCLE_VERSION")
  versions <- requested_version
}
for (version in versions) {
  formula <- if (version == "patient_adjusted") "~ patient" else NULL
  message("CARE DDRTree: ", version, ", ", ncol(cds), " nuclei")
  fit <- reduceDimension(cds, reduction_method="DDRTree",
                         residualModelFormulaStr=formula, verbose=TRUE)
  saveRDS(fit, file.path(out, paste0("monocle_", version, ".rds")), compress=FALSE)
  for (color in c("grade", "patient")) {
    plot <- plot_cell_trajectory(fit, color_by=color, show_state_number=FALSE,
                                cell_size=care_plot_size(ncol(fit)))
    ggplot2::ggsave(file.path(out, paste(version, color, "png", sep=".")), plot,
                    width=8, height=6, dpi=160)
  }
  rm(fit)
  gc()
}
