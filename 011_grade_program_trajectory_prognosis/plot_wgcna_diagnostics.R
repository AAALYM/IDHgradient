# Plot the official WGCNA scale-free fit and mean-connectivity diagnostics.
# The selected power is supplied from the recorded diagnostic table, not tuned on survival.
args <- commandArgs(TRUE)
if (length(args) != 3) stop("Usage: Rscript plot_wgcna_diagnostics.R DIAGNOSTICS_TSV SELECTED_POWER OUT_PNG")
diagnostics <- read.delim(args[1], check.names = FALSE)
selected_power <- as.numeric(args[2])
out <- args[3]
if (!all(c("Power", "SFT.R.sq", "mean.k.") %in% names(diagnostics))) stop("Unexpected WGCNA diagnostic columns")
if (!selected_power %in% diagnostics$Power) stop("Selected power is absent from the recorded diagnostics")

# Save both criteria used to review network sparsity and scale-free fit.
png(out, width = 1600, height = 800, res = 160)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 3.2, 1))
plot(diagnostics$Power, diagnostics$SFT.R.sq, type = "b", pch = 19,
     xlab = "Soft-threshold power", ylab = "Scale-free topology fit (R²)",
     main = "WGCNA power diagnostics")
abline(h = 0.85, lty = 2, col = "grey40")
abline(v = selected_power, lty = 3, col = "firebrick")
plot(diagnostics$Power, diagnostics$mean.k., type = "b", pch = 19,
     xlab = "Soft-threshold power", ylab = "Mean connectivity",
     main = "Network connectivity")
abline(v = selected_power, lty = 3, col = "firebrick")
dev.off()
