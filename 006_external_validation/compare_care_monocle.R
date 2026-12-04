# Render both native Monocle principal trees with the same Grade categories.
.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: Rscript compare_care_monocle.R <run_directory>")
out <- args[[1L]]

# Keep each DDRTree's own coordinate system. The two panels use the same
# native Monocle plotting function and display the same four specimens.
grade_plot <- function(version, title) {
  fit <- readRDS(file.path(out, paste0("monocle_", version, ".rds")))
  plot_cell_trajectory(fit, color_by="grade", show_state_number=FALSE) +
    ggplot2::labs(title=title, color="Grade")
}
before <- grade_plot("uncorrected", "Uncorrected")
after <- grade_plot("patient_adjusted", "Adjusted for patient")

# Place the panels side by side on a PNG canvas.
png(file.path(out, "ddrtree_grade_before_after.png"),
    width=16, height=6, units="in", res=160)
grid::grid.newpage()
grid::pushViewport(grid::viewport(layout=grid::grid.layout(1L, 2L)))
print(before, vp=grid::viewport(layout.pos.row=1L, layout.pos.col=1L))
print(after, vp=grid::viewport(layout.pos.row=1L, layout.pos.col=2L))
dev.off()
