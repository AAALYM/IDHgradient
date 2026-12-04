# Use the CGGA 003-2 branch-naming rule: the largest positive deviation in
# cell-count proportion relative to the cohort. Also report the raw majority.
.libPaths(c("003_trajectory/.Rlegacy", "003_trajectory/.R", .libPaths()))
suppressPackageStartupMessages(library(monocle))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: Rscript annotate_care_branch_grades.R <converged_run>")
out <- args[[1L]]
version <- Sys.getenv("CARE_MONOCLE_VERSION", unset="patient_adjusted")
if (!version %in% c("uncorrected", "patient_adjusted")) stop("Unknown CARE_MONOCLE_VERSION")
prefix <- file.path(out, paste0(version, ".rooted"))
cells <- read.csv(paste0(prefix, ".cells.csv"))
grades <- c("G2", "G3", "G4")
counts <- table(cells$Segment, factor(cells$grade, levels=grades))
proportions <- prop.table(counts, margin=1L)
baseline <- prop.table(colSums(counts))
offset <- sweep(proportions, 2L, baseline, "-")

# Record all grade-specific denominators as cells from the existing disjoint
# segments. The cohort line uses the same nucleus-weighted denominator.
top_labels <- function(x) paste(grades[x == max(x)], collapse="/")
stats <- data.frame(segment=rownames(counts), nuclei=as.integer(rowSums(counts)),
                    majority=apply(proportions, 1L, top_labels),
                    majority_pct=100 * apply(proportions, 1L, max),
                    enriched_grade=apply(offset, 1L, function(x) {
                      if (max(x) > 0) top_labels(x) else NA_character_
                    }),
                    enriched_delta_pp=100 * apply(offset, 1L, max))
for (grade in grades) {
  stats[[paste0(grade, "_n")]] <- as.integer(counts[,grade])
  stats[[paste0(grade, "_pct")]] <- as.numeric(100 * proportions[,grade])
  stats[[paste0(grade, "_baseline_pct")]] <- as.numeric(100 * baseline[grade])
  stats[[paste0(grade, "_delta_pp")]] <- as.numeric(100 * offset[,grade])
}
write.csv(stats, paste0(prefix, ".grade_dominance.csv"), row.names=FALSE)

# Use the converged Monocle coordinates and fixed visual placements specific to
# this tree. The placement offsets are for legibility and do not affect counts.
fit <- readRDS(file.path(out, paste0("monocle_", version, ".rds")))
vertices <- read.csv(paste0(prefix, ".vertices.csv"))
root <- read.csv(paste0(prefix, ".root.csv"))
xy <- t(reducedDimK(fit))[, 1:2, drop=FALSE]
anchors <- aggregate(xy[vertices$vertex, ], list(segment=vertices$segment), median)
names(anchors)[2:3] <- c("anchor_x", "anchor_y")
layout <- data.frame(
  segment=c("Shared trunk","Shared branch 84 + 131","Leaf 64","Leaf 84","Leaf 131"),
  display=c("Shared trunk","Shared branch to 84 / 131","Leaf 64","Leaf 84","Leaf 131"),
  label_x=c(0,-3,5.8,-6.1,5.7), label_y=c(3.7,2.0,3.0,-1.4,-2.5)
)
full_layout <- data.frame(
  segment=c("Shared trunk", "Shared branch 44 + 77 + 106", "Shared branch 44 + 106",
            "Leaf 44", "Leaf 77", "Leaf 87", "Leaf 106"),
  display=c("Shared trunk", "Shared branch to 44 / 77 / 106", "Shared branch to 44 / 106",
            "Leaf 44", "Leaf 77", "Leaf 87", "Leaf 106"),
  label_x=c(2.2,-5.5,-4.5,-8.6,6.2,9.1,-3.8),
  label_y=c(3.15,3.7,-3.55,-1.8,-2.45,-1.05,-5.5)
)
if (setequal(full_layout$segment, stats$segment)) {
  layout <- full_layout
}
# Position callouts around the uncorrected tree using its fitted coordinates.
uncorrected_layout <- data.frame(
  segment=c("Shared trunk", "Shared branch 10 + 31 + 106", "Shared branch 31 + 106",
            "Leaf 10", "Leaf 31", "Leaf 62", "Leaf 106"),
  display=c("Shared trunk", "Shared branch to 10 / 31 / 106", "Shared branch to 31 / 106",
            "Leaf 10", "Leaf 31", "Leaf 62", "Leaf 106"),
  label_x=c(-6,1.3,0.5,-4.5,4.0,-9.5,2.7),
  label_y=c(3.8,5.2,-4.35,-2.7,3.7,2,-6.9)
)
if (version == "uncorrected" && setequal(uncorrected_layout$segment, stats$segment)) {
  layout <- uncorrected_layout
}
use_fixed_layout <- setequal(layout$segment, stats$segment)
labels <- merge(stats, anchors, by="segment")
if (use_fixed_layout) {
  labels <- merge(labels, layout, by="segment")
} else {
  labels$display <- labels$segment
}
labels$label <- sprintf("%s: %s enriched (%+.1f pp)\nMost common: %s (%.1f%%)",
  labels$display, labels$enriched_grade, labels$enriched_delta_pp,
  labels$majority, labels$majority_pct)
root_xy <- reducedDimS(fit)[, root$cell]
marker <- data.frame(x=root_xy[1L], y=root_xy[2L],
                     label=paste0("Root (", root$grade, ")"))

# Retain the standard Monocle grade palette and add a root symbol and callouts.
source("006_external_validation/care_plot_size.R")
plot <- plot_cell_trajectory(fit, color_by="grade", show_state_number=FALSE,
                             cell_size=care_plot_size(nrow(cells))) +
  ggplot2::geom_point(data=marker, inherit.aes=FALSE, ggplot2::aes(x=x,y=y),
    shape=21, fill="white", color="black", size=3) +
  ggplot2::geom_text(data=marker, inherit.aes=FALSE,
    ggplot2::aes(x=x,y=y,label=label), hjust=-0.2, size=3.5) +
  ggplot2::guides(color=ggplot2::guide_legend(override.aes=list(size=2))) +
  ggplot2::labs(title=if (version == "uncorrected") "CARE uncorrected DDRTree"
                else "CARE patient-adjusted DDRTree", color="Grade",
    subtitle=sprintf("%s malignant nuclei  |  Grade baseline: %s",
      format(nrow(cells), big.mark=","),
      paste(sprintf("%s %.1f%%", grades, 100 * baseline[grades]), collapse="  |  ")))
if (use_fixed_layout) {
  plot <- plot + ggplot2::geom_segment(data=labels, inherit.aes=FALSE,
    ggplot2::aes(x=label_x, y=label_y, xend=anchor_x, yend=anchor_y),
    color="grey45", linetype="dashed") +
    ggplot2::geom_label(data=labels, inherit.aes=FALSE,
      ggplot2::aes(x=label_x, y=label_y, label=label), fill="white", size=3.2)
} else {
  # Place labels against actual principal vertices for a new tree topology.
  plot <- plot + ggrepel::geom_label_repel(data=labels, inherit.aes=FALSE,
    ggplot2::aes(x=anchor_x, y=anchor_y, label=label), fill="white",
    max.overlaps=Inf, min.segment.length=0)
}
plot_data <- ggplot2::ggplot_build(plot)$data
nucleus_layer <- plot_data[[which.max(vapply(plot_data, nrow, integer(1L)))]]
message("Nuclei with finite plotted coordinates: ",
        sum(is.finite(nucleus_layer$x) & is.finite(nucleus_layer$y)))
ggplot2::ggsave(paste0(prefix, ".grade_annotated.png"), plot,
                width=10, height=7, dpi=160)
