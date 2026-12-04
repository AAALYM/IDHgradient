# Replot the frozen cNMF output and corrected trajectory without refitting either.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Resolve inputs relative to this script so it runs from any working directory.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
run <- dirname(normalizePath(script, winslash = "/"))
output <- file.path(run, "ggplot2_programs")
dir.create(output, showWarnings = FALSE)
read_result <- function(name) {
  read.csv(file.path(run, "results", name), check.names = FALSE, fileEncoding = "UTF-8-BOM")
}

program_names <- c(P1 = "少突胶质前体样", P2 = "星形胶质样", P3 = "补体与髓系样",
                   P4 = "干扰素应答与抗原呈递", P5 = "细胞周期", P6 = "细胞外基质")
program_order <- names(program_names)[c(3, 5, 1, 2, 4, 6)]
segment_names <- setNames(c("主干", "少突胶质前体样分支", "星形胶质样分支"),
                          c("Shared trunk", "Leaf 70", "Leaf 102"))
segment_colors <- c("主干" = "#536580", "少突胶质前体样分支" = "#11847C",
                    "星形胶质样分支" = "#C35C30")
segment_factor <- function(x) factor(unname(segment_names[x]), levels = unname(segment_names))
program_factor <- function(x) factor(unname(program_names[x]), levels = unname(program_names[program_order]))
# Select display examples only from the original top-30 gene-score list. The examples
# cover both major labels for the OPC/mitochondrial mix and the supporting enrichments.
representatives <- list(
  P1 = c("OPCML", "DSCAML1", "SMOC1", "MT-ATP6", "RPS28"),
  P2 = c("NTRK2", "APOE", "SPARCL1", "CRYAB", "ID4"),
  P3 = c("C1QA", "C1QB", "C1QC", "C3", "CD74"),
  P4 = c("B2M", "HLA-A", "HLA-B", "TAP1", "ISG15"),
  P5 = c("UBE2C", "TOP2A", "CCNB1", "CDC20", "BIRC5"),
  P6 = c("DCN", "LUM", "COL1A1", "COL1A2", "CFH")
)
top <- read_result("top30_genes.csv")
key <- do.call(rbind, lapply(names(representatives), function(p) {
  z <- top[top$program == p, ]
  i <- match(representatives[[p]], z$gene)
  stopifnot(!anyNA(i))
  transform(z[i, c("gene", "rank", "gene_score")], program = program_names[[p]])
}))
write.csv(key, file.path(output, "representative_genes.csv"), row.names = FALSE, fileEncoding = "UTF-8")

# Windows graphics use the installed CJK font. Numbers, labels and captions are
# rendered in the same family across all panels.
font <- "sans"
if (.Platform$OS.type == "windows") {
  grDevices::windowsFonts(cjk = grDevices::windowsFont("Microsoft YaHei"))
  font <- "cjk"
}
ink <- "#182B38"
muted <- "#49606D"
light <- "#F1F5F5"
paper <- "#FFFFFF"
base <- theme_minimal(base_family = font, base_size = 13) +
  theme(text = element_text(colour = ink), plot.margin = margin(12, 18, 12, 18),
        panel.grid.minor = element_blank())
annotation <- theme(
  plot.title = element_text(family = font, face = "bold", size = 23, colour = ink, margin = margin(b = 7)),
  plot.subtitle = element_text(family = font, size = 12, colour = muted, margin = margin(b = 14)),
  plot.caption = element_text(family = font, size = 10, colour = muted, hjust = 0, margin = margin(t = 12)),
  plot.margin = margin(20, 24, 17, 20)
)
render <- function(plot, name, width, height) {
  ggsave(file.path(output, name), plot, device = "png", width = width, height = height,
         dpi = 200, bg = paper)
}

# Panel 1. Compare patient-equal relative usages, with an adjacent gene column.
patient <- read_result("patient_segment_programs.csv")
patient <- subset(patient, scope == "all" & metric == "usage")
comparison <- aggregate(mean ~ program + TrajectoryPath, patient, mean)
comparison$percent <- 100 * comparison$mean
comparison$strongest <- comparison$percent == ave(comparison$percent, comparison$program, FUN = max)
comparison$program_label <- program_factor(comparison$program)
comparison$segment <- segment_factor(comparison$TrajectoryPath)
table_theme <- base + theme(panel.grid = element_blank(), axis.title = element_blank(),
                            axis.ticks = element_blank(), axis.text.x = element_text(face = "bold", colour = ink),
                            axis.text.y = element_text(colour = ink), legend.position = "none")
compare_plot <- ggplot(comparison, aes(segment, program_label)) +
  geom_tile(aes(fill = percent), colour = paper, linewidth = 2, width = .98, height = .96) +
  geom_text(aes(label = sprintf("%.1f%%", percent), fontface = ifelse(strongest, "bold", "plain")),
            family = font, size = 5, colour = ink) +
  scale_x_discrete(position = "top", expand = expansion(add = .48)) +
  scale_y_discrete(limits = rev, expand = expansion(add = .5)) +
  scale_fill_gradient(low = "#EDF5F3", high = "#64B5A9", transform = "sqrt", limits = c(0, 100)) +
  table_theme
gene_data <- data.frame(program = program_factor(names(representatives)), x = "代表基因",
                        genes = vapply(representatives, paste, character(1), collapse = "  ·  "))
gene_plot <- ggplot(gene_data, aes(x, program)) +
  geom_tile(fill = light, colour = paper, linewidth = 2, width = .98, height = .96) +
  geom_text(aes(label = genes), family = font, size = 4, colour = ink) +
  scale_x_discrete(position = "top", expand = expansion(add = .48)) +
  scale_y_discrete(limits = rev, expand = expansion(add = .5)) +
  table_theme + theme(axis.text.y = element_blank(), plot.margin = margin(12, 4, 12, 0))
comparison_figure <- (compare_plot + gene_plot + plot_layout(widths = c(1.2, 1))) +
  plot_annotation(title = "六个表达程序在主干和两条分支中的占比",
    subtitle = "患者等权均值｜粗体为同一程序在三段中的最高值",
    caption = "基因来自各程序权重排名前 30 的名单，结合已发表表达程序和通路重叠选取代表。", theme = annotation)
render(comparison_figure, "program_comparison_genes.png", 13.5, 5.7)

# Panel 2. Show original segment coordinates for orientation and map the six
# cNMF usages onto those same coordinates with a shared, square-root colour scale.
cells <- read.csv(file.path(run, "cell_audit.csv"))
usage <- read_result("all_cell_usage.csv.gz")
i <- match(cells$cell, usage$cell)
stopifnot(!anyNA(i), !anyDuplicated(cells$cell), !anyDuplicated(usage$cell),
          nrow(cells) == nrow(usage))
cells$segment <- segment_factor(cells$TrajectoryPath)
x_span <- range(cells$DDRTree1)
y_span <- range(cells$DDRTree2)
map_y <- y_span + c(-.06, .13) * diff(y_span)
map_x <- x_span + c(-.07, .07) * diff(x_span)
map_coords <- coord_fixed(xlim = map_x, ylim = map_y, clip = "off")
map_theme <- theme_void(base_family = font) +
  theme(plot.title = element_text(face = "bold", colour = ink, hjust = .5, size = 12),
        strip.text = element_text(face = "bold", colour = ink, size = 12),
        plot.margin = margin(8, 12, 10, 12))
anchors <- aggregate(cbind(DDRTree1, DDRTree2) ~ segment, cells, median)
anchors$DDRTree2 <- anchors$DDRTree2 + ifelse(anchors$segment == "主干", -.18, .22) * diff(y_span)
anchors$DDRTree1 <- x_span[1] + c(.78, .81, .24) * diff(x_span)
overview <- ggplot(cells, aes(DDRTree1, DDRTree2)) +
  geom_point(aes(colour = segment), size = .27, alpha = .4) +
  geom_text(data = anchors, aes(label = segment, colour = segment), family = font, fontface = "bold",
            size = 3.6, show.legend = FALSE) +
  scale_colour_manual(values = segment_colors, guide = "none") +
  map_coords + map_theme + labs(title = "原轨迹的三段位置")
mapped <- do.call(rbind, lapply(program_order, function(p) {
  data.frame(DDRTree1 = cells$DDRTree1, DDRTree2 = cells$DDRTree2,
             program = program_factor(p), percent = 100 * usage[[p]][i])
}))
mapped <- mapped[order(mapped$percent), ]
usage_map <- ggplot(mapped, aes(DDRTree1, DDRTree2, colour = percent)) +
  geom_point(size = .27, alpha = .72) +
  facet_wrap(vars(program), ncol = 3) +
  scale_colour_viridis_c(option = "C", begin = .05, end = .88, transform = "sqrt",
                       name = "单细胞程序占比", labels = scales::label_percent(scale = 1),
                       limits = c(0, 100), breaks = c(0, 10, 25, 50, 100),
                       guide = guide_colorbar(barwidth = unit(6, "cm"))) +
  map_coords + map_theme + theme(legend.position = "bottom",
      legend.title = element_text(size = 10, colour = ink),
      legend.text = element_text(size = 9, colour = muted))
map_figure <- (overview + usage_map + plot_layout(widths = c(1, 2.7))) +
  plot_annotation(title = "六个表达程序在原轨迹上的位置",
    subtitle = "每个点是一个细胞｜左图标出三段，右图为同一轨迹上各程序的占比",
    caption = "六个程序共用一套占比色阶。颜色使用平方根刻度，以便看清占比较低的程序。", theme = annotation)
render(map_figure, "program_trajectory_location.png", 13.5, 7.3)

# Panel 3. Follow each existing within-patient segment decile. Ribbons summarize
# one standard error across patients at each decile, not uncertainty of a fitted tree.
bins <- subset(read_result("patient_pseudotime_deciles.csv"), scope == "all")
binned <- do.call(rbind, lapply(split(bins, list(bins$TrajectoryPath, bins$decile), drop = TRUE), function(z) {
  do.call(rbind, lapply(program_order, function(p) {
    value <- z[[p]] * 100
    data.frame(segment = segment_factor(z$TrajectoryPath[1]), program = program_factor(p),
               decile = z$decile[1], centre = mean(value),
               se = if (length(value) > 1) sd(value) / sqrt(length(value)) else NA_real_)
  }))
}))
trend <- ggplot(binned, aes(decile, centre, colour = segment, fill = segment)) +
  geom_ribbon(aes(ymin = pmax(0, centre - se), ymax = centre + se), colour = NA, alpha = .13) +
  geom_line(linewidth = .98) + geom_point(size = 1.35) +
  facet_wrap(vars(program), scales = "free_y", ncol = 3) +
  scale_x_continuous(breaks = sort(unique(binned$decile))) +
  scale_colour_manual(values = segment_colors, name = NULL) +
  scale_fill_manual(values = segment_colors, guide = "none") +
  labs(x = "段内拟时序十分位", y = "患者平均程序占比（%）") +
  base + theme(strip.text = element_text(face = "bold", colour = ink),
    legend.position = "top", panel.spacing = unit(1.05, "lines"),
    panel.grid.major.x = element_blank())
trend_figure <- trend +
  plot_annotation(title = "程序沿各段拟时序的位置变化",
    subtitle = "先按每位患者在各段的拟时序分成十组，再对患者等权平均",
    caption = "阴影为患者间均值的标准误。各小图纵轴刻度独立。十分位表示各段内部排序。", theme = annotation)
render(trend_figure, "program_pseudotime_ggplot2.png", 12.3, 7.3)

# Record the plotting software versions alongside the new figures.
writeLines(capture.output(sessionInfo()), file.path(output, "R_session.txt"))
