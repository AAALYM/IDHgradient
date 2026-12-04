suppressPackageStartupMessages(library(scuttle))
out <- "001_qc/umi_tail"
qc <- subset(read.csv("001_qc/cell_qc.csv"), patient != "P1088")
doublets <- read.csv("001_qc/doublets/cell_doublet_scores.csv")
# 沿用全样本 QC 口径，让低检出和高线粒体标记可与前次试算比较。
flags <- perCellQCFilters(
  S4Vectors::DataFrame(sum=qc$total_counts, detected=qc$n_genes_by_counts,
                      mito=qc$pct_counts_mt),
  sub.fields="mito", batch=factor(qc$orig.ident)
)
qc$low_genes <- as.logical(flags$low_n_features)
qc$high_mito <- as.logical(flags$high_mito)
qc$doublet <- as.logical(doublets$predicted_doublet[match(qc$cell, doublets$cell)])
d <- subset(qc, Cell_type == "Tumor_cells")
batch <- factor(d$orig.ident)
# 按肿瘤细胞样本取对数 UMI 的高端离群作为独立复核标记。
tail <- isOutlier(d$total_counts, log=TRUE, type="higher", batch=batch)
d$umi_high_mad <- as.logical(tail)
threshold <- attr(tail, "thresholds")["higher", ]
d$joint_flag <- d$high_mito | d$low_genes | d$doublet

# 在原始 UMI 尺度上比较 R 默认带宽和 Sheather-Jones 带宽。
# 谷值必须夹在密度主峰及其右侧的局部峰之间。
peaks <- function(k) which(diff(sign(diff(k$y))) < 0) + 1L
estimates <- list()
summaries <- list()
png(file.path(out, "tumor_umi_peaks_by_sample.png"), width=1680, height=1450, res=135)
par(mfrow=c(5, 4), mar=c(3.2, 3.2, 2, 0.8), oma=c(2, 2, 0, 0))
for (sample in levels(batch)) {
  s <- d[d$orig.ident == sample, ]
  x <- s$total_counts
  fits <- lapply(c("nrd0", "SJ"), function(b) density(x, bw=b, from=min(x), to=max(x)))
  names(fits) <- c("nrd0", "SJ")
  plot(fits$nrd0, main=paste(sample, "  n =", length(x)), xlab="", ylab="",
       ylim=range(0, fits$nrd0$y, fits$SJ$y), col="#085F83", lwd=2)
  lines(fits$SJ, col="#BC592F", lty=2, lwd=2)
  for (method in names(fits)) {
    k <- fits[[method]]
    pk <- peaks(k)
    main <- which.max(k$y)
    secondary <- pk[pk > main]
    valleys <- vapply(seq_along(secondary), function(i) {
      left <- c(main, secondary)[i]
      right <- secondary[i]
      left - 1L + which.min(k$y[left:right])
    }, integer(1))
    estimates[[length(estimates)+1L]] <- data.frame(
      sample=sample, bandwidth_method=method, bandwidth=k$bw,
      main_peak=k$x[main], right_peaks=paste(round(k$x[secondary]), collapse=";"),
      right_valleys=paste(round(k$x[valleys]), collapse=";")
    )
    points(k$x[main], k$y[main], pch=16, col=if (method=="SJ") "#BC592F" else "#085F83")
    points(k$x[valleys], k$y[valleys], pch=1, col=if (method=="SJ") "#BC592F" else "#085F83")
  }
  if (threshold[sample] <= max(x)) abline(v=threshold[sample], col="grey35", lty=3)
  summaries[[sample]] <- data.frame(sample=sample, tumor_cells=nrow(s),
    median_umi=median(x), max_umi=max(x), high_mad_threshold=unname(threshold[sample]),
    high_mad=sum(s$umi_high_mad), high_mad_mito=sum(s$umi_high_mad & s$high_mito),
    high_mad_low_genes=sum(s$umi_high_mad & s$low_genes),
    high_mad_doublet=sum(s$umi_high_mad & s$doublet),
    high_mad_joint=sum(s$umi_high_mad & s$joint_flag))
}
plot.new()
legend("center", legend=c("Default bandwidth", "Sheather-Jones bandwidth", "High UMI (MAD)",
                          "Main peak", "Candidate valley"),
       col=c("#085F83", "#BC592F", "grey35", "grey35", "grey35"),
       lty=c(1, 2, 3, NA, NA), pch=c(NA, NA, NA, 16, 1), bty="n", cex=0.85)
mtext("UMI per tumor cell", side=1, outer=TRUE)
mtext("Density", side=2, outer=TRUE)
dev.off()
estimates <- do.call(rbind, estimates)
write.csv(estimates, file.path(out,"density_peaks.csv"), row.names=FALSE)
summary <- do.call(rbind, summaries)
write.csv(summary, file.path(out,"sample_tail_qc.csv"), row.names=FALSE)
columns <- c("cell", "orig.ident", "total_counts", "n_genes_by_counts", "pct_counts_mt",
             "umi_high_mad", "high_mito", "low_genes", "doublet", "joint_flag")
write.csv(d[d$umi_high_mad,columns], file.path(out,"tumor_high_umi_review.csv"), row.names=FALSE)
print(summary, row.names=FALSE)
print(colSums(summary[,grep("^high_mad$",names(summary)):ncol(summary)]))


# 对图中可见右侧次峰或肩部的样本，试算默认带宽首个谷值的影响。
visible <- c("P647", "P698", "P714", "P736", "P882")
candidates <- subset(estimates, bandwidth_method=="nrd0" & sample %in% visible)
valleys <- lapply(seq_len(nrow(candidates)), function(i) {
  candidate <- candidates[i, ]
  s <- d[d$orig.ident == candidate$sample, ]
  cutoff <- as.numeric(strsplit(candidate$right_valleys, ";", fixed=TRUE)[[1]][1])
  right <- s$total_counts > cutoff
  data.frame(sample=candidate$sample, valley_umi=cutoff, cells=nrow(s),
             right_cells=sum(right), right_fraction=mean(right),
             right_high_mito=sum(right & s$high_mito),
             right_low_genes=sum(right & s$low_genes),
             right_doublet=sum(right & s$doublet),
             right_joint=sum(right & s$joint_flag), left_joint=sum(!right & s$joint_flag))
})
valleys <- do.call(rbind, valleys)
write.csv(valleys, file.path(out,"valley_qc.csv"), row.names=FALSE)
print(valleys, row.names=FALSE)

candidate_cutoffs <- setNames(valleys$valley_umi, valleys$sample)
d$candidate_valley <- unname(candidate_cutoffs[d$orig.ident])
review <- subset(d, !is.na(candidate_valley) & total_counts > candidate_valley & joint_flag)
write.csv(review[, c(columns, "candidate_valley")],
          file.path(out, "valley_joint_review.csv"), row.names=FALSE)
