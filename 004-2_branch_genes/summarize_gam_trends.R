# 合并分支内趋势、原有分叉检验及候选基因敏感性复核。
base <- "004-2_branch_genes"
out <- file.path(base,"gam_trends")
segments <- read.csv(file.path(out,"directional_intervals.csv"))
association <- read.csv(file.path(out,"within_lineage_association.csv"))
early <- read.csv(file.path(base,"tradeseq_early.csv"))
terminal <- read.csv(file.path(base,"tradeseq_end.csv"))
segments$lineage_BH <- ifelse(segments$branch == "Leaf 70",
  association$pvalue_1_BH[match(segments$gene,association$gene)],
  association$pvalue_2_BH[match(segments$gene,association$gene)])
segments$early_BH <- early$pvalue_BH[match(segments$gene,early$gene)]
segments$terminal_BH <- terminal$pvalue_BH[match(segments$gene,terminal$gene)]
segments <- segments[order(segments$branch,segments$lineage_BH,-segments$fraction),]
write.csv(segments,file.path(out,"intervals_with_tradeSeq.csv"),row.names=FALSE)

# 以主分析区间为单位，统计留出患者后的净变化方向一致性。
sensitivity <- read.csv(file.path(out,"focus_patient_sensitivity.csv"))
group <- interaction(sensitivity$gene,sensitivity$branch,sensitivity$start,drop=TRUE)
stability <- do.call(rbind,lapply(split(sensitivity,group),function(x) {
  loo <- x[startsWith(x$subset,"without_"),]
  cnv <- x[x$subset == "CNV_supported","subset_net_log2_change"]
  data.frame(x[1,c("gene","branch","direction","start","end","fraction","net_log2_change")],
    loo_n=sum(is.finite(loo$subset_net_log2_change)),
    loo_same=sum(sign(loo$subset_net_log2_change) == sign(loo$net_log2_change),na.rm=TRUE),
    cnv_net_log2_change=cnv,
    cnv_same=sign(cnv) == sign(x$net_log2_change[1]))
}))
write.csv(stability,file.path(out,"focus_stability_summary.csv"),row.names=FALSE)
