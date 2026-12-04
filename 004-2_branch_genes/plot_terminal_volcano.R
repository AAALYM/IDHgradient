# Load existing tradeSeq terminal contrasts and the ggplot2 project library.
.libPaths(c("004-2_branch_genes/.R","004-1_branch_proteomics/.R","003_trajectory/.R",.libPaths()))
library(ggplot2)
out <- "004-2_branch_genes"
d <- read.csv(file.path(out,"tradeseq_end.csv"))
s <- read.csv(file.path(out,"tradeseq_smoothers.csv"))

# Confirm the signed direction against the fitted endpoint for each lineage.
# The original fit orders Leaf 70 first and Leaf 102 second.
endpoint <- function(lineage) {
  z <- s[s$lineage == lineage,]
  z <- z[order(z$time,decreasing=TRUE),]
  z <- z[!duplicated(z$gene),]
  setNames(z$yhat,z$gene)
}
direction <- sign(endpoint(1)[d$gene] - endpoint(2)[d$gene])
stopifnot(all(direction == sign(d$logFC1_2)))

# Reuse the 004-2 RNA threshold and display rounded zeros at the finite ceiling.
alpha <- 0.05
cap <- max(-log10(d$pvalue_BH[d$pvalue_BH > 0]),na.rm=TRUE)
d$height <- ifelse(d$pvalue_BH == 0,cap,-log10(d$pvalue_BH))
d$zero <- factor(d$pvalue_BH == 0,levels=c(FALSE,TRUE),
                 labels=c("Finite FDR","FDR reported as 0"))
labels <- c("R4-enriched branch","Grade 3 label-enriched branch","FDR >= 0.05")
d$group <- factor(ifelse(d$pvalue_BH >= alpha,labels[3],
                         ifelse(d$logFC1_2 > 0,labels[2],labels[1])),levels=labels)

# Label the three previously selected RNA–protein candidates above the points.
focus <- d[match(c("CCS","NLGN1","GRM5"),d$gene),]
focus$label_x <- focus$logFC1_2
focus$label_y <- cap * 1.12
p <- ggplot(d,aes(logFC1_2,height)) +
  geom_hline(yintercept=-log10(alpha),linetype="dashed",colour="#777777") +
  geom_vline(xintercept=0,colour="#bbbbbb") +
  geom_point(aes(colour=group,shape=zero),size=2.3,alpha=.8) +
  geom_segment(data=focus,aes(xend=label_x,yend=label_y),colour="#555555",
               linewidth=.35) +
  geom_label(data=focus,aes(x=label_x,y=label_y,label=gene),size=3.6) +
  scale_colour_manual(values=setNames(c("#b65332","#126a71","#9ca3af"),labels)) +
  scale_shape_manual(values=c(16,17)) +
  scale_y_continuous(expand=expansion(mult=c(.03,.24))) +
  labs(title="Corrected DDRTree | branch endpoint RNA differences",
       subtitle="004-2 tradeSeq diffEndTest  |  Leaf 70 vs Leaf 102",
       x="Terminal log2 fold change (Leaf 70 / Leaf 102)",y="-log10(BH FDR)",
       colour=NULL,shape=NULL,
       caption="Triangles mark FDR values reported as zero, shown at the largest finite plotting height.") +
  theme_bw(base_size=12) + theme(legend.position="bottom",legend.box="vertical",
     panel.grid.minor=element_blank(),plot.title=element_text(face="bold"))
ggsave(file.path(out,"corrected_branch_terminal_volcano.png"),p,width=9,height=6,dpi=180)
print(table(d$group,d$zero))
