# Export cell-level values from the same raw counts and Monocle size factors.
.libPaths(c("003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
genes <- c("CCS","GRM5")
counts <- as.matrix(Biobase::exprs(cds)[genes,,drop=FALSE])
expression <- t(log1p(sweep(counts,2,sizeFactors(cds),"/")))
write.csv(data.frame(cell=rownames(expression),expression),
          "004-2_branch_genes/branch_25d_preview/ccs_grm5_rna_heights.csv",row.names=FALSE)
