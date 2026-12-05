# WGCNA discovery on a separately curated, sufficiently large bulk cohort.
# Usage: Rscript hub.R EXPRESSION_TSV TRAITS_TSV OUT SCORE POWER
suppressPackageStartupMessages(library(WGCNA))
args <- commandArgs(TRUE);if(length(args)!=5)stop("Usage: hub.R EXPRESSION TRAITS OUT SCORE POWER")
x <- read.delim(args[1],row.names=1,check.names=FALSE)
t <- read.delim(args[2],row.names=1,check.names=FALSE)
out <- args[3];score <- args[4];power <- as.numeric(args[5])
dir.create(out,recursive=TRUE,showWarnings=FALSE)
stopifnot(!anyDuplicated(rownames(x)),!anyDuplicated(rownames(t)),!anyDuplicated(colnames(x)),score %in% names(t),is.finite(power),power>0)
ids <- intersect(rownames(x),rownames(t));ids <- ids[is.finite(t[ids,score])]
if(length(ids)<50)stop("Insufficient samples for planned network; not a universal threshold")
x <- x[ids,,drop=FALSE];t <- t[ids,,drop=FALSE]
g <- goodSamplesGenes(x,verbose=0);x <- x[g$goodSamples,g$goodGenes,drop=FALSE];t <- t[rownames(x),,drop=FALSE]
if(nrow(x)<50)stop("Insufficient samples after QC")
# Input expression must already be normalized and covariate-adjusted per plan.
# Power chosen from recorded scale-free topology diagnostics, never survival.
diag <- pickSoftThreshold(x,powerVector=c(1:10,12,14,16,18,20),networkType="signed",verbose=0)
write.table(diag$fitIndices,file.path(out,"soft_threshold.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
net <- blockwiseModules(x,power=power,networkType="signed",TOMType="signed",minModuleSize=30,mergeCutHeight=.25,numericLabels=FALSE,randomSeed=42,verbose=1)
me <- net$MEs
module <- data.frame(module=colnames(me),rho=NA_real_,p=NA_real_)
for(i in seq_len(ncol(me))){z <- cor.test(me[,i],t[[score]],method="spearman",exact=FALSE);module$rho[i]<-z$estimate;module$p[i]<-z$p.value}
module$q <- p.adjust(module$p,"BH")
km <- signedKME(x,me)
genes <- data.frame(gene=colnames(x),module=net$colors,kME=NA_real_)
for(i in seq_len(nrow(genes))){k<-paste0("kME",genes$module[i]);if(k%in%names(km))genes$kME[i]<-km[i,k]}
genes$module_q <- module$q[match(paste0("ME",genes$module),module$module)]
genes$hub_status <- ifelse(genes$module!="grey"&!is.na(genes$kME)&genes$kME>=.8&!is.na(genes$module_q)&genes$module_q<.05,"candidate_hub","not_confirmed")
write.table(module,file.path(out,"module_trait.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
write.table(genes,file.path(out,"hub_candidates.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
saveRDS(list(net=net,genes=genes,traits=t),file.path(out,"network.rds"))
