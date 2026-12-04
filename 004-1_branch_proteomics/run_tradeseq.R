.libPaths(c("004-1_branch_proteomics/.R","003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
suppressPackageStartupMessages(library(tradeSeq))
out <- "004-1_branch_proteomics"
obs <- read.csv(file.path(out,"branch_cell_inputs.csv"),row.names=1)
panel <- read.csv(file.path(out,"branch_gene_panel.csv"))
keep <- obs$branch_class != "other_paths"
obs <- obs[keep,]
cds <- readRDS("003_trajectory/monocle_ddrtree.rds")
counts <- Biobase::exprs(cds)[panel$Genes,rownames(obs),drop=FALSE]
rm(cds)
gc()
as_membership <- function(x) tolower(as.character(x))=="true"
w <- cbind(state6=as_membership(obs$leaf_60), state7=as_membership(obs$leaf_61))*1
t <- matrix(rep(obs$monocle_pseudotime,ncol(w)),ncol=ncol(w),dimnames=dimnames(w))
# For zero-membership cells use the lineage endpoint as a finite placeholder.
# tradeSeq assigns trunk cells probabilistically from their equal membership weights.
for (i in seq_len(ncol(w))) t[w[,i]==0,i] <- max(t[w[,i]>0,i])
patient <- factor(obs$patient)
U <- model.matrix(~patient)[,-1,drop=FALSE]
offset <- log(obs$total_counts)
param <- BiocParallel::SnowParam(workers=4,type="SOCK",progressbar=FALSE)
set.seed(8)
message("tradeSeq ", packageVersion("tradeSeq"), ": ",nrow(counts)," genes x ",ncol(counts)," cells")
# Official evaluateK example uses 100 genes and k=3:5.
aic <- evaluateK(counts,k=3:5,nGenes=min(100,nrow(counts)),pseudotime=t,cellWeights=w,
  U=U,offset=offset,plot=FALSE,parallel=TRUE,BPPARAM=param,verbose=FALSE)
write.csv(aic,file.path(out,"evaluateK_aic.csv"))
valid <- aic[complete.cases(aic),,drop=FALSE]
if (!nrow(valid)) stop("No gene converged at all evaluated knots")
avg <- colMeans(valid)
k <- (3:5)[which.min(avg)]
write.csv(data.frame(knots=3:5,mean_AIC=avg,n_complete=nrow(valid)),
          file.path(out,"evaluateK_summary.csv"),row.names=FALSE)
message("Selected knots: ",k)
set.seed(8)
gam <- fitGAM(counts,pseudotime=t,cellWeights=w,U=U,offset=offset,nknots=k,
  parallel=TRUE,BPPARAM=param,verbose=FALSE)
message("Model fitted. Computing contrasts")
conv <- SummarizedExperiment::rowData(gam)$tradeSeq$converged
write.csv(data.frame(gene=rownames(gam),converged=conv),
          file.path(out,"tradeseq_convergence.csv"),row.names=FALSE)
gam <- gam[which(conv),]
tests <- list(pattern=patternTest(gam,pairwise=TRUE),end=diffEndTest(gam,pairwise=TRUE),
              association=associationTest(gam,lineages=TRUE),start_end=startVsEndTest(gam,lineages=TRUE))
for (name in names(tests)) {
  z <- as.data.frame(tests[[name]])
  for (col in grep("^pvalue",names(z),value=TRUE)) z[[paste0(col,"_BH")]] <- p.adjust(z[[col]],"BH")
  z$gene <- rownames(z)
  write.csv(z,file.path(out,paste0("tradeseq_",name,".csv")),row.names=FALSE)
}
sm <- predictSmooth(gam,gene=rownames(gam))
write.csv(sm,file.path(out,"tradeseq_smoothers.csv"),row.names=FALSE)
print(colnames(sm))
print(head(sm))
