suppressPackageStartupMessages(library(fgsea))
out <- "003_trajectory/pathways"
ranks <- read.csv(file.path(out,"patient_equal_gene_ranks.csv"),row.names=1,check.names=FALSE)
libs <- list(GO_BP=gmtPathways(file.path(out,"go_bp.gmt")),KEGG=gmtPathways(file.path(out,"kegg_human.gmt")))
fields <- lapply(c("go_bp.gmt","kegg_human.gmt"),function(f)strsplit(readLines(file.path(out,f),encoding="UTF-8"),"\t"))
go <- vapply(fields[[1]], `[`, "", 1)
kg <- vapply(fields[[2]], `[`, "", 1)
labels <- c(setNames(gsub("_"," ",sub("^GOBP_","",go)),go),
            setNames(sub(" - Homo sapiens.*$","",vapply(fields[[2]], `[`, "", 2)),kg))
methods <- c("monocle_pseudotime","palantir_pseudotime")
if ("--resume" %in% commandArgs(trailingOnly=TRUE)) {
  results <- read.csv(file.path(out,"gsea_full.csv"),check.names=FALSE)
} else {
  set.seed(123) # GSEApy 公布的默认随机种子，用于可重复计算。
  tables <- list()
  for (scope in c("all","CNV_supported")) for (method in methods) for (lib in names(libs)) {
    message("fgsea ",scope," ",method," ",lib)
    s <- setNames(ranks[[paste(scope,method,sep="_")]],rownames(ranks))
    # GSEA 用户指南的默认基因集大小范围，使用 fgsea 原生多层自适应置换。
    x <- as.data.frame(fgseaMultilevel(libs[[lib]],s,minSize=15,maxSize=500,
      BPPARAM=BiocParallel::SerialParam()))
    x$leadingEdge <- vapply(x$leadingEdge,paste,collapse=";",FUN.VALUE="")
    x$scope <- scope
    x$method <- method
    x$library <- lib
    x$label <- unname(labels[x$pathway])
    tables[[length(tables)+1L]] <- x
  }
  results <- do.call(rbind,tables)
  names(results)[names(results)=="pathway"] <- "Term"
  write.csv(results,file.path(out,"gsea_full.csv"),row.names=FALSE)
}
grab <- function(scope,method,prefix) {
  rows <- results[results$scope == scope & results$method == method, ]
  t <- rows[,c("library","Term","label","NES","padj")]
  names(t)[4:5] <- paste0(prefix,c("_NES","_FDR"))
  t
}
cons <- Reduce(function(x,y)merge(x,y,by=c("library","Term","label")),list(
  grab("all",methods[1],"monocle"), grab("all",methods[2],"palantir"),
  grab("CNV_supported",methods[1],"monocle_CNV"), grab("CNV_supported",methods[2],"palantir_CNV")
))
cons <- subset(cons,monocle_FDR<0.05 & palantir_FDR<0.05 & sign(monocle_NES)==sign(palantir_NES))
if (!nrow(cons)) stop("No concordant results")
cons$direction <- ifelse(cons$monocle_NES>0,"late","early")
terms <- c(libs$GO_BP,libs$KEGG)[cons$Term]
signs <- setNames(sign(cons$monocle_NES),cons$Term)
# 单患者与逐一留出只复核 ES 方向，不重新报告显著性。
check <- function(x,method,patient,assessment) {
  x <- sort(x,decreasing=TRUE)
  positions <- setNames(seq_along(x), names(x))
  es <- vapply(terms,function(genes)fgsea::calcGseaStat(x,sort(unique(unname(na.omit(positions[genes]))))),numeric(1))
  data.frame(method=method,patient=patient,assessment=assessment,Term=names(es),ES=es,
             same_direction=sign(es)==signs[names(es)],row.names=NULL)
}
stability <- list()
for (method in methods) {
  s <- read.csv(file.path(out,paste0(method,"_per_patient.csv")),row.names=1,check.names=FALSE)
  avg <- rowSums(s)
  for (patient in names(s)) {
    message("Patient stability ",method," ",patient)
    for (kind in c("held_out_patient","leave_one_out")) {
      x <- if (kind=="held_out_patient") s[[patient]] else (avg-s[[patient]])/(ncol(s)-1)
      stability[[length(stability)+1L]] <- check(setNames(x,rownames(s)),method,patient,kind)
    }
  }
}
stab <- do.call(rbind,stability)
write.csv(stab,file.path(out,"patient_pathway_stability.csv"),row.names=FALSE)
for (i in seq_along(methods)) for (kind in c("held_out_patient","leave_one_out")) {
  block <- subset(stab,stab$method==methods[i] & stab$assessment==kind)
  totals <- tapply(block$same_direction,block$Term,sum)
  prefix <- c("monocle","palantir")[i]
  cons[[paste(prefix,kind,"same",sep="_")]] <- unname(totals[cons$Term])
}
cons$CNV_both_FDR05 <- with(cons,monocle_CNV_FDR<.05 & palantir_CNV_FDR<.05 &
                             sign(monocle_CNV_NES)==sign(monocle_NES) &
                             sign(palantir_CNV_NES)==sign(palantir_NES))
n <- length(unique(stab$patient))
cons$LOO_both_all_same <- with(cons,monocle_leave_one_out_same==n & palantir_leave_one_out_same==n)
cons$minimum_patient_support <- with(cons,pmin(monocle_held_out_patient_same,palantir_held_out_patient_same))
cons$minimum_abs_NES <- with(cons,pmin(abs(monocle_NES),abs(palantir_NES)))
cons <- cons[with(cons,order(-CNV_both_FDR05,-LOO_both_all_same,-minimum_patient_support,-minimum_abs_NES)),]
write.csv(cons,file.path(out,"concordant_pathways.csv"),row.names=FALSE)
print(with(cons,table(library,direction,CNV_both_FDR05,LOO_both_all_same)))


