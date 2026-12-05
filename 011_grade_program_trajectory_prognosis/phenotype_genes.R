# Patient-level phenotype-associated genes. Requires edgeR and limma.
suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(TRUE)
if(length(args)!=3) stop("Usage: Rscript phenotype_genes.R FEATURES PHENOTYPE OUT")
features <- args[1]; phenotype <- args[2]; out <- args[3]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
read <- function(p,...) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("NA",""),...)
s <- read(file.path(phenotype,"phenotype_scores.tsv"))
meta <- read(file.path(features,"clinical.tsv"))
catalog <- read(file.path(features,"program_catalog.tsv"))
stopifnot(!anyDuplicated(meta$patient_id))
rows <- list(); status <- list()
for(l in unique(s$lineage)){
  pbfile <- file.path(features,"pseudobulk",paste0(l,".tsv.gz"))
  if(!file.exists(pbfile)) next
  pb <- read(pbfile,row.names=1)
  stopifnot(!anyDuplicated(rownames(pb)),!anyDuplicated(colnames(pb)),all(as.matrix(pb)>=0),all(as.matrix(pb)==round(as.matrix(pb))))
  defs <- unique(unlist(strsplit(na.omit(catalog$top_genes[catalog$lineage==l]),";",fixed=TRUE)))
  for(f in unique(s$fit_id[s$lineage==l])){
    ss <- s[s$lineage==l & s$fit_id==f,]
    stopifnot(!anyDuplicated(ss$patient_id))
    for(score in c("HPS","HTS_M3","HTS_Palantir")){
      # HPS repeats across fit modes; use one mode only.
      if(score=="HPS" && f!=unique(s$fit_id[s$lineage==l])[1]) next
      for(scope in c("G2","all_grade")){
        d <- merge(ss,meta[,setdiff(names(meta),"grade"),drop=FALSE],by="patient_id",sort=FALSE)
        if(scope=="G2") d <- d[d$grade==2,]
        d <- d[is.finite(d[[score]]) & d$patient_id %in% rownames(pb),]
        key <- paste(l,f,score,scope,sep="|")
        if(nrow(d)<6 || length(unique(d[[score]]))<3){
          status[[key]] <- data.frame(key=key,status="insufficient_score_or_patients",n=nrow(d));next
        }
        d$z <- as.numeric(scale(d[[score]]))
        # Primary-only input preferred. All-grade adjusts Grade and, if identifiable, PR status.
        terms <- "z"
        if(scope=="all_grade" && length(unique(d$grade))>1) terms <- c(terms,"factor(grade)")
        if("PR_Status" %in% names(d) && !anyNA(d$PR_Status) && length(unique(d$PR_Status))>1) terms <- c(terms,"factor(PR_Status)")
        design <- model.matrix(reformulate(terms),d)
        if(qr(design)$rank<ncol(design) || nrow(d)-ncol(design)<3){
          status[[key]] <- data.frame(key=key,status="rank_deficient_or_df",n=nrow(d));next
        }
        y <- DGEList(t(as.matrix(pb[d$patient_id,,drop=FALSE])))
        keep <- filterByExpr(y,design)
        if(sum(keep)<10){status[[key]] <- data.frame(key=key,status="insufficient_genes",n=nrow(d));next}
        y <- calcNormFactors(y[keep,,keep.lib.sizes=FALSE])
        y <- estimateDisp(y,design,robust=TRUE)
        fit <- glmQLFit(y,design,robust=TRUE)
        tt <- topTags(glmQLFTest(fit,coef=which(colnames(design)=="z")),n=Inf,sort.by="none")$table
        rows[[key]] <- data.frame(lineage=l,fit_id=f,score=score,model=scope,gene=rownames(tt),effect=tt$logFC,p=tt$PValue,q=tt$FDR,definition_gene=rownames(tt)%in%defs,n_patients=nrow(d),training_scope="shared_reference_exploratory")
        status[[key]] <- data.frame(key=key,status="ok",n=nrow(d))
      }
    }
  }
}
if(length(rows)) write.table(do.call(rbind,rows),file.path(out,"phenotype_gene_association.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(length(status)) write.table(do.call(rbind,status),file.path(out,"gene_model_status.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
