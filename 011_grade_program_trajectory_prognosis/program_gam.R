# Fit common-bin dynamic program models on patient-region summaries.
suppressPackageStartupMessages(library(mgcv))
a <- commandArgs(TRUE);if(length(a)!=2)stop("Usage: Rscript program_gam.R patient_region_program.tsv OUT")
d <- read.delim(a[1],stringsAsFactors=FALSE);out<-a[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
d$route<-sub("__bin[0-9]+$","",d$region_id);d$bin<-as.integer(sub("^.*__bin","",d$region_id))
rows<-list();curves<-list()
groups<-split(d,interaction(d$lineage,d$method,d$fit_id,d$route,d$program_id,drop=TRUE))
for(key in names(groups)){
  z<-groups[[key]];z<-z[is.finite(z$mean_usage)&z$effective_cells>=5&is.finite(z$bin),]
  n<-table(z$patient_id);mass<-tapply(z$effective_cells,z$patient_id,sum)
  z<-z[z$patient_id%in%intersect(names(n)[n>=3],names(mass)[mass>=30]),]
  z$patient_id<-factor(z$patient_id)
  k<-min(6,length(unique(z$bin)))
  if(nlevels(z$patient_id)<4||k<3||nrow(z)<=k+nlevels(z$patient_id))next
  fit<-tryCatch(gam(mean_usage~s(bin,k=k)+s(patient_id,bs="re"),data=z,method="REML"),error=function(e)NULL)
  if(is.null(fit))next
  sm<-summary(fit)$s.table[1,]
  rows[[key]]<-data.frame(lineage=z$lineage[1],method=z$method[1],fit_id=z$fit_id[1],route=z$route[1],program_id=z$program_id[1],n_patients=nlevels(z$patient_id),edf=sm[1],F=sm[3],p=sm[4])
  nd<-data.frame(bin=seq(min(z$bin),max(z$bin),length.out=50),patient_id=z$patient_id[1])
  pr<-predict(fit,newdata=nd,exclude="s(patient_id)",se.fit=TRUE)
  curves[[key]]<-data.frame(key=key,bin=nd$bin,fit=pr$fit,low=pr$fit-1.96*pr$se.fit,high=pr$fit+1.96*pr$se.fit)
}
if(length(rows)){r<-do.call(rbind,rows);r$q<-ave(r$p,interaction(r$lineage,r$method,r$fit_id),FUN=function(x)p.adjust(x,"BH"));write.table(r,file.path(out,"gam_program_results.tsv"),sep="\t",row.names=FALSE,quote=FALSE)}
if(length(curves))write.table(do.call(rbind,curves),file.path(out,"gam_program_curves.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
