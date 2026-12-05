# Continuous Cox models. Clinical data must be curated before this entry point.
# Scores use a frozen gene panel; train scaling is reused unchanged in validation.
suppressPackageStartupMessages(library(survival))
args <- commandArgs(TRUE)
if(length(args)!=7) stop("Usage: Rscript survival.R DISCOVERY VALIDATION OUT ENDPOINT HPS_COLUMN HTS_COLUMN COVARIATES(comma-delimited)")
read <- function(p) read.delim(p,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c("NA",""))
tr <- read(args[1]); va <- read(args[2]); out <- args[3]; endpoint <- args[4]
h <- args[5]; t <- args[6]; covs <- strsplit(args[7],",",fixed=TRUE)[[1]]
covs <- covs[nzchar(covs)]
time <- paste0(endpoint,"_time"); event <- paste0(endpoint,"_event")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
required <- c("patient_id","grade",time,event,h,t,covs)
stopifnot(all(required %in% names(tr)),all(required %in% names(va)))
stopifnot(!anyDuplicated(tr$patient_id),!anyDuplicated(va$patient_id),!any(tr$patient_id %in% va$patient_id))
# Inputs must be primary IDHmut astrocytoma or a separately curated subtype.
for(d in list(tr,va)){
  stopifnot(all(na.omit(d$grade)%in%c(2,3,4)),all(na.omit(d[[event]])%in%c(0,1)),all(na.omit(d[[time]])>0))
}
mu <- sapply(tr[,c(h,t),drop=FALSE],mean,na.rm=TRUE); sdv <- sapply(tr[,c(h,t),drop=FALSE],sd,na.rm=TRUE)
stopifnot(all(is.finite(sdv)&sdv>0))
for(k in c(h,t)){tr[[k]] <- (tr[[k]]-mu[k])/sdv[k];va[[k]] <- (va[[k]]-mu[k])/sdv[k]}
write.table(data.frame(score=names(mu),mean=mu,sd=sdv),file.path(out,"frozen_scaling.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
rows <- list(); status <- list(); performance <- list()
quotevar <- function(z) paste0("`",z,"`")
for(scope in c("G2","all_grade")){
  train <- if(scope=="G2") tr[tr$grade==2,] else tr
  valid <- if(scope=="G2") va[va$grade==2,] else va
  cols <- unique(c(time,event,h,t,covs,if(scope=="all_grade") "grade"))
  train <- train[complete.cases(train[,cols,drop=FALSE]),];valid <- valid[complete.cases(valid[,cols,drop=FALSE]),]
  # Same complete-case set for nested models; no outcome-derived cutoffs.
  baseline <- quotevar(covs)
  if(scope=="all_grade") baseline <- c(baseline,"factor(grade)")
  models <- list(M0=baseline,M1=c(baseline,quotevar(h)),M2=c(baseline,quotevar(t)),M3=c(baseline,quotevar(c(h,t))))
  fitted <- list()
  for(cohort in c("discovery","validation")){
    d <- if(cohort=="discovery") train else valid
    for(name in names(models)){
      key <- paste(scope,cohort,name,sep="|")
      rhs <- paste(models[[name]],collapse="+");if(!nzchar(rhs)) rhs <- "1"
      form <- as.formula(paste0("Surv(",quotevar(time),",",quotevar(event),")~",rhs))
      ncoef <- tryCatch(ncol(model.matrix(as.formula(paste("~",rhs)),d))-1,error=function(e) NA_integer_)
      ne <- sum(d[[event]])
      if(!is.finite(ncoef)||ne<max(10,10*ncoef)){
        status[[key]] <- data.frame(key=key,status="insufficient_events",n=nrow(d),events=ne);next
      }
      fit <- tryCatch(coxph(form,data=d,x=TRUE,model=TRUE),error=function(e) NULL)
      if(is.null(fit)||any(!is.finite(coef(fit)))){
        status[[key]] <- data.frame(key=key,status="fit_failed_or_singular",n=nrow(d),events=ne);next
      }
      sm <- summary(fit); ph <- tryCatch(cox.zph(fit)$table,error=function(e) NULL)
      if(length(coef(fit))){
        a <- sm$coefficients;b <- sm$conf.int
        rows[[key]] <- data.frame(cohort=cohort,grade_scope=scope,endpoint=endpoint,model=name,term=rownames(a),n=nrow(d),events=ne,HR=b[,1],CI_low=b[,3],CI_high=b[,4],p=a[,5],PH_p=if(is.null(ph)) NA_real_ else ph["GLOBAL","p"],C_index=unname(sm$concordance[1]))
      }
      status[[key]] <- data.frame(key=key,status="ok",n=nrow(d),events=ne)
      if(cohort=="discovery") fitted[[name]] <- fit
      if(cohort=="validation" && !is.null(fitted[[name]])){
        # Independent performance from discovery-fitted coefficients, not refit C-index.
        lp <- tryCatch(predict(fitted[[name]],newdata=d,type="lp"),error=function(e) NULL)
        if(!is.null(lp)){
          cc <- concordance(Surv(d[[time]],d[[event]])~lp,reverse=TRUE)
          performance[[key]] <- data.frame(grade_scope=scope,model=name,n=nrow(d),events=ne,frozen_C_index=cc$concordance,se=sqrt(cc$var))
        }
      }
    }
  }
}
if(length(rows)){
  z <- do.call(rbind,rows); z$q <- ave(z$p,interaction(z$cohort,z$grade_scope,z$model),FUN=function(x)p.adjust(x,"BH"))
  write.table(z,file.path(out,"survival_models.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
}
if(length(status))write.table(do.call(rbind,status),file.path(out,"survival_status.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
if(length(performance))write.table(do.call(rbind,performance),file.path(out,"frozen_validation_performance.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
