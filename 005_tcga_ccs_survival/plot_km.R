# Kaplan-Meier and log-rank using the R survival package.
library(survival)
out <- "005_tcga_ccs_survival"
d <- read.csv(file.path(out,"cohort.csv"))
cohorts <- list("TCGA LGG + GBM"=d, "TCGA IDH-mutant glioma"=subset(d,idh=="Mutant"))
colors <- c("#157680","#B64B36")

# Compute cohort-specific median splits without searching for a best cutoff.
results <- list()
png(file.path(out,"CCS_TCGA_KM.png"),width=1800,height=950,res=160)
layout(matrix(c(1,2,3,4),nrow=2,byrow=TRUE),heights=c(4,1))
fits <- list()
for (label in names(cohorts)) {
  x <- cohorts[[label]]
  cutoff <- median(x$ccs)
  x$group <- factor(ifelse(x$ccs > cutoff,"High","Low"),levels=c("Low","High"))
  km <- survfit(Surv(months,event)~group,data=x)
  lr <- survdiff(Surv(months,event)~group,data=x)
  p <- pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE)
  cox <- summary(coxph(Surv(months,event)~group,data=x))
  ci <- cox$conf.int[1,]
  counts <- table(x$group)
  results[[label]] <- data.frame(cohort=label,n=nrow(x),events=sum(x$event),
    expression_median=cutoff,low_n=counts[1],high_n=counts[2],p_logrank=p,
    hr=ci[1],hr_lower=ci[3],hr_upper=ci[4])
  # Display censoring marks, log-rank p and numbers at risk.
  ticks <- pretty(c(0,max(x$months)))
  fits[[label]] <- list(km=km,ticks=ticks)
  par(mar=c(4.6,4.8,3,1))
  plot(km,col=colors,lwd=2.5,mark.time=TRUE,conf.int=FALSE,xaxt="n",
       xlim=range(ticks),xlab="Overall survival (months)",ylab="Survival probability",
       main=label)
  axis(1,at=ticks)
  legend("topright",c(paste0("Low CCS (n=",counts[1],")"),
    paste0("High CCS (n=",counts[2],")"),paste("Log-rank p =",format.pval(p,digits=3))),
    col=c(colors,NA),lwd=c(2.5,2.5,NA),bty="n",cex=.85)
}
for (label in names(fits)) {
  f <- fits[[label]]
  risk <- matrix(summary(f$km,times=f$ticks,extend=TRUE)$n.risk,nrow=2,byrow=TRUE)
  par(mar=c(.5,4.8,1,1),xpd=NA)
  plot.new()
  plot.window(xlim=range(f$ticks),ylim=c(0,3))
  text(f$ticks[1],2.6,"At risk",pos=4,cex=.78)
  for (i in seq_len(nrow(risk))) text(f$ticks,2-i+.7,risk[i,],col=colors[i],cex=.75)
}
dev.off()
write.csv(do.call(rbind,results),file.path(out,"km_results.csv"),row.names=FALSE)
print(do.call(rbind,results))
