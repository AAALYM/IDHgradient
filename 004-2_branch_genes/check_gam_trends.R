# 读取重点候选和主分析区间，复用同一棵树及拟时序。
.libPaths(c("004-1_branch_proteomics/.R","003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(monocle))
suppressPackageStartupMessages(library(tradeSeq))
out <- "004-2_branch_genes/gam_trends"
focus <- c("CCS","CTSL","APOE","MTSS2","ALOX5AP")
segments <- read.csv(file.path(out,"directional_intervals.csv"))
segments <- segments[segments$gene %in% focus,]
cells <- read.csv("004-2_branch_genes/branch_cell_inputs.csv",row.names=1)
qc <- read.csv("003_trajectory/cells.csv",row.names=1)
cds <- readRDS("003_2_trajectory/monocle_ddrtree.rds")
counts <- Biobase::exprs(cds)[unique(segments$gene),rownames(cells),drop=FALSE]
rm(cds)
k_table <- read.csv("004-2_branch_genes/evaluateK_summary.csv")
k <- k_table$knots[which.min(k_table$mean_AIC)]
branches <- c("Leaf 70","Leaf 102")

# 分别逐一留出患者及限制为 CNV 支持细胞后，重拟合相同规格的 GAM。
subsets <- lapply(sort(unique(cells$patient)),function(patient) cells$patient != patient)
names(subsets) <- paste0("without_",sort(unique(cells$patient)))
subsets[["CNV_supported"]] <- qc[rownames(cells),"malignancy_002"] == "malignant_CNV_supported"
rows <- lapply(names(subsets),function(label) {
  keep <- subsets[[label]]
  obs <- cells[keep,]
  weights <- as.matrix(obs[,c("Leaf70","Leaf102")])
  times <- matrix(obs$pseudotime,nrow=nrow(obs),ncol=ncol(weights),dimnames=dimnames(weights))
  for (i in seq_len(ncol(weights))) times[weights[,i]==0,i] <- max(times[weights[,i]>0,i])
  patient <- factor(obs$patient)
  patient_design <- model.matrix(~patient)[,-1,drop=FALSE]
  depth <- log(qc[rownames(obs),"total_counts"])
  set.seed(8)
  models <- fitGAM(counts[,rownames(obs),drop=FALSE],pseudotime=times,cellWeights=weights,
    U=patient_design,offset=depth,nknots=k,sce=FALSE,verbose=FALSE)
  names(models) <- rownames(counts)

  # 在子集仍有细胞支持的区间计算净变化方向，并报告实际边界。
  result <- segments
  result$subset <- label
  result$subset_start <- result$subset_end <- result$subset_net_log2_change <- NA_real_
  for (j in seq_len(nrow(result))) {
    model <- models[[result$gene[j]]]
    i <- match(result$branch[j],branches)
    observed <- obs$pseudotime[obs$branch == branches[i]]
    if (!inherits(model,"gam") || !isTRUE(model$converged) || !length(observed)) next
    limits <- c(max(result$start[j],min(observed)),min(result$end[j],max(observed)))
    if (diff(limits) <= 0) next
    new_data <- model$model[rep(1L,length(limits)),,drop=FALSE]
    attr(new_data,"terms") <- NULL
    new_data$offset <- new_data[["offset(offset)"]]
    new_data[["offset(offset)"]] <- NULL
    for (b in seq_along(branches)) new_data[[paste0("l",b)]] <- as.integer(i == b)
    new_data[[paste0("t",i)]] <- limits
    values <- predict(model,newdata=new_data,type="terms")[,model$smooth[[i]]$label]
    result[j,c("subset_start","subset_end","subset_net_log2_change")] <-
      c(limits,diff(values)/log(2))
  }
  message("Sensitivity fitted: ",label)
  result
})
write.csv(do.call(rbind,rows),file.path(out,"focus_patient_sensitivity.csv"),row.names=FALSE)
