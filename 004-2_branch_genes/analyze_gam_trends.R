# 加载 004-2 的模型环境与 gratia 官方二进制包。
.libPaths(c("004-2_branch_genes/.R","004-1_branch_proteomics/.R",
            "003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths()))
suppressPackageStartupMessages(library(tradeSeq))
suppressPackageStartupMessages(library(gratia))
suppressPackageStartupMessages(library(ggplot2))
# Optionally read a separate run with its own terminal branches and fork times.
args <- commandArgs(trailingOnly=TRUE)
out <- if (length(args)) args[[1L]] else "004-2_branch_genes/gam_trends"
fit <- readRDS(file.path(out,"models.rds"))
cells <- read.csv(if (length(args)) file.path(out,"branch_cell_inputs.csv")
                  else "004-2_branch_genes/branch_cell_inputs.csv")
branches <- if (length(args)) names(fit$fork_time) else c("Leaf 70","Leaf 102")

# 对每条分支的基因关联检验分别进行 BH 校正。
association <- as.data.frame(associationTest(fit$models,global=FALSE,lineages=TRUE))
for (column in grep("^pvalue",names(association),value=TRUE)) {
  association[[paste0(column,"_BH")]] <- p.adjust(association[[column]],"BH")
}
association$gene <- rownames(association)
write.csv(association,file.path(out,"within_lineage_association.csv"),row.names=FALSE)

# Use the same tradeSeq contrasts for an external run. The early window must
# follow all relevant splits and fit inside the shortest observed lineage.
if (length(args)) {
  model <- fit$models[[1L]]
  knots <- model$smooth[[1L]]$xp
  lower <- which(knots >= max(fit$fork_time))[1L]
  endpoints <- tapply(cells$pseudotime, cells$branch, max)[branches]
  available <- !is.na(lower) && lower < length(knots) &&
    knots[lower + 1L] <= min(endpoints)
  tests <- list(end=diffEndTest(fit$models), pattern=patternTest(fit$models))
  if (available) {
    tests$early <- earlyDETest(fit$models,knots=c(lower,lower+1L))
  }
  write.csv(data.frame(branch=branches,fork_time=fit$fork_time,end=endpoints,
                       common_early_window=available),file.path(out,"early_window.csv"),row.names=FALSE)
  for (name in names(tests)) {
    write.csv(tests[[name]], file.path(out,paste0("tradeseq_",name,".csv")))
  }
}

# 只在分岔后、该分支实际观察到细胞的拟时序范围内计算导数。
# 网格点数、置信水平和模拟次数沿用 gratia 官方默认值。
grid_n <- formals(utils::getS3method("derivatives","gam"))$n
set.seed(8)
all_curves <- list()
all_segments <- list()
for (gene in names(fit$models)) {
  model <- fit$models[[gene]]
  for (i in seq_along(branches)) {
    branch <- branches[i]
    term <- model$smooth[[i]]$label
    fork <- if (length(args)) fit$fork_time[[branch]] else fit$fork_time
    observed <- cells$pseudotime[cells$branch == branch & cells$pseudotime >= fork]
    bounds <- range(observed)
    grid <- seq(bounds[1],bounds[2],length.out=grid_n)
    new_data <- model$model[rep(1L,length(grid)),,drop=FALSE]
    attr(new_data,"terms") <- NULL
    new_data$offset <- new_data[["offset(offset)"]]
    new_data[["offset(offset)"]] <- NULL
    new_data$U <- I(new_data$U)
    # 目标分支的 by 指示恒为 1。导数预测副本移除这一乘数，
    # 使 gratia 只对目标平滑的拟时序求导，保留原系数和协方差。
    for (j in seq_along(branches)) new_data[[paste0("l",j)]] <- as.integer(i == j)
    new_data[[paste0("t",i)]] <- grid
    evaluation <- model
    evaluation$smooth[[i]]$by <- "NA"
    derivative <- gratia::derivatives(evaluation,select=term,data=new_data,
                                      type="central",interval="simultaneous")
    smooth <- predict(model,newdata=new_data,type="terms")[,term]
    direction <- ifelse(derivative$.lower_ci > 0,"up",
                       ifelse(derivative$.upper_ci < 0,"down","uncertain"))
    key <- paste(gene,branch)
    all_curves[[key]] <- data.frame(gene,branch,pseudotime=grid,smooth_log=smooth,
      slope=derivative$.derivative,lower=derivative$.lower_ci,upper=derivative$.upper_ci,direction)

    # 将相邻且同向的网格点合成区间，保留长度和净变化供排序。
    runs <- rle(direction)
    ends <- cumsum(runs$lengths)
    starts <- ends - runs$lengths + 1L
    keep <- runs$values != "uncertain" & ends > starts
    if (any(keep)) {
      start <- starts[keep]
      end <- ends[keep]
      all_segments[[key]] <- data.frame(gene,branch,direction=runs$values[keep],
        start=grid[start],end=grid[end],fraction=(grid[end]-grid[start])/diff(bounds),
        net_log2_change=(smooth[end]-smooth[start])/log(2))
    }
  }
}
curves <- do.call(rbind,all_curves)
segments <- do.call(rbind,all_segments)
write.csv(curves,file.path(out,"derivative_grid.csv"),row.names=FALSE)
write.csv(segments,file.path(out,"directional_intervals.csv"),row.names=FALSE)

# 展示此前指定候选的导数及同时置信带。
focus <- c("CCS","CTSL","APOE","MTSS2","ALOX5AP")
palette <- c(up="#A43C30",down="#275F9A",uncertain="#777777")
for (target in focus) {
  data <- curves[curves$gene == target,]
  if (!nrow(data)) next
  slopes <- ggplot(data,aes(pseudotime,slope)) +
    geom_ribbon(aes(ymin=lower,ymax=upper),fill="#DCE4ED") +
    geom_hline(yintercept=0,linetype="dashed",colour="#555555") +
    geom_line(colour="#333333") +
    geom_point(aes(colour=direction),size=1) +
    scale_colour_manual(values=palette,name="GAM trend") +
    facet_wrap(~branch,scales="free_x") +
    labs(x="Pseudotime after bifurcation",y="Slope") +
    theme_bw() + theme(legend.position="bottom")
  expression <- ggplot(data,aes(pseudotime,smooth_log)) +
    geom_line(colour="#333333") +
    geom_point(aes(colour=direction),size=1,show.legend=FALSE) +
    scale_colour_manual(values=palette) +
    facet_wrap(~branch,scales="free_x") +
    labs(title=target,x=NULL,y="Smooth log expression") + theme_bw()
  plot <- patchwork::wrap_plots(expression,slopes,ncol=1)
  ggsave(file.path(out,paste0(target,"_derivative.png")),plot,width=8,height=6,dpi=160)
}
message("Derivative analysis complete. gratia ",packageVersion("gratia"))
