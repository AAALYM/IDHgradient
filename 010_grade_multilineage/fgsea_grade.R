# Independent preranked GSEA for each available RNA, trajectory, and protein ranking.
suppressPackageStartupMessages(library(fgsea))
# Use the official BiocParallel socket backend on Windows; cap workers at four or available physical cores.
physical_cores <- parallel::detectCores(logical = FALSE)
if (is.na(physical_cores) || physical_cores < 1L) physical_cores <- 1L
parallel_backend <- BiocParallel::SnowParam(
  workers = min(4L, physical_cores),
  type = "SOCK", RNGseed = 42L, progressbar = FALSE
)
args <- commandArgs(trailingOnly=TRUE)
root <- if(length(args)) normalizePath(args[1]) else getwd()
out <- file.path(root,"010_grade_multilineage","results","enrichment")
lib <- read.csv(file.path(out,"libraries.csv"),stringsAsFactors=FALSE)
lib <- lib[tolower(as.character(lib$available))=="true",]
if (!nrow(lib)) stop("No local GMT libraries available")
ranks <- list.files(file.path(out,"ranks"),pattern="\\.tsv$",full.names=TRUE)
dest <- file.path(out,"gsea"); dir.create(dest,showWarnings=FALSE)
for (f in ranks) {
  x <- read.delim(f,stringsAsFactors=FALSE)
  if (anyDuplicated(x$gene)) stop("Duplicate ranks: ",f)
  stat <- setNames(x$score,x$gene)
  stat <- sort(stat[is.finite(stat)],decreasing=TRUE)
  if(length(stat)<30 || length(unique(stat))<2) next
  for (i in seq_len(nrow(lib))) {
    target <- file.path(dest,paste0(tools::file_path_sans_ext(basename(f)),"__",lib$library[i],".csv"))
    if (file.exists(target)) next
    set.seed(42)
    p <- gmtPathways(lib$path[i])
    y <- fgseaMultilevel(pathways=p,stats=stat,minSize=15,maxSize=500,eps=0,
                         BPPARAM=parallel_backend)
    y$leadingEdge <- vapply(y$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
    y$library <- lib$library[i]
    write.csv(as.data.frame(y),target,row.names=FALSE)
  }
}
BiocParallel::bpstop(parallel_backend)
capture.output(sessionInfo(),file=file.path(out,"fgsea_sessionInfo.txt"))
