# Independent preranked GSEA for each available RNA, trajectory, and protein ranking.
suppressPackageStartupMessages(library(fgsea))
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
    set.seed(42)
    p <- gmtPathways(lib$path[i])
    y <- fgseaMultilevel(pathways=p,stats=stat,minSize=15,maxSize=500,eps=0)
    y$leadingEdge <- vapply(y$leadingEdge,paste,collapse=";",FUN.VALUE=character(1))
    y$library <- lib$library[i]
    write.csv(as.data.frame(y),file.path(dest,paste0(tools::file_path_sans_ext(basename(f)),"__",lib$library[i],".csv")),row.names=FALSE)
  }
}
capture.output(sessionInfo(),file=file.path(out,"fgsea_sessionInfo.txt"))
