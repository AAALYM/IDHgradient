# Resolve CRAN, Bioconductor and upstream R-universe Windows binaries.
options(repos = c(CRAN = "https://cloud.r-project.org"), pkgType = "win.binary")
install.packages("BiocManager", lib = Sys.getenv("R_LIBS_USER"))
repos <- c(
  monocle = "https://blaserlab.r-universe.dev",
  BPCells = "https://bnprks.r-universe.dev",
  BiocManager::repositories()
)
install.packages(c("BPCells", "monocle3"), lib = Sys.getenv("R_LIBS_USER"), repos = repos)
# Confirm actual namespace loading and record runtime package versions.
suppressPackageStartupMessages(library(monocle3))
writeLines(trimws(capture.output(sessionInfo()), which = "right"),
           "009_trajectory_robustness/R-sessionInfo.txt")
