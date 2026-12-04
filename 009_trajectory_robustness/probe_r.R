# Inspect dependency versions in the established Conda runtime.
packages <- c("monocle3", "Matrix", "igraph", "ggplot2", "BPCells", "batchelor", "ggrastr", "remotes", "BiocManager")
for (package in packages) {
  if (requireNamespace(package, quietly = TRUE)) print(c(package, as.character(packageVersion(package))))
  else print(c(package, "missing"))
}
