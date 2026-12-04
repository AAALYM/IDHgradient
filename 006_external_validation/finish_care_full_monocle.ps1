param(
    [ValidateSet('uncorrected', 'patient_adjusted')]
    [string]$Version = 'patient_adjusted'
)

# Select the saved fit and set up the shared R and Python runtimes.
$root = 'C:/VisiumHD/r/envs/niche006-seurat'
$env:Path = "$root/Library/bin;$root/Scripts;$env:Path"
$env:CARE_DDRTREE_LIB = 'C:/IDHgradient/006_external_validation/.R_native_blas'
$env:CARE_MONOCLE_VERSION = $Version
$r = "$root/lib/R/bin/x64/Rscript.exe"
$initial = '006_external_validation/care_monocle_author_compact'
$continued = '006_external_validation/care_monocle_author_full_converged'
if ($Version -eq 'uncorrected') {
    $initial = '006_external_validation/care_monocle_author_full_uncorrected'
    $continued = $initial
}
$out = $initial

# Continue the native fit if its final objective change exceeds DDRTree's tolerance.
& $r --vanilla -e '.libPaths(c(Sys.getenv("CARE_DDRTREE_LIB"),"003_trajectory/.Rlegacy","003_trajectory/.R",.libPaths())); suppressPackageStartupMessages(library(monocle)); d<-commandArgs(TRUE)[[1L]]; version<-Sys.getenv("CARE_MONOCLE_VERSION"); fit<-readRDS(file.path(d,paste0("monocle_",version,".rds"))); x<-fit@auxOrderingData[["DDRTree"]]$objective_vals; delta<-c(NA_real_,abs(diff(x))/abs(head(x,-1L))); write.csv(data.frame(iteration=seq_along(x),objective=x,relative_change=delta),file.path(d,"ddrtree_objective.csv"),row.names=FALSE); if(!isTRUE(tail(delta,1L)<formals(DDRTree::DDRTree)$tol)) quit(status=10L)' $initial
$stoppingStatus = $LASTEXITCODE
if ($stoppingStatus -eq 10) {
    $out = $continued
    & $r --vanilla '006_external_validation/continue_care_ddrtree.R' $initial $out
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
} elseif ($stoppingStatus -ne 0) {
    exit $stoppingStatus
}

# Apply the established Grade 2 root rule using exact low-memory ordering.
$env:CARE_PYTHON = 'C:/VisiumHD/analysis/.venv/Scripts/python.exe'
$env:CARE_SCALABLE_ORDER = 'true'
$env:CARE_EXPORT_ROOTED_PATHS = 'true'
& $r --vanilla '006_external_validation/order_care_monocle.R' $out
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }

# Draw all nuclei and summarize each rooted branch.
& $env:CARE_PYTHON '006_external_validation/summarize_care_rooted_paths.py' $out $Version
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& $r --vanilla '006_external_validation/annotate_care_branch_grades.R' $out
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
Write-Output "Completed full-cohort tree: $out"
