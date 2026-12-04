param([int]$Workers = 1, [string[]]$Patients)

# Reuse the local R, igraph, and exact Euclidean MST runtimes from CGGA/CARE.
$runtime = 'C:/VisiumHD/r/envs/niche006-seurat'
$env:Path = "$runtime/Library/bin;$runtime/Scripts;$env:Path"
# Use the existing native DDRTree sources linked to Eigen BLAS for matrix products.
$env:LOSO_DDRTREE_LIB = Join-Path $PSScriptRoot '../../006_external_validation/.R_native_blas'
$env:CARE_PYTHON = 'C:/VisiumHD/analysis/.venv/Scripts/python.exe'
$rscript = "$runtime/lib/R/bin/x64/Rscript.exe"
$project = (Resolve-Path (Join-Path $PSScriptRoot '../..')).Path
$reference = Join-Path $project '003_2_trajectory/monocle_path_segments.csv'
if (!$Patients) {
    $Patients = @(Import-Csv $reference | Group-Object patient |
        Sort-Object Count -Descending | Select-Object -ExpandProperty Name)
}
# Reuse the reference ordering and the native backend replay when available.
$Patients = @('reference', 'reference_refit') + $Patients
# Write one log and one independent set of results per left-out patient.
$Patients | ForEach-Object -ThrottleLimit $Workers -Parallel {
    Set-Location $using:project
    $fold = $_
    if ((Test-Path "003_2_trajectory/loso/$fold/patient_weighted_root.csv") -and
        (Select-String "003_2_trajectory/loso/$fold.log" -SimpleMatch 'LOSO ordering complete:')) {
        return
    }
    & $using:rscript --vanilla '003_2_trajectory/loso/fit_fold.R' $fold *> "003_2_trajectory/loso/$fold.log"
    [pscustomobject]@{ Patient = $fold; ExitCode = $LASTEXITCODE }
}


