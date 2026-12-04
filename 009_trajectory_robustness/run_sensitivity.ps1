param(
    [Parameter(Mandatory)]
    [ValidateSet('loso','depth','caps','care')]
    [string]$Section
)

# Use the exact 009 runtimes and keep each sensitivity fit independently named.
$ErrorActionPreference = 'Stop'
$module = $PSScriptRoot
$run = Join-Path $module 'run_windows.ps1'
$python = Join-Path $module '.venv/Scripts/python.exe'
$capitalRoot = Join-Path $module '.capital-env'
$capitalPython = Join-Path $capitalRoot 'python.exe'
$rHost = 'C:/VisiumHD/r/envs/seurat6'
$result = Join-Path $module 'results'
$primary = Join-Path $result 'adjusted/pooled/pooled'
$unadjusted = Join-Path $result 'baseline/pooled/pooled'
$env:R_LIBS_USER = Join-Path $module '.R'
$env:NUMBA_CACHE_DIR = Join-Path $module '.runtime-cache/numba'
$env:MPLCONFIGDIR = Join-Path $module '.runtime-cache/matplotlib'
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:Path = "$(Join-Path $rHost 'lib/R/bin/x64');$(Join-Path $rHost 'Library/bin');$(Join-Path $capitalRoot 'Library/bin');$env:Path"

if ($Section -eq 'loso') {
    # Remove each patient before preparing the corrected reference.
    & $run --stage fit --scope loso --adjust --tag loso_adjusted
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $run --stage capital --tag baseline --all-pairs --loso-reference-tag loso_adjusted
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $python "$module/loso_paths.py" $primary "$result/loso_adjusted/loso" "$result/loso_adjusted/shared_cell_paths.csv"
    exit $LASTEXITCODE
}

if ($Section -eq 'depth') {
    # Paired thinning uses identical membership and the audit-derived depth.
    $depth = (Get-Content "$result/baseline/depth_plan.json" -Raw | ConvertFrom-Json).depth
    & $run --stage fit --scope pooled --adjust --depth $depth --no-thin --tag depth_control
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $run --stage fit --scope pooled --adjust --depth $depth --tag depth_thinned
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $python "$module/sensitivity_summary.py" "$result/depth_control/pooled/pooled" "$result/depth_thinned/pooled/pooled" --paired-depth --output "$result/depth_thinned/path_retention.csv"
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $run --stage fit --scope pooled --adjust --cnv-only --tag cnv_supported
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $run --stage fit --scope pooled --adjust --alternate-root --tag alternate_root
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $run --stage fit --scope pooled --adjust --hvg frozen --tag frozen_ordering_panel
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $python "$module/sensitivity_summary.py" $primary "$result/cnv_supported/pooled/pooled" "$result/alternate_root/pooled/pooled" "$result/frozen_ordering_panel/pooled/pooled" --output "$result/cnv_supported/other_path_retention.csv"
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    & $python "$module/depth_controls.py" $primary "$result/exact_depth_reference"
    if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    # Evaluate the two below-threshold cases at the existing kNN feasibility bound.
    $small = @(Import-Csv "$result/baseline/audit.csv" | Where-Object {
        $_.group -eq 'patient' -and [int]$_.n -lt 100
    } | ForEach-Object patient)
    if ($small.Count) {
        & $run --stage fit --scope individual --patients @small --small-cell-sensitivity --tag small_cell_sensitivity
    }
    exit $LASTEXITCODE
}

if ($Section -eq 'caps') {
    # Both adjustments and the cap/seed grid are prescribed in METHODS.md.
    foreach ($tag in @('raw','adjusted')) {
        $adjustment = @()
        $reference = $unadjusted
        if ($tag -eq 'adjusted') {
            $adjustment = @('--adjust')
            $reference = $primary
        }
        $fits = @()
        foreach ($cap in @(500,1000,2000)) {
            foreach ($seed in 1..10) {
                $fitTag = "cap_${tag}_${cap}_seed_${seed}"
                & $run --stage fit --scope pooled --cap $cap --seed $seed --tag $fitTag --omit-scanpy-embeddings @adjustment
                if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
                $fits += "$result/$fitTag/pooled/pooled"
            }
        }
        & $python "$module/sensitivity_summary.py" $reference @fits --output "$result/cap_${tag}_path_retention.csv"
        if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
    }
    exit 0
}

# CARE is reconstructed out of cohort, then compared across repeated specimens
# and independently aligned to the already fitted discovery reference.
& $run --stage fit --scope care --tag care
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $run --stage capital --scope care --all-pairs --tag care
if ($LASTEXITCODE -ne 0) {exit $LASTEXITCODE}
& $capitalPython "$module/care_summary.py" "$result/care" "$result/care/summary" --reference $primary
exit $LASTEXITCODE
