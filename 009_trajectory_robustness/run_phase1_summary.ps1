# Summarize only after every preregistered baseline patient has a fit status.
$ErrorActionPreference = 'Stop'
$module = $PSScriptRoot
$base = Join-Path $module 'results/baseline'
$corrected = Join-Path $module 'results/adjusted'
$launch = Join-Path $module 'run_windows.ps1'
$audit = @(Import-Csv "$base/audit.csv" | Where-Object group -eq 'patient')
foreach ($sample in $audit) {
    if (!(Test-Path -LiteralPath "$base/individual/$($sample.patient)/status.json")) {
        throw "Missing baseline patient outcome for $($sample.patient)"
    }
}
foreach ($tagFolder in @($base, $corrected)) {
    if (!(Test-Path -LiteralPath "$tagFolder/pooled/pooled/status.json")) {
        throw "Missing full-cohort outcome in $tagFolder"
    }
}

# Run the preregistered topology comparisons.
foreach ($tree in @('native', 'm3', 'euclidean')) {
    & $launch --stage capital --tag baseline --tree $tree --all-pairs --resume
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
# DPT/DTW requires at least one actual paired leaf. Among these pairs, rank
# by the lesser cell count, then the lesser nUMI Q10, without expression scores.
$patients = @{}
foreach ($row in $audit) { $patients[$row.patient] = $row }
$usable = @(Import-Csv "$base/capital_native/latest_batch_summary.csv" | Where-Object {
    $_.status -eq 'ok' -and [int]$_.paired_leaf_paths -gt 0
} | Sort-Object @{Expression={
    [Math]::Min([int]$patients[$_.patient_a].n,[int]$patients[$_.patient_b].n)
};Descending=$true}, @{Expression={
    [Math]::Min([double]$patients[$_.patient_a].umi_q10,[double]$patients[$_.patient_b].umi_q10)
};Descending=$true}, patient_a, patient_b)
$representatives = @()
if ($usable.Count) {
    $representatives = @($usable[0].patient_a, $usable[0].patient_b)
    & $launch --stage capital --tag baseline --tree native --pairs @representatives --dtw --resume
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}

# Generate patient-level summaries and representative visualizations.
$python = Join-Path $module '.venv/Scripts/python.exe'
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:MPLCONFIGDIR = Join-Path $module '.runtime-cache/matplotlib'
foreach ($tag in @('baseline','adjusted')) {
    & $python "$module/summarize.py" --tag $tag
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
foreach ($tree in @('native','m3','euclidean')) {
    & $python "$module/path_support.py" "$base/capital_$tree" "$base/path_support_$tree"
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
$individual = @(Get-ChildItem "$base/individual" -Directory | ForEach-Object FullName)
& $python "$module/cross_algorithm_paths.py" @individual --output "$base/within_patient_paths.csv"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& $python "$module/cross_algorithm_paths.py" "$base/pooled/pooled" --output "$base/pooled_within_patient_paths.csv"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
& $python "$module/cross_algorithm_paths.py" "$corrected/pooled/pooled" --output "$corrected/within_patient_paths.csv"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
$pair = if ($representatives.Count) { Join-Path "$base/capital_native_dtw" ($representatives -join '__') }
if ($pair -and (Test-Path -LiteralPath "$pair/paths.csv")) {
    & $python "$module/plot_path_trends.py" $pair @representatives
    if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
