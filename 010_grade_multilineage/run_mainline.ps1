param(
  [ValidateSet('prepare','trajectory','cnmf','grade','routes','gam','enrichment','integration','external','plots','archive','all')]
  [string]$Section='all',
  [string[]]$Lineages=@('Tumor','Myeloid','Oligodendrocytes','Lymphocyte','B_cells'),
  [int]$Workers=8,
  [int]$Repeats=50,
  [string]$FitPython='',
  [string]$CnmfPython='',
  [string]$Rscript='',
  [string]$FgseaRscript='',
  [string]$DataRoot=''
)
$ErrorActionPreference='Stop'
$root=Split-Path $PSScriptRoot -Parent
# Use the checkout for code and results, and the parent workspace for large local inputs when needed.
if (!$DataRoot) {
  $DataRoot=$root
  if (!(Test-Path (Join-Path $DataRoot '001_qc/merged_seurat.h5ad')) -and (Test-Path (Join-Path (Split-Path $root -Parent) '001_qc/merged_seurat.h5ad'))) {
    $DataRoot=Split-Path $root -Parent
  }
}
$DataRoot=(Resolve-Path $DataRoot).Path
if (!$FitPython) {$FitPython=Join-Path $DataRoot '009_trajectory_robustness/.venv/Scripts/python.exe'}
if (!$CnmfPython) {$CnmfPython=Join-Path $DataRoot '007_cnmf_branch_grade/.venv/Scripts/python.exe'}
if (!$Rscript) {$Rscript='C:/VisiumHD/r/envs/seurat6/lib/R/bin/x64/Rscript.exe'}
if (!$FgseaRscript) {$FgseaRscript=$Rscript}
# Keep all local inputs and reusable environments outside the branch checkout.
$env:IDHGRADIENT_DATA_ROOT=$DataRoot
$env:R_LIBS_USER=Join-Path $DataRoot '009_trajectory_robustness/.R'
$env:Path="C:/VisiumHD/r/envs/seurat6/lib/R/bin/x64;C:/VisiumHD/r/envs/seurat6/Library/bin;C:/VisiumHD/r/envs/seurat6/Scripts;$env:Path"
$env:PYTHONDONTWRITEBYTECODE='1'
$env:MPLBACKEND='Agg'
function Invoke-Step([string]$Exe,[string[]]$Arguments) {
  Write-Host "$Exe $($Arguments -join ' ')"
  & $Exe @Arguments
  if ($LASTEXITCODE -ne 0) {throw "Step failed (exit $LASTEXITCODE): $($Arguments -join ' ')"}
}
function Do-Step([string]$Name) {return ($Section -eq $Name -or $Section -eq 'all')}
Push-Location $root
try {
  if (Do-Step 'prepare') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'prepare.py'))}
  if (Do-Step 'trajectory') {
    foreach ($lineage in $Lineages) {
      foreach ($mode in @('raw','adjusted')) {
        $argv=@((Join-Path $PSScriptRoot 'trajectory.py'),'--lineage',$lineage,'--rscript',$Rscript)
        if ($mode -eq 'adjusted') {$argv+='--adjust'}
        try {Invoke-Step $FitPython $argv} catch {Write-Warning "$lineage $mode : $_"}
      }
    }
  }
  if (Do-Step 'cnmf') {
    foreach ($lineage in $Lineages) {
      try {Invoke-Step $CnmfPython @((Join-Path $PSScriptRoot 'cnmf_lineage.py'),'--lineage',$lineage,'--workers',"$Workers",'--repeats',"$Repeats")} catch {Write-Warning "$lineage cNMF : $_"}
    }
  }
  if (Do-Step 'grade') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'grade_analysis.py'))}
  if (Do-Step 'routes') {
    foreach ($lineage in $Lineages) {
      try {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'route_analysis.py'),'--lineage',$lineage)} catch {Write-Warning "$lineage routes : $_"}
    }
  }
  if (Do-Step 'gam') {Invoke-Step $Rscript @((Join-Path $PSScriptRoot 'gam_usage.R'),$root)}
  if (Do-Step 'enrichment') {
    Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'enrichment.py'))
    Invoke-Step $FgseaRscript @((Join-Path $PSScriptRoot 'fgsea_grade.R'),$root)
  }
  if (Do-Step 'integration') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'integrate.py'))}
  if (Do-Step 'external') {Invoke-Step $CnmfPython @((Join-Path $PSScriptRoot 'external_validate.py'))}
  if (Do-Step 'plots') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'visualize_results.py'))}
  if (Do-Step 'archive') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'archive_results.py'))}
} finally {Pop-Location}
