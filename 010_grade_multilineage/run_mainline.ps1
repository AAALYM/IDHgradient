param(
  [ValidateSet('prepare','trajectory','cnmf','grade','routes','enrichment','integration','all')]
  [string]$Section='all',
  [string[]]$Lineages=@('Tumor','Myeloid','Oligodendrocytes','Lymphocyte','B_cells'),
  [int]$Workers=8,
  [int]$Repeats=50,
  [string]$FitPython='',
  [string]$CnmfPython='',
  [string]$Rscript='',
  [string]$FgseaRscript=''
)
$ErrorActionPreference='Stop'
$root=Split-Path $PSScriptRoot -Parent
if (!$FitPython) {$FitPython=Join-Path $root '009_trajectory_robustness/.venv/Scripts/python.exe'}
if (!$CnmfPython) {$CnmfPython=Join-Path $root '007_cnmf_branch_grade/.venv/Scripts/python.exe'}
if (!$Rscript) {$Rscript='C:/VisiumHD/r/envs/seurat6/lib/R/bin/x64/Rscript.exe'}
if (!$FgseaRscript) {$FgseaRscript=$Rscript}
$env:R_LIBS_USER=Join-Path $root '009_trajectory_robustness/.R'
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
  if (Do-Step 'enrichment') {
    Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'enrichment.py'))
    Invoke-Step $FgseaRscript @((Join-Path $PSScriptRoot 'fgsea_grade.R'),$root)
  }
  if (Do-Step 'integration') {Invoke-Step $FitPython @((Join-Path $PSScriptRoot 'integrate.py'))}
} finally {Pop-Location}
