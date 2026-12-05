param(
  [Parameter(Mandatory=$true)][string]$CountsRoot,
  [Parameter(Mandatory=$true)][string]$Python,
  [Parameter(Mandatory=$true)][string]$Rscript,
  [ValidateSet('trajectory','plots','features','dynamic','phenotype','genes','all')][string]$Section='all',
  [ValidateSet('all','primary')][string]$Scope='all',
  [string]$Tag='baseline',
  [string[]]$Lineages=@('Tumor','Myeloid','Oligodendrocytes')
)
$ErrorActionPreference='Stop'
$Here=$PSScriptRoot
$CountsRoot=(Resolve-Path $CountsRoot).Path
$Out=Join-Path $Here "results/$Tag/analysis_$Scope"

# Pin the 011 run to the already-installed workstation Python and R runtimes.
$Runtime=& $Python (Join-Path $Here 'runtime_paths.py') | ConvertFrom-Json
if($LASTEXITCODE -ne 0){throw 'Could not resolve the configured 011 runtime paths'}
if((Resolve-Path $Python).Path -ine $Runtime.python_executable.path){throw 'Python path does not match the pinned 011 environment'}
if((Resolve-Path $Rscript).Path -ine $Runtime.rscript.path){throw 'Rscript path does not match the pinned 011 environment'}
$RHome=$Runtime.r_home.path
$RPrefix=Split-Path (Split-Path $RHome -Parent) -Parent
$RTemp=$Runtime.r_temp_root.path
$env:IDHGRADIENT_DATA_ROOT=$Runtime.project_root.path
$env:R_HOME=$RHome
$env:R_ARCH='/x64'
$env:R_LIBS_USER=$Runtime.r_library.path
$env:R_LIBS=$Runtime.r_local_library.path
$env:TEMP=$RTemp
$env:TMP=$RTemp
$env:TMPDIR=$RTemp
$env:MAMBA_ROOT_PREFIX=$Runtime.mamba_root.path
$env:CONDA_PKGS_DIRS=$Runtime.mamba_cache.path
$env:PATH="$RHome\bin\x64;$RHome\bin;$RPrefix\Library\bin;$RPrefix\Scripts;$RPrefix\bin;$env:PATH"

# Run R in its writable environment temp area, then copy only its outputs back.
function RunRExchange([string]$ScriptPath,[string[]]$LeadingArgs,[string[]]$TrailingArgs,[string]$OutputPath,[string]$Name) {
  $Exchange=Join-Path $RTemp "011_r_output_${Tag}_${Name}"
  if(Test-Path $Exchange){throw "Existing R exchange directory $Exchange"}
  New-Item -ItemType Directory -Path $Exchange | Out-Null
  try {
    $Args=@($ScriptPath)+$LeadingArgs+@($Exchange)+$TrailingArgs
    Run $Rscript $Args
    New-Item -ItemType Directory -Path $OutputPath -Force | Out-Null
    foreach($File in Get-ChildItem $Exchange -File){
      $Destination=Join-Path $OutputPath $File.Name
      if(Test-Path $Destination){throw "Refusing to overwrite R result $Destination"}
      Copy-Item -LiteralPath $File.FullName -Destination $Destination
    }
  } finally {
    Remove-Item -LiteralPath $Exchange -Recurse -Force -ErrorAction SilentlyContinue
  }
}
function Run([string]$Exe,[string[]]$ArgList) {
  & $Exe @ArgList
  if($LASTEXITCODE -ne 0){throw "Failed: $Exe $ArgList"}
}
if($Section -in @('trajectory','all')){
  foreach($l in $Lineages){
    foreach($adjust in @($false,$true)){
      $mode=if($adjust){'trajectory_adjusted'}else{'trajectory_raw'}
      $fit=Join-Path $Here "results/$Tag/$l/$mode"
      if(Test-Path $fit){throw "Existing fit $fit; use a new Tag or -Section features"}
      $cmd=@((Join-Path $Here 'trajectory_grade_blind.py'),'--lineage',$l,'--counts-root',$CountsRoot,'--tag',$Tag,'--rscript',$Rscript)
      if($adjust){$cmd+='--adjust'}
      Run $Python $cmd
    }
  }
}
if($Section -in @('plots','all')){
  foreach($l in $Lineages){
    foreach($mode in @('trajectory_raw','trajectory_adjusted')){
      $fit=Join-Path $Here "results/$Tag/$l/$mode"
      if(!(Test-Path (Join-Path $fit 'monocle3_cells.csv'))){Write-Warning "Missing Monocle3 fit: $fit";continue}
      $kind='both'
      if(!(Test-Path (Join-Path $fit 'monocle3_umap.csv')) -or !(Test-Path (Join-Path $fit 'monocle3_node_coordinates.csv'))){
        Write-Warning "Actual Monocle3 geometry missing at $fit; produce Fig5F only. Export matching CDS or refit to a new Tag for Fig5B."
        $kind='5f'
      }
      $plotout=Join-Path $fit "fig5_v1_$kind"
      if(Test-Path $plotout){Write-Warning "Existing plot directory $plotout; no overwrite";continue}
      Run $Python @((Join-Path $Here 'plot_trajectory_fig5b.py'),'--fit',$fit,'--counts-root',$CountsRoot,'--lineage',$l,'--out',$plotout,'--kind',$kind)
    }
  }
}
if($Section -in @('features','all')){
  if(Test-Path (Join-Path $Out 'features')){throw 'Existing feature output; use fresh Tag or archive output locally'}
  Run $Python @((Join-Path $Here 'patient_features.py'),'--counts-root',$CountsRoot,'--tag',$Tag,'--scope',$Scope,'--out',(Join-Path $Out 'features'))
  $regional=Join-Path $Out 'features/patient_region_program.tsv'
  if(Test-Path $regional){
    Run $Python @((Join-Path $Here 'regional_decomposition.py'),'--features',(Join-Path $Out 'features'),'--out',(Join-Path $Out 'integration'))
    RunRExchange (Join-Path $Here 'program_gam.R') @($regional) @() (Join-Path $Out 'integration') 'program_gam'
  }
}
# New discovery stage: existing Grade-blind fits, no re-fitting or HPS dependency.
if($Section -in @('dynamic','all')){
  $dyn=Join-Path $Out 'dynamic_genes'
  if(Test-Path $dyn){throw "Existing dynamic output $dyn; archive locally before rerun"}
  Run $Python (@((Join-Path $Here 'trajectory_genes.py'),'--counts-root',$CountsRoot,'--tag',$Tag,'--scope',$Scope,'--out',$dyn,'--lineages')+$Lineages)
  $protein=Join-Path (Split-Path $Here -Parent) '010_grade_multilineage/reports/external_validation/pxd056311_grade_comparison.csv'
  $argsEvidence=@((Join-Path $Here 'dynamic_gene_evidence.py'),'--dynamic',$dyn,'--counts-root',$CountsRoot,'--out',(Join-Path $dyn 'evidence'))
  if(Test-Path $protein){$argsEvidence+=@('--protein',$protein)}
  Run $Python $argsEvidence
}
if($Section -in @('phenotype','all')){
  if(Test-Path (Join-Path $Out 'phenotype')){throw 'Existing phenotype output'}
  Run $Python @((Join-Path $Here 'phenotype.py'),'--features',(Join-Path $Out 'features'),'--out',(Join-Path $Out 'phenotype'))
}
if($Section -in @('genes','all')){
  if(Test-Path (Join-Path $Out 'genes')){throw 'Existing gene output'}
  RunRExchange (Join-Path $Here 'phenotype_genes.R') @((Join-Path $Out 'features'),(Join-Path $Out 'phenotype')) @() (Join-Path $Out 'genes') 'phenotype_genes'
}
