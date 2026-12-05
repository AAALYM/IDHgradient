param(
  [Parameter(Mandatory=$true)][string]$CountsRoot,
  [Parameter(Mandatory=$true)][string]$Python,
  [Parameter(Mandatory=$true)][string]$Rscript,
  [ValidateSet('trajectory','features','phenotype','genes','all')][string]$Section='all',
  [ValidateSet('all','primary')][string]$Scope='all',
  [string]$Tag='baseline',
  [string[]]$Lineages=@('Tumor','Myeloid','Oligodendrocytes')
)
$ErrorActionPreference='Stop'
$Here=$PSScriptRoot
$CountsRoot=(Resolve-Path $CountsRoot).Path
$Out=Join-Path $Here "results/$Tag/analysis_$Scope"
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
if($Section -in @('features','all')){
  if(Test-Path (Join-Path $Out 'features')){throw 'Existing feature output; use fresh Tag or archive output locally'}
  Run $Python @((Join-Path $Here 'patient_features.py'),'--counts-root',$CountsRoot,'--tag',$Tag,'--scope',$Scope,'--out',(Join-Path $Out 'features'))
  $regional=Join-Path $Out 'features/patient_region_program.tsv'
  if(Test-Path $regional){
    Run $Python @((Join-Path $Here 'regional_decomposition.py'),'--features',(Join-Path $Out 'features'),'--out',(Join-Path $Out 'integration'))
    Run $Rscript @((Join-Path $Here 'program_gam.R'),$regional,(Join-Path $Out 'integration'))
  }
}
if($Section -in @('phenotype','all')){
  if(Test-Path (Join-Path $Out 'phenotype')){throw 'Existing phenotype output'}
  Run $Python @((Join-Path $Here 'phenotype.py'),'--features',(Join-Path $Out 'features'),'--out',(Join-Path $Out 'phenotype'))
}
if($Section -in @('genes','all')){
  if(Test-Path (Join-Path $Out 'genes')){throw 'Existing gene output'}
  Run $Rscript @((Join-Path $Here 'phenotype_genes.R'),(Join-Path $Out 'features'),(Join-Path $Out 'phenotype'),(Join-Path $Out 'genes'))
}
