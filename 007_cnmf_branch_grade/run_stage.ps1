# Use the project's isolated cNMF runtime and write caches inside this run.
param(
    [Parameter(Mandatory=$true)]
    [ValidateSet('main','repeat','loo','select','analysis','recovery')]
    [string]$Stage,
    [int]$Workers = 8,
    [int]$Shard = 0,
    [int]$Shards = 1
)
$ErrorActionPreference = 'Stop'
$env:PYTHONUNBUFFERED = '1'
$env:PYTHONUTF8 = '1'
$env:NUMBA_CACHE_DIR = Join-Path $PSScriptRoot 'numba_cache'
$runtime = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
if ($Stage -in @('main','repeat','loo')) {
    & $runtime (Join-Path $PSScriptRoot 'discover.py') $Stage --workers $Workers --shard $Shard --shards $Shards
} else {
    & $runtime (Join-Path $PSScriptRoot 'analyze.py') $Stage
}
exit $LASTEXITCODE
