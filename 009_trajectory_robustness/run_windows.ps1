param(
    [Parameter(ValueFromRemainingArguments = $true)]
    [string[]]$RunArguments
)

# Use the project-local Python and R libraries, with the working portable R host.
$ErrorActionPreference = 'Stop'
$rHost = 'C:/VisiumHD/r/envs/seurat6'
$inheritedPath = $env:Path
$env:R_LIBS_USER = Join-Path $PSScriptRoot '.R'
$env:Path = "$rHost/lib/R/bin/x64;$rHost/Library/bin;$rHost/Scripts;$env:Path"
$env:PYTHONDONTWRITEBYTECODE = '1'
$env:NUMBA_CACHE_DIR = Join-Path $PSScriptRoot '.runtime-cache/numba'
$env:MPLCONFIGDIR = Join-Path $PSScriptRoot '.runtime-cache/matplotlib'
New-Item -ItemType Directory -Force -Path $env:NUMBA_CACHE_DIR, $env:MPLCONFIGDIR | Out-Null
$pythonRuntime = Join-Path $PSScriptRoot '.venv/Scripts/python.exe'
if ($RunArguments -contains 'capital') {
    $capitalRuntime = Join-Path $PSScriptRoot '.capital-env'
    $graphvizPath = Join-Path $capitalRuntime 'Library/bin'
    $capitalScripts = Join-Path $capitalRuntime 'Scripts'
    $env:Path = "$graphvizPath;$capitalScripts;$env:Path"
    $pythonRuntime = Join-Path $capitalRuntime 'python.exe'
}

# Keep all outputs under the 009 stage regardless of the launch directory.
try {
    & $pythonRuntime -u (Join-Path $PSScriptRoot 'run.py') @RunArguments
    $runExitCode = $LASTEXITCODE
} finally {
    $env:Path = $inheritedPath
}
exit $runExitCode
