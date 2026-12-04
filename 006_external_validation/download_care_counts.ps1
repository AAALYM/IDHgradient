param([ValidateRange(1, 64)][int]$ConcurrentDownloads = 8)

$ErrorActionPreference = 'Stop'
$data = Join-Path $PSScriptRoot 'data/care'
$samples = Import-Csv (Join-Path $PSScriptRoot 'results/care_astrocytoma_samples.csv')
$wanted = @{}
foreach ($sample in $samples) {
    $wanted[$sample.gsm] = $true
}

# Use GEO's original supplementary file index and per-sample download routes.
$files = Get-Content (Join-Path $data 'filelist.txt') | Select-Object -Skip 1 |
    ConvertFrom-Csv -Delimiter "`t" -Header Kind,Name,Time,Size,Type
$downloads = foreach ($file in $files) {
    if ($file.Name -match '^(GSM\d+)_.*\.(gz|h5)$' -and $wanted.ContainsKey($Matches[1])) {
        $accession = $Matches[1]
        $group = $accession -replace '\d{3}$', 'nnn'
        [pscustomobject]@{
            Name = $file.Name
            Url = "https://ftp.ncbi.nlm.nih.gov/geo/samples/$group/$accession/suppl/$($file.Name)"
        }
    }
}

# Download atomically using per-file temporary paths so interrupted files can resume.
$downloads | ForEach-Object -ThrottleLimit $ConcurrentDownloads -Parallel {
    $output = Join-Path $using:data $_.Name
    if (Test-Path -LiteralPath $output) {
        return
    }
    $partial = "$output.part"
    curl.exe -fsSL --retry 2 -C - -o $partial $_.Url
    if ($LASTEXITCODE -eq 0) {
        Move-Item -LiteralPath $partial -Destination $output
        Write-Output $_.Name
    } else {
        Write-Error "GEO download failed for $($_.Name). curl exit code $LASTEXITCODE."
    }
}
