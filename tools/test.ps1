# Build and test the checkout from a fresh writable workspace.
[CmdletBinding()]
param(
    [string] $UcrtBin = 'C:\msys64\ucrt64\bin',
    [ValidateRange(1, 64)] [int] $Jobs = 5,
    [ValidateSet('ON','OFF')] [string] $PaperBuild = 'ON'
)
$ErrorActionPreference = 'Stop'
$root = Split-Path $PSScriptRoot -Parent
$scratch = Join-Path ([IO.Path]::GetTempPath()) ("NanoKMC-test-" + [Guid]::NewGuid().ToString('N'))
$fullScratch = [IO.Path]::GetFullPath($scratch)
if ($fullScratch.StartsWith($root + [IO.Path]::DirectorySeparatorChar, [StringComparison]::OrdinalIgnoreCase)) {
    throw "Select an external writable TEMP directory for the test build."
}
$build = Join-Path $scratch 'build'
$oldSettings = @{}
foreach ($key in 'Path', 'TEMP', 'TMP', 'TMPDIR', 'PYTHONUTF8') {
    $oldSettings[$key] = [Environment]::GetEnvironmentVariable($key, 'Process')
}

function Invoke-Checked([string] $Program, [string[]] $Arguments) {
    & $Program @Arguments
    if ($LASTEXITCODE -ne 0) { throw "$Program returned exit code $LASTEXITCODE" }
}

try {
    $pythonExe = (Get-Command python -CommandType Application | Select-Object -First 1).Source
    $env:Path = "$(Join-Path $build 'nanokmc_io/tools');$(Split-Path $pythonExe);$UcrtBin;$env:Path"
    $testTemp = (New-Item -Force -ItemType Directory (Join-Path $build 'Testing/temp')).FullName
    $env:TEMP = $testTemp
    $env:TMP = $testTemp
    $env:TMPDIR = $testTemp
    $env:PYTHONUTF8 = '1'
    Write-Host "Test build and logs: $scratch"
    Invoke-Checked cmake @('-S', (Join-Path $root 'source'), '-B', $build, '-G', 'Ninja', '-DCMAKE_BUILD_TYPE=Release',
        "-DNANOKMC_PAPER_BUILD=$PaperBuild", '-DBUILD_TESTING=ON', "-DPython3_EXECUTABLE=$pythonExe")
    Invoke-Checked cmake @('--build', $build, '--parallel', "$Jobs")
    Invoke-Checked ctest @('--test-dir', $build, '--output-on-failure', '--parallel', "$Jobs")
} finally {
    foreach ($key in $oldSettings.Keys) {
        [Environment]::SetEnvironmentVariable($key, $oldSettings[$key], 'Process')
    }
}
