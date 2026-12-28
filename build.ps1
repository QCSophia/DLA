# Compile only. No simulation or audit is run by this script.
$ErrorActionPreference = 'Stop'
$compiler = (Get-Command g++.exe -CommandType Application | Select-Object -First 1).Source
$target = & $compiler -dumpmachine
if ($LASTEXITCODE -ne 0 -or $target -notlike 'x86_64*mingw*') {
    throw "Expected 64-bit MinGW-w64 g++, found $target"
}
$build = Join-Path $PSScriptRoot 'build'
New-Item -ItemType Directory -Force -Path $build | Out-Null
foreach ($kind in 'square', 'tri') {
    $src = Join-Path $PSScriptRoot "src\$kind"
    Write-Host "Compiling $kind with $compiler"
    & $compiler -fopenmp -std=c++17 -O3 -DNDEBUG -fno-fast-math -ffp-contract=off (Join-Path $src 'hp.cpp') -o (Join-Path $build "dla_$kind.exe") -lbcrypt
    if ($LASTEXITCODE -ne 0) { throw "Failed to build dla_$kind" }
    & $compiler -std=c++17 -O3 (Join-Path $src 'audit.cpp') -o (Join-Path $build "audit_$kind.exe")
    if ($LASTEXITCODE -ne 0) { throw "Failed to build audit_$kind" }
}
Write-Host "Built both simulators and auditors in $build"
