# Build the unmodified CRAN DDRTree 0.1.6 sources with Eigen's documented BLAS backend.
$root='C:/VisiumHD/r/envs/niche006-seurat'
$env:Path="$root/Library/bin;$root/Scripts;$env:Path"
$build='C:/IDHgradient/006_external_validation/data/care/ddrtree_native_build'
$source="$build/DDRTree/src"
$existing='C:/IDHgradient/003_trajectory/.R'
$compiler="$root/Library/bin/x86_64-w64-mingw32-g++.exe"
$cc="$root/Library/bin/x86_64-w64-mingw32-gcc.exe"
$flags=@('-std=gnu++17','-O2','-DNDEBUG','-DEIGEN_USE_BLAS',"-I$root/lib/R/include",
 "-I$existing/Rcpp/include","-I$existing/RcppEigen/include","-I$existing/BH/include")
foreach($name in 'DDRTree','RcppExports') {
 & $compiler @flags -c "$source/$name.cpp" -o "$build/$name.o"
 if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
}
& $cc "-I$root/lib/R/include" -c "$source/DDRTree_init.c" -o "$build/DDRTree_init.o"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
# Link against the native R BLAS and put the DLL in an isolated library.
$isolated='C:/IDHgradient/006_external_validation/.R_native_blas'
New-Item -ItemType Directory -Force $isolated | Out-Null
if (!(Test-Path -LiteralPath "$isolated/DDRTree")) { Copy-Item -LiteralPath "$existing/DDRTree" -Destination $isolated -Recurse }
& $compiler -shared -o "$isolated/DDRTree/libs/x64/DDRTree.dll" "$build/DDRTree.o" "$build/RcppExports.o" "$build/DDRTree_init.o" "$root/lib/R/bin/x64/R.lib" "$root/lib/R/bin/x64/Rblas.lib"
if ($LASTEXITCODE -ne 0) { exit $LASTEXITCODE }
Get-Item "$isolated/DDRTree/libs/x64/DDRTree.dll" | Select-Object Length
