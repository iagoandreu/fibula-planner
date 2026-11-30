# Push this folder into Fusion's AddIns directory.
# FibulaPlanner.py is the shell (needs Stop/Run); fib_core.py hot-reloads; fp_engine.py
# restarts its process on the next plan when its mtime changes.
$src = Split-Path -Parent $MyInvocation.MyCommand.Definition
$dst = Join-Path $env:APPDATA 'Autodesk\Autodesk Fusion 360\API\AddIns\FibulaPlanner'
New-Item -ItemType Directory -Force -Path $dst | Out-Null
$cache = Join-Path $dst '__pycache__'
if (Test-Path -LiteralPath $cache) { Remove-Item -LiteralPath $cache -Recurse -Force }
foreach ($f in @('psi_tab.py', 'FibulaPlanner.py', 'fib_core.py', 'fp_engine.py', 'FibulaPlanner.manifest')) {
    Copy-Item -LiteralPath (Join-Path $src $f) -Destination $dst -Force
}
# the worker was renamed fp_core -> fib_core (FitPrimitives also has an fp_core)
$old = Join-Path $dst 'fp_core.py'
if (Test-Path -LiteralPath $old) { Remove-Item -LiteralPath $old -Force }
$resDst = Join-Path $dst 'resources'
if (Test-Path -LiteralPath $resDst) { Remove-Item -LiteralPath $resDst -Recurse -Force }
Copy-Item -LiteralPath (Join-Path $src 'resources') -Destination $dst -Recurse -Force
$flag = Join-Path $src 'devbridge.on'
$dstFlag = Join-Path $dst 'devbridge.on'
if (Test-Path -LiteralPath $flag) { Copy-Item -LiteralPath $flag -Destination $dst -Force }
elseif (Test-Path -LiteralPath $dstFlag) { Remove-Item -LiteralPath $dstFlag -Force }
Write-Host "Installed to $dst"
