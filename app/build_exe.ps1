# Builds standalone Windows desktop executable (no browser required)
$ErrorActionPreference = "Stop"
Set-Location $PSScriptRoot

$py = Join-Path $PSScriptRoot ".venv\Scripts\python.exe"
if (-not (Test-Path $py)) {
    throw "Virtual environment Python not found at $py. Run: python -m venv .venv"
}

& $py -m PyInstaller `
    --noconfirm `
    --clean `
    --onedir `
    --windowed `
    --name "CausticsEngineering" `
    --paths $PSScriptRoot `
    --add-data "..\examples\cat_posing.jpg;examples" `
    --exclude-module "PySide6.QtWebEngineCore" `
    --exclude-module "PySide6.QtWebEngineWidgets" `
    --exclude-module "PySide6.QtWebEngineQuick" `
    --exclude-module "PySide6.QtWebChannel" `
    --exclude-module "PySide6.QtPdf" `
    --exclude-module "PySide6.Qt3DCore" `
    --hidden-import "scipy.fft" `
    --hidden-import "scipy.ndimage" `
    --hidden-import "OpenGL.platform.win32" `
    --hidden-import "OpenGL.arrays.numpymodule" `
    --collect-submodules "OpenGL.raw.GL" `
    "caustics_app\main.py"

if ($LASTEXITCODE -ne 0) {
    throw "PyInstaller build failed with exit code $LASTEXITCODE"
}

Write-Host "Build succeeded: $PSScriptRoot\dist\CausticsEngineering\CausticsEngineering.exe"
