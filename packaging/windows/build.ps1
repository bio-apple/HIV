#Requires -Version 5.1
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location $Root
python -m pip install pyinstaller
python -m PyInstaller --noconfirm packaging\windows\HIVAmpliconAssemble.spec
Copy-Item -Recurse -Force tools dist\tools
Write-Host "已生成 dist\HIVAmpliconAssemble.exe"
