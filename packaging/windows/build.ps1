#Requires -Version 5.1
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
Set-Location $Root
python -m pip install pyinstaller tkinterdnd2
python -m PyInstaller --noconfirm packaging\windows\HIVAmpliconAssemble.spec
Copy-Item -Recurse -Force tools dist\tools
Copy-Item -Force primers.ini dist\primers.ini
Write-Host "已生成 dist\HIVAmpliconAssemble.exe"
