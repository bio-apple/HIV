#Requires -Version 5.1
$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
$Dist = Join-Path $Root "dist"
$Portable = Join-Path $Root "dist\HIVAmpliconAssemble-portable"
$Exe = Join-Path $Dist "HIVAmpliconAssemble.exe"
$Tools = Join-Path $Dist "tools"

if (-not (Test-Path $Exe)) {
    Write-Host "未找到 dist\HIVAmpliconAssemble.exe。请先运行 packaging\windows\build.ps1。"
    exit 1
}
if (-not (Test-Path $Tools)) {
    Write-Host "未找到 dist\tools。请先运行 packaging\windows\build.ps1。"
    exit 1
}

if (Test-Path $Portable) {
    Remove-Item -Recurse -Force $Portable
}
New-Item -ItemType Directory -Force -Path $Portable | Out-Null
Copy-Item -Force $Exe $Portable
Copy-Item -Recurse -Force $Tools (Join-Path $Portable "tools")
Copy-Item -Force (Join-Path $Root "README.md") (Join-Path $Portable "README.md")
Copy-Item -Force (Join-Path $Root "primers.ini") (Join-Path $Portable "primers.ini")

$Zip = Join-Path $Dist "HIVAmpliconAssemble-portable.zip"
if (Test-Path $Zip) {
    Remove-Item -Force $Zip
}
Compress-Archive -Path $Portable -DestinationPath $Zip
Write-Host "已生成便携包：$Zip"
Write-Host "解压后直接运行 HIVAmpliconAssemble.exe 即可，不必安装。"
