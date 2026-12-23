#Requires -Version 5.1
param(
    [string]$InstallDir = "$env:LOCALAPPDATA\HIVAmpliconAssemble"
)

$ErrorActionPreference = "Stop"

if (-not (Test-Path $InstallDir)) {
    Write-Host "未找到安装目录：$InstallDir"
    exit 1
}

Write-Host "将删除安装目录：$InstallDir"
Write-Host "WSL、Ubuntu 和 /opt/hiv-amplicon 会保留。"
$answer = Read-Host "确认卸载？(Y/N)"
if ($answer -notmatch "^[Yy]") {
    Write-Host "已取消卸载。"
    exit 0
}

Remove-Item -Recurse -Force $InstallDir
Write-Host "已删除安装目录：$InstallDir"
