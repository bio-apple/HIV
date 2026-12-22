#Requires -Version 5.1
param(
    [string]$InstallDir = "$env:LOCALAPPDATA\HIVAmpliconAssemble"
)

$ErrorActionPreference = "Stop"
$Root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
if (-not (Test-Path (Join-Path $Root "dist\HIVAmpliconAssemble.exe"))) {
    $Root = $PSScriptRoot
}

New-Item -ItemType Directory -Force -Path $InstallDir | Out-Null
Copy-Item -Force (Join-Path $PSScriptRoot "..\..\dist\HIVAmpliconAssemble.exe") $InstallDir -ErrorAction SilentlyContinue
if (Test-Path (Join-Path $PSScriptRoot "HIVAmpliconAssemble.exe")) {
    Copy-Item -Force (Join-Path $PSScriptRoot "HIVAmpliconAssemble.exe") $InstallDir
}

$ToolsSrc = Join-Path $PSScriptRoot "tools"
if (-not (Test-Path $ToolsSrc)) {
    $ToolsSrc = Join-Path (Split-Path -Parent (Split-Path -Parent $PSScriptRoot)) "tools"
}
Copy-Item -Recurse -Force $ToolsSrc (Join-Path $InstallDir "tools")

$wslReady = $false
try {
    $null = wsl -l -q 2>$null
    if ($LASTEXITCODE -eq 0) { $wslReady = $true }
} catch {
    $wslReady = $false
}

if (-not $wslReady) {
    $answer = Read-Host "未检测到 WSL。启用 WSL 需要管理员权限，且可能需要重启。是否现在安装？(Y/N)"
    if ($answer -match "^[Yy]") {
        Start-Process powershell -Verb RunAs -ArgumentList "-NoProfile -Command wsl --install -d Ubuntu-24.04 --no-launch" -Wait
        Write-Host "如果系统要求重启，请重启后再次运行本安装程序。"
        exit 0
    }
}

$linuxCap3 = Join-Path $InstallDir "tools\linux\cap3"
if ((Test-Path $linuxCap3) -and $wslReady) {
    wsl -d Ubuntu-24.04 -u root -- mkdir -p /opt/hiv-amplicon
    wsl -d Ubuntu-24.04 -u root -- bash -lc "id -u hivassemble >/dev/null 2>&1 || useradd --system --create-home hivassemble"
    $wslSrc = (wsl -d Ubuntu-24.04 -- wslpath -a ($linuxCap3 -replace '\\','/'))
    wsl -d Ubuntu-24.04 -u root -- cp $wslSrc /opt/hiv-amplicon/cap3
    wsl -d Ubuntu-24.04 -u root -- chmod 755 /opt/hiv-amplicon/cap3
}

Write-Host "安装完成：$InstallDir\HIVAmpliconAssemble.exe"
