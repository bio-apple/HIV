#Requires -Version 5.1
param(
    [string]$InstallDir = "$env:LOCALAPPDATA\HIVAmpliconAssemble"
)

$ErrorActionPreference = "Stop"

function Write-Info([string]$Message) {
    Write-Host $Message
}

function Get-WslDistroText {
    try {
        $raw = & wsl.exe -l -q 2>$null | Out-String
        return ($raw -replace "`0", "").Trim()
    } catch {
        return ""
    }
}

function Test-WslCommand {
    return [bool](Get-Command wsl.exe -ErrorAction SilentlyContinue)
}

function Get-UbuntuDistro([string]$Text) {
    foreach ($name in @("Ubuntu-24.04", "Ubuntu")) {
        if ($Text -match [regex]::Escape($name)) {
            return $name
        }
    }
    return $null
}

function Convert-ToWslPath([string]$Distro, [string]$WindowsPath) {
    $normalized = $WindowsPath -replace "\\", "/"
    $converted = & wsl.exe -d $Distro -- wslpath -a $normalized
    if ($LASTEXITCODE -ne 0 -or -not $converted) {
        throw "无法把路径转换成 WSL 路径：$WindowsPath"
    }
    return $converted.Trim()
}

function Deploy-LinuxTool([string]$Distro, [string]$Source, [string]$Target) {
    if (-not (Test-Path $Source)) {
        Write-Info "未找到 $Source ，跳过部署 $Target 。"
        return
    }
    try {
        & wsl.exe -d $Distro -u root -- mkdir -p /opt/hiv-amplicon
        if ($LASTEXITCODE -ne 0) { throw "无法在 Ubuntu 中创建 /opt/hiv-amplicon" }
        & wsl.exe -d $Distro -u root -- bash -lc "id -u hivassemble >/dev/null 2>&1 || useradd --system --create-home hivassemble"
        $wslSrc = Convert-ToWslPath $Distro $Source
        & wsl.exe -d $Distro -u root -- cp $wslSrc $Target
        if ($LASTEXITCODE -ne 0) { throw "复制失败：$Target" }
        & wsl.exe -d $Distro -u root -- chmod 755 $Target
        Write-Info "已部署 $Target"
    } catch {
        Write-Info "部署 $Target 失败：$($_.Exception.Message)"
        Write-Info "程序仍可使用 Cygwin 版 CAP3 和 Windows 版 fastp.exe 继续运行。"
    }
}

$Root = Split-Path -Parent (Split-Path -Parent $PSScriptRoot)
if (-not (Test-Path (Join-Path $Root "dist\HIVAmpliconAssemble.exe"))) {
    $Root = $PSScriptRoot
}

try {
    New-Item -ItemType Directory -Force -Path $InstallDir | Out-Null
} catch {
    Write-Info "无法创建安装目录：$InstallDir"
    Write-Info $_.Exception.Message
    Write-Info "请改用当前用户可写的目录，例如默认目录：$env:LOCALAPPDATA\HIVAmpliconAssemble"
    Write-Info "示例：.\install.ps1 -InstallDir `"$env:LOCALAPPDATA\HIVAmpliconAssemble`""
    exit 1
}

$ExeCandidates = @(
    (Join-Path $PSScriptRoot "HIVAmpliconAssemble.exe"),
    (Join-Path $Root "dist\HIVAmpliconAssemble.exe"),
    (Join-Path $PSScriptRoot "..\..\dist\HIVAmpliconAssemble.exe")
)
$ExeSrc = $ExeCandidates | Where-Object { Test-Path $_ } | Select-Object -First 1
if (-not $ExeSrc) {
    Write-Info "未找到 HIVAmpliconAssemble.exe。请先运行 packaging\windows\build.ps1，或使用便携压缩包中的程序。"
    exit 1
}
Copy-Item -Force $ExeSrc $InstallDir
$PrimersSrc = Join-Path $Root "primers.ini"
if (-not (Test-Path $PrimersSrc)) {
    $PrimersSrc = Join-Path $PSScriptRoot "primers.ini"
}
$PrimersDest = Join-Path $InstallDir "primers.ini"
if ((Test-Path $PrimersSrc) -and -not (Test-Path $PrimersDest)) {
    Copy-Item -Force $PrimersSrc $PrimersDest
} elseif (Test-Path $PrimersDest) {
    Write-Info "已保留现有引物文件：$PrimersDest"
}

$ToolsSrc = Join-Path $PSScriptRoot "tools"
if (-not (Test-Path $ToolsSrc)) {
    $ToolsSrc = Join-Path $Root "tools"
}
if (-not (Test-Path $ToolsSrc)) {
    Write-Info "未找到 tools 目录。请确认 FLASH、CAP3、fastp、cutadapt 和 cd-hit-est 已按 tools\README.md 放好。"
    exit 1
}
Copy-Item -Recurse -Force $ToolsSrc (Join-Path $InstallDir "tools")
$UninstallSrc = Join-Path $PSScriptRoot "uninstall.ps1"
if (Test-Path $UninstallSrc) {
    Copy-Item -Force $UninstallSrc (Join-Path $InstallDir "uninstall.ps1")
}
Write-Info "已复制程序和工具到 $InstallDir"

$wslReady = $false
$ubuntu = $null
if (Test-WslCommand) {
    $distroText = Get-WslDistroText
    $ubuntu = Get-UbuntuDistro $distroText
    if ($ubuntu) {
        $wslReady = $true
        Write-Info "已检测到 WSL 发行版：$ubuntu"
    } else {
        Write-Info "已检测到 WSL，但还没有 Ubuntu。可以一步安装 Ubuntu 24.04。"
    }
} else {
    Write-Info "未检测到 WSL。启用 WSL 需要管理员权限，安装后可能需要重启。"
    Write-Info "可复制后以管理员身份运行：wsl --install -d Ubuntu-24.04"
}

if (-not $wslReady) {
    Write-Info "启用 WSL 需要管理员权限，完成后可能需要重启。"
    Write-Info "可复制命令：wsl --install -d Ubuntu-24.04"
    $answer = Read-Host "是否现在启用 WSL 并安装 Ubuntu 24.04？(Y/N)"
    if ($answer -match "^[Yy]") {
        try {
            Start-Process powershell -Verb RunAs -ArgumentList "-NoProfile -Command wsl --install -d Ubuntu-24.04 --no-launch" -Wait
            Write-Info "如果系统要求重启，请重启后再次运行本安装程序，以便部署 Linux 版 CAP3 和 fastp。"
            Write-Info "在此之前，程序会使用 Cygwin 版 CAP3 和 Windows 版 fastp.exe。"
        } catch {
            Write-Info "启用 WSL 失败：$($_.Exception.Message)"
            Write-Info "你可以稍后以管理员身份运行：wsl --install -d Ubuntu-24.04"
            Write-Info "当前将继续使用 Cygwin 版 CAP3 和 Windows 版 fastp.exe。"
        }
    } else {
        Write-Info "已跳过 WSL。程序将使用 Cygwin 版 CAP3 和 Windows 版 fastp.exe。"
    }
}

if ($wslReady -and $ubuntu) {
    Deploy-LinuxTool $ubuntu (Join-Path $InstallDir "tools\linux\cap3") "/opt/hiv-amplicon/cap3"
    Deploy-LinuxTool $ubuntu (Join-Path $InstallDir "tools\linux\fastp") "/opt/hiv-amplicon/fastp"
}

Write-Info "安装完成：$InstallDir\HIVAmpliconAssemble.exe"
Write-Info "也可以不安装，直接使用便携目录中的 HIVAmpliconAssemble.exe。"
