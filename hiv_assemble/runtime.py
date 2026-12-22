from __future__ import annotations

import os
import platform
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.versions import (
    CAP3_VERSION,
    CUTADAPT_VERSION,
    FASTP_VERSION,
    FLASH_VERSION,
    VERSION_PROBE_SECONDS,
)

UBUNTU_DISTROS = ("Ubuntu-24.04", "Ubuntu")
WSL_CAP3 = "/opt/hiv-amplicon/cap3"
WSL_FASTP = "/opt/hiv-amplicon/fastp"
WSL_USER = "hivassemble"
LONG_PATH = 180


@dataclass
class Toolchain:
    flash: Path
    cap3_mode: str
    cap3_label: str
    cap3_command: list[str]
    fastp_mode: str
    fastp_label: str
    fastp_command: list[str]
    cygwin_bin: Path | None = None
    host_arch: str = ""
    flash_version: str = FLASH_VERSION
    fastp_version: str = FASTP_VERSION
    cap3_version: str = CAP3_VERSION
    flash_arch: str = ""
    fastp_arch: str = ""
    cap3_arch: str = ""
    cdhit_command: list[str] | None = None
    cdhit_label: str = ""
    cdhit_version: str = ""
    cutadapt_command: list[str] | None = None
    cutadapt_label: str = ""
    cutadapt_version: str = ""


def app_root() -> Path:
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent.parent


def tools_dir() -> Path:
    return app_root() / "tools"


def host_architecture() -> str:
    machine = platform.machine().lower()
    if machine in {"amd64", "x86_64"}:
        return "x64"
    if machine in {"arm64", "aarch64"}:
        return "arm64"
    if machine in {"x86", "i386", "i686"}:
        return "x86"
    return machine or "未知"


def assert_supported_host() -> str:
    arch = host_architecture()
    if os.name == "nt" and arch == "x86":
        raise BatchError("当前 Windows 不是 64 位系统。本程序只支持 64 位 Windows 10 和 Windows 11。")
    return arch


def binary_architecture(path: Path) -> str:
    try:
        data = path.read_bytes()[:4096]
    except OSError:
        return ""
    if data[:2] == b"MZ" and len(data) >= 0x40:
        offset = int.from_bytes(data[0x3C:0x40], "little")
        if offset + 6 <= len(data) and data[offset : offset + 4] == b"PE\0\0":
            machine = int.from_bytes(data[offset + 4 : offset + 6], "little")
            return {0x14C: "x86", 0x8664: "x64", 0xAA64: "arm64"}.get(machine, "")
    if data[:4] == b"\x7fELF" and len(data) >= 20:
        machine = int.from_bytes(data[18:20], "little")
        return {3: "x86", 62: "x64", 183: "arm64"}.get(machine, "")
    return ""


def ensure_local_tool(path: Path, name: str) -> str:
    if not path.is_file():
        raise BatchError(f"未找到 {name}：{path}")
    if not os.access(path, os.R_OK):
        raise BatchError(f"{name} 没有读取权限：{path}")
    if os.name != "nt" and not os.access(path, os.X_OK):
        raise BatchError(f"{name} 没有执行权限：{path}")
    host = host_architecture()
    arch = binary_architecture(path)
    if arch == "arm64" and host == "x64":
        raise BatchError(f"{name} 是 ARM64 程序，不能在 x64 系统上运行：{path}")
    if os.name == "nt" and arch == "x86" and host == "arm64":
        raise BatchError(f"{name} 是 32 位程序，不能在 ARM64 Windows 上运行：{path}")
    return arch


def probe_version(command: list[str]) -> str:
    for extra in (["--version"], ["-v"], ["-h"], []):
        try:
            completed = subprocess.run(
                command + extra,
                capture_output=True,
                text=True,
                timeout=VERSION_PROBE_SECONDS,
                errors="replace",
            )
        except (OSError, subprocess.TimeoutExpired):
            continue
        text = f"{completed.stdout or ''}\n{completed.stderr or ''}"
        line = next((item.strip() for item in text.splitlines() if item.strip()), "")
        if line:
            return line[:200]
    return ""


def remembered_version(probed: str, expected: str) -> str:
    if not probed:
        return f"{expected}（未能读取程序版本）"
    if expected not in probed:
        return f"{probed}（预期 {expected}）"
    return expected


def to_guest_path(text: str, style: str) -> str:
    normalized = text.replace("/", "\\")
    if normalized.startswith("\\\\"):
        raise BatchError(f"不支持网络路径，请改用本机磁盘路径：{text}")
    if len(normalized) < 2 or normalized[1] != ":" or not normalized[0].isalpha():
        raise BatchError(f"无法把路径交给 {style}：{text}")
    rest = normalized[2:].replace("\\", "/")
    if not rest.startswith("/"):
        rest = "/" + rest
    root = "/mnt/" if style == "wsl" else "/cygdrive/"
    guest = root + normalized[0].lower() + rest
    if "\\" in guest:
        raise BatchError(f"路径转换后仍含有 Windows 分隔符：{guest}")
    return guest


def find_flash() -> Path:
    candidates = [
        tools_dir() / "flash.exe",
        tools_dir() / "flash",
        Path("/tmp/hiv-tools/FLASH-1.2.11/flash"),
    ]
    for path in candidates:
        if path.is_file():
            ensure_local_tool(path, "FLASH")
            return path
    found = shutil.which("flash")
    if found:
        path = Path(found)
        ensure_local_tool(path, "FLASH")
        return path
    raise BatchError("未找到 FLASH。请重新安装程序，或将 flash 放到 tools 目录。")


def choose_cap3(platform: str, wsl_command: list[str] | None, cygwin: tuple[Path, Path] | None, local: Path | None):
    if platform == "nt":
        if wsl_command:
            return "wsl", "WSL / Ubuntu 24.04", wsl_command, None
        if cygwin is not None:
            cap3, bin_dir = cygwin
            return "cygwin", "Cygwin 32-bit", [str(cap3)], bin_dir
        raise BatchError("未找到可用的 CAP3。请重新安装程序，并确认 WSL 或 Cygwin 运行库完整。")
    if local is None:
        raise BatchError("未找到 CAP3。开发环境请将 cap3 放到 tools 目录或 PATH 中。")
    return "local", f"本机 CAP3 ({local})", [str(local)], None


def choose_fastp(platform: str, wsl_command: list[str] | None, windows_exe: Path | None, local: Path | None):
    if platform == "nt":
        if wsl_command:
            return "wsl", "WSL / Ubuntu 24.04", wsl_command
        if windows_exe is not None:
            return "windows", "Windows fastp.exe", [str(windows_exe)]
        raise BatchError("未找到 fastp。请重新安装程序，或将 fastp.exe 及其 DLL 放到 tools/fastp 目录。")
    if local is None:
        raise BatchError("未找到 fastp。开发环境请将 fastp 放到 tools 目录或 PATH 中。")
    return "local", f"本机 fastp ({local})", [str(local)]


def detect_toolchain() -> Toolchain:
    host_arch = assert_supported_host()
    flash = find_flash()
    cdhit = find_cdhit()
    cutadapt = find_cutadapt()
    system = "nt" if os.name == "nt" else "posix"
    cap3_mode, cap3_label, cap3_command, cygwin_bin = choose_cap3(
        system, _detect_wsl_tool(WSL_CAP3), _detect_cygwin_cap3(), _find_local_cap3()
    )
    fastp_mode, fastp_label, fastp_command = choose_fastp(
        system, _detect_wsl_tool(WSL_FASTP), _find_windows_fastp(), _find_local_fastp()
    )
    flash_arch = binary_architecture(flash)
    fastp_arch = "" if fastp_mode == "wsl" else binary_architecture(Path(fastp_command[0]))
    cap3_arch = "" if cap3_mode == "wsl" else binary_architecture(Path(cap3_command[0]))
    if fastp_mode != "wsl":
        ensure_local_tool(Path(fastp_command[0]), "fastp")
    if cap3_mode != "wsl":
        ensure_local_tool(Path(cap3_command[0]), "CAP3")
    return Toolchain(
        flash=flash,
        cap3_mode=cap3_mode,
        cap3_label=cap3_label,
        cap3_command=cap3_command,
        fastp_mode=fastp_mode,
        fastp_label=fastp_label,
        fastp_command=fastp_command,
        cygwin_bin=cygwin_bin,
        host_arch=host_arch,
        flash_version=remembered_version(probe_version([str(flash)]), FLASH_VERSION),
        fastp_version=remembered_version(probe_version(fastp_command), FASTP_VERSION),
        cap3_version=remembered_version(probe_version(cap3_command), CAP3_VERSION),
        flash_arch=flash_arch,
        fastp_arch=fastp_arch or ("linux" if fastp_mode == "wsl" else ""),
        cap3_arch=cap3_arch or ("linux" if cap3_mode == "wsl" else ""),
        cdhit_command=[str(cdhit)],
        cdhit_label=f"本机 cd-hit-est ({cdhit})",
        cdhit_version=remembered_version(probe_version([str(cdhit)]), "4.8.1"),
        cutadapt_command=[str(cutadapt)],
        cutadapt_label=f"本机 cutadapt ({cutadapt})",
        cutadapt_version=remembered_version(probe_version([str(cutadapt)]), CUTADAPT_VERSION),
    )


def needs_ascii_workdir(paths: list[Path]) -> bool:
    for path in paths:
        text = str(path)
        try:
            text.encode("ascii")
        except UnicodeEncodeError:
            return True
        if " " in text or len(text) > LONG_PATH:
            return True
    return False


def _find_named(*names: str) -> Path | None:
    for name in names:
        path = tools_dir() / name
        if path.exists():
            return path
    return None


def _find_local_cap3() -> Path | None:
    found = _find_named("cap3", "cap3.exe")
    if found:
        return found
    which = shutil.which("cap3")
    return Path(which) if which else None


def find_cdhit() -> Path:
    candidates = [
        tools_dir() / "cd-hit-est.exe",
        tools_dir() / "cd-hit-est",
        Path("/opt/miniconda3/bin/cd-hit-est"),
    ]
    for path in candidates:
        if path.is_file():
            ensure_local_tool(path, "cd-hit-est")
            return path
    found = shutil.which("cd-hit-est")
    if found:
        path = Path(found)
        ensure_local_tool(path, "cd-hit-est")
        return path
    raise BatchError("未找到 cd-hit-est。请重新安装程序，或将 cd-hit-est 放到 tools 目录。")


def find_cutadapt() -> Path:
    candidates = [
        tools_dir() / "cutadapt.exe",
        tools_dir() / "cutadapt",
        Path("/opt/miniconda3/bin/cutadapt"),
    ]
    for path in candidates:
        if path.is_file():
            ensure_local_tool(path, "cutadapt")
            return path
    found = shutil.which("cutadapt")
    if found:
        path = Path(found)
        ensure_local_tool(path, "cutadapt")
        return path
    raise BatchError("未找到 cutadapt。请重新安装程序，或将 cutadapt 放到 tools 目录。")


def _find_local_fastp() -> Path | None:
    found = _find_named("fastp", "fastp.exe")
    if found:
        return found
    nested = tools_dir() / "fastp" / "fastp"
    if nested.exists():
        return nested
    which = shutil.which("fastp")
    return Path(which) if which else None


def _find_windows_fastp() -> Path | None:
    candidates = [
        tools_dir() / "fastp" / "fastp.exe",
        tools_dir() / "fastp.exe",
    ]
    for path in candidates:
        if path.exists():
            return path
    return None


def _detect_wsl_tool(remote_path: str) -> list[str] | None:
    if shutil.which("wsl") is None:
        return None
    for distro in UBUNTU_DISTROS:
        probe = subprocess.run(
            ["wsl", "-d", distro, "-u", "root", "--", "test", "-x", remote_path],
            capture_output=True,
            text=True,
        )
        if probe.returncode == 0:
            return ["wsl", "-d", distro, "--", remote_path]
    return None


def _detect_cygwin_cap3() -> tuple[Path, Path] | None:
    cap3 = tools_dir() / "cygwin" / "bin" / "cap3.exe"
    dll = tools_dir() / "cygwin" / "bin" / "cygwin1.dll"
    if cap3.exists() and dll.exists():
        return cap3, cap3.parent
    return None
