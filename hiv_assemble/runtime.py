from __future__ import annotations

import os
import shutil
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

from hiv_assemble.errors import BatchError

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


def app_root() -> Path:
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent.parent


def tools_dir() -> Path:
    return app_root() / "tools"


def find_flash() -> Path:
    candidates = [
        tools_dir() / "flash.exe",
        tools_dir() / "flash",
        Path("/tmp/hiv-tools/FLASH-1.2.11/flash"),
    ]
    for path in candidates:
        if path.exists():
            return path
    found = shutil.which("flash")
    if found:
        return Path(found)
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
    flash = find_flash()
    platform = "nt" if os.name == "nt" else "posix"
    cap3_mode, cap3_label, cap3_command, cygwin_bin = choose_cap3(
        platform, _detect_wsl_tool(WSL_CAP3), _detect_cygwin_cap3(), _find_local_cap3()
    )
    fastp_mode, fastp_label, fastp_command = choose_fastp(
        platform, _detect_wsl_tool(WSL_FASTP), _find_windows_fastp(), _find_local_fastp()
    )
    return Toolchain(
        flash=flash,
        cap3_mode=cap3_mode,
        cap3_label=cap3_label,
        cap3_command=cap3_command,
        fastp_mode=fastp_mode,
        fastp_label=fastp_label,
        fastp_command=fastp_command,
        cygwin_bin=cygwin_bin,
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
