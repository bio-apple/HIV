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
WSL_USER = "hivassemble"


@dataclass
class Toolchain:
    flash: Path
    cap3_mode: str
    cap3_label: str
    cap3_command: list[str]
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


def detect_toolchain() -> Toolchain:
    flash = find_flash()
    if os.name == "nt":
        wsl = _detect_wsl_cap3()
        if wsl is not None:
            return Toolchain(flash=flash, cap3_mode="wsl", cap3_label="WSL / Ubuntu 24.04", cap3_command=wsl)
        cygwin = _detect_cygwin_cap3()
        if cygwin is not None:
            cap3, bin_dir = cygwin
            return Toolchain(
                flash=flash,
                cap3_mode="cygwin",
                cap3_label="Cygwin 32-bit",
                cap3_command=[str(cap3)],
                cygwin_bin=bin_dir,
            )
        raise BatchError("未找到可用的 CAP3。请重新安装程序，并确认 WSL 或 Cygwin 运行库完整。")

    local_cap3 = _find_local_cap3()
    if local_cap3 is None:
        raise BatchError("未找到 CAP3。开发环境请将 cap3 放到 tools 目录或 PATH 中。")
    return Toolchain(
        flash=flash,
        cap3_mode="local",
        cap3_label=f"本机 CAP3 ({local_cap3})",
        cap3_command=[str(local_cap3)],
    )


def needs_ascii_workdir(paths: list[Path]) -> bool:
    for path in paths:
        try:
            str(path).encode("ascii")
        except UnicodeEncodeError:
            return True
        if " " in str(path):
            return True
    return False


def _find_local_cap3() -> Path | None:
    for path in (tools_dir() / "cap3", tools_dir() / "cap3.exe"):
        if path.exists():
            return path
    found = shutil.which("cap3")
    return Path(found) if found else None


def _detect_wsl_cap3() -> list[str] | None:
    if shutil.which("wsl") is None:
        return None
    for distro in UBUNTU_DISTROS:
        probe = subprocess.run(
            ["wsl", "-d", distro, "-u", "root", "--", "test", "-x", WSL_CAP3],
            capture_output=True,
            text=True,
        )
        if probe.returncode == 0:
            return ["wsl", "-d", distro, "--", WSL_CAP3]
    return None


def _detect_cygwin_cap3() -> tuple[Path, Path] | None:
    cap3 = tools_dir() / "cygwin" / "bin" / "cap3.exe"
    dll = tools_dir() / "cygwin" / "bin" / "cygwin1.dll"
    if cap3.exists() and dll.exists():
        return cap3, cap3.parent
    return None
