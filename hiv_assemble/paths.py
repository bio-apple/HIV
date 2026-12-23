from __future__ import annotations

from pathlib import Path

from hiv_assemble.errors import BatchError


def normalize_user_path(path: Path | str) -> Path:
    text = str(path).strip()
    if text.startswith("\\\\") or text.startswith("//"):
        raise BatchError(f"不支持网络路径，请改用本机磁盘路径：{text}")
    return Path(text).expanduser().resolve()


def require_input_dir(path: Path | str) -> Path:
    resolved = normalize_user_path(path)
    if not resolved.exists():
        raise BatchError("输入文件夹不存在")
    if not resolved.is_dir():
        raise BatchError("输入路径不是文件夹")
    return resolved


def prepare_output_dir(path: Path | str) -> Path:
    resolved = normalize_user_path(path)
    if resolved.exists() and not resolved.is_dir():
        raise BatchError("输出路径不是文件夹")
    return resolved


def require_existing_file(path: Path | str, label: str) -> Path:
    resolved = normalize_user_path(path)
    if not resolved.is_file():
        raise BatchError(f"{label}不存在：{resolved}")
    return resolved
