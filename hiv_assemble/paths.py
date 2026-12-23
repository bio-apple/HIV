from __future__ import annotations

import re
from datetime import datetime
from pathlib import Path

from hiv_assemble.errors import BatchError

_BATCH_ILLEGAL = re.compile(r'[\\/:*?"<>|]')
_WINDOWS_RESERVED = {
    "CON",
    "PRN",
    "AUX",
    "NUL",
    *(f"COM{index}" for index in range(1, 10)),
    *(f"LPT{index}" for index in range(1, 10)),
}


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


def normalize_batch_name(name: str) -> str:
    return name.strip()


def validate_batch_name(name: str) -> str:
    text = normalize_batch_name(name)
    if not text:
        return ""
    if text in {".", ".."} or "/" in text or "\\" in text:
        raise BatchError("批次名必须是单独一层文件夹名")
    if _BATCH_ILLEGAL.search(text):
        raise BatchError("批次名含有 Windows 不能使用的字符")
    if text.endswith((" ", ".")):
        raise BatchError("批次名不能以空格或句点结尾")
    if text.upper() in _WINDOWS_RESERVED:
        raise BatchError("批次名不能使用系统保留名")
    return text


def default_batch_name(when: datetime | None = None) -> str:
    stamp = when or datetime.now()
    return stamp.strftime("%Y%m%d-%H%M%S")


def gui_write_dir(output_dir: Path, batch_name: str) -> Path:
    name = validate_batch_name(batch_name)
    if not name:
        raise BatchError("批次名不能为空")
    return output_dir / name


def gui_artifact_dir(output_dir: Path | None, batch_name: str) -> Path | None:
    if output_dir is None:
        return None
    name = normalize_batch_name(batch_name)
    if name:
        return output_dir / name
    return output_dir


def gui_open_dir(output_dir: Path, batch_name: str) -> Path:
    name = normalize_batch_name(batch_name)
    if name:
        batch_dir = output_dir / name
        if batch_dir.is_dir():
            return batch_dir
    return output_dir
