from __future__ import annotations

from pathlib import Path

from hiv_assemble.fastq.filename_parser import looks_like_fastq

FILE_SUMMARY = "已选 {count} 个 FASTQ 文件"
DROP_REJECT = "请拖入一个输入文件夹，或一组 FASTQ 文件。"
DROP_TARGET = "请拖到输入框。"
INVALID_INPUT = "输入无效。请选择文件夹或 FASTQ 文件。"
MISSING_FILES = "以下 FASTQ 文件不存在：{names}。请重新选择。"
RESTORE_MISSING = "上次选中的 FASTQ 文件已不存在，请重新选择。"


def unique_paths(paths: list[Path]) -> list[Path]:
    seen: set[Path] = set()
    unique: list[Path] = []
    for path in paths:
        key = path.resolve() if path.exists() else path
        if key in seen:
            continue
        seen.add(key)
        unique.append(path)
    return unique


def file_summary(count: int) -> str:
    return FILE_SUMMARY.format(count=count)


def missing_files(paths: list[Path]) -> list[Path]:
    return [path for path in paths if not path.is_file()]


def classify_typed_input(raw: str) -> tuple[str, Path | None]:
    text = raw.strip()
    if not text:
        return "empty", None
    path = Path(text)
    if path.is_dir():
        return "folder", path
    if path.is_file() and looks_like_fastq(path.name):
        return "files", path
    return "invalid", path


def classify_drop(paths: list[str]) -> tuple[str, list[Path] | Path | None, str | None]:
    unique = unique_paths([Path(item) for item in paths if item])
    if not unique:
        return "reject", None, DROP_REJECT
    folders = [path for path in unique if path.is_dir()]
    files = [path for path in unique if path.is_file()]
    missing = [path for path in unique if not path.exists()]
    if missing or (folders and files) or len(folders) > 1:
        return "reject", None, DROP_REJECT
    if len(folders) == 1 and not files:
        return "folder", folders[0], None
    if files and all(looks_like_fastq(path.name) for path in files) and not folders:
        return "files", files, None
    return "reject", None, DROP_REJECT
