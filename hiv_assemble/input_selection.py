from __future__ import annotations

from pathlib import Path

from hiv_assemble.fastq.filename_parser import looks_like_fastq

FILE_SUMMARY = "已选 {count} 个 FASTQ 文件"
DROP_REJECT = "请拖入一个输入文件夹，或一组 FASTQ 文件。"
DROP_TARGET = "请拖到数据导入页的拖放区域。"
INVALID_INPUT = "输入无效。请选择文件夹或 FASTQ 文件。"
MISSING_FILES = "以下 FASTQ 文件不存在：{names}。请重新选择。"
RESTORE_MISSING = "上次选中的 FASTQ 文件已不存在，请重新选择。"
DELETE_FOLDER_MODE = "文件夹模式不能按样本删除。请改用浏览并选择 FASTQ 文件。"
DELETE_NEED_SELECTION = "请先选择要删除的样本"
DELETE_CONFIRM = "是否从本次输入中删除选中的样本？"


def merge_selected_files(existing: list[Path], incoming: list[Path]) -> list[Path]:
    return unique_paths(list(existing) + list(incoming))


def path_key(path: Path) -> Path:
    return path.resolve() if path.exists() else path


def unique_paths(paths: list[Path]) -> list[Path]:
    seen: set[Path] = set()
    unique: list[Path] = []
    for path in paths:
        key = path_key(path)
        if key in seen:
            continue
        seen.add(key)
        unique.append(path)
    return unique


def _sample_paths(sample) -> list[Path]:
    paths = list(sample.r1_files) + list(sample.r2_files)
    for pair in sample.pairs:
        paths.extend((pair.r1, pair.r2))
    return paths


def remove_selected_samples(selected_files: list[Path], scan, sample_names: list[str]) -> list[Path]:
    deleted = set(sample_names)
    remaining_keys: set[Path] = set()
    deleted_keys: set[Path] = set()
    for sample in scan.samples:
        keys = {path_key(path) for path in _sample_paths(sample)}
        if sample.sample in deleted:
            deleted_keys.update(keys)
        else:
            remaining_keys.update(keys)
    drop = deleted_keys - remaining_keys
    return [path for path in selected_files if path_key(path) not in drop]


def keep_manual_pairs(
    manual_pairs: list[tuple[str, Path, Path]],
    remaining_files: list[Path],
    deleted_samples: list[str],
) -> list[tuple[str, Path, Path]]:
    remaining = {path_key(path) for path in remaining_files}
    deleted = set(deleted_samples)
    kept: list[tuple[str, Path, Path]] = []
    for sample, r1, r2 in manual_pairs:
        if sample in deleted:
            continue
        if path_key(r1) in remaining and path_key(r2) in remaining:
            kept.append((sample, r1, r2))
    return kept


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
