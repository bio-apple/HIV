from __future__ import annotations

from collections import defaultdict
from pathlib import Path

from hiv_assemble.fastq.filename_parser import looks_like_fastq, looks_unsupported, parse_fastq_filename
from hiv_assemble.fastq.models import FastqInfo, FastqPair, FolderScan, SampleFastqSet


def scan_fastq_folder(folder: Path) -> FolderScan:
    return scan_fastq_files([path for path in folder.iterdir() if path.is_file()])


def scan_fastq_files(paths: list[Path]) -> FolderScan:
    result = FolderScan()
    parsed: list[FastqInfo] = []
    seen: set[Path] = set()
    unique_paths: list[Path] = []
    for path in paths:
        resolved = path.resolve() if path.exists() else path
        if resolved in seen:
            continue
        seen.add(resolved)
        unique_paths.append(path)
    for path in sorted(unique_paths, key=lambda item: (item.name, str(item))):
        if not path.is_file():
            continue
        if looks_unsupported(path.name):
            result.unsupported_files.append(path)
            result.notes.append(f"不支持的输入类型，未进入分析: {path.name}")
            continue
        info = parse_fastq_filename(path)
        if info is None:
            continue
        if info == "index":
            result.index_files.append(path)
            result.notes.append(f"索引 reads 文件，未进入分析: {path.name}")
            continue
        if info == "ambiguous":
            result.ambiguous_files.append(path)
            result.notes.append(f"无法确定 reads 方向，请使用手动配对: {path.name}")
            continue
        if info == "unparsed":
            if looks_like_fastq(path.name):
                result.unpaired_files.append(path)
            continue
        if info == "unsupported":
            result.unsupported_files.append(path)
            continue
        parsed.append(info)

    grouped: dict[str, list[FastqInfo]] = defaultdict(list)
    for info in parsed:
        grouped[info.sample].append(info)

    for sample in sorted(grouped):
        result.samples.append(_pair_sample(sample, grouped[sample], result))

    result.samples = [item for item in result.samples if item.pairs or item.errors]
    result.unpaired_files = sorted(set(result.unpaired_files), key=lambda item: item.name)
    return result


def apply_manual_pair(scan: FolderScan, sample: str, r1: Path, r2: Path) -> FolderScan:
    if not sample.strip():
        raise ValueError("样本名不能为空")
    pair = FastqPair(sample=sample.strip(), lane=None, chunk=None, r1=r1, r2=r2, naming_format="manual")
    existing = next((item for item in scan.samples if item.sample == pair.sample), None)
    if existing is None:
        existing = SampleFastqSet(sample=pair.sample)
        scan.samples.append(existing)
        scan.samples.sort(key=lambda item: item.sample)
    existing.pairs.append(pair)
    existing.r1_files.append(r1)
    existing.r2_files.append(r2)
    existing.errors = [text for text in existing.errors if "缺少" not in text]
    existing.status = "PASS" if not existing.errors else "ERROR"
    existing.warnings.append(f"样本 {pair.sample} 使用了手动配对")
    for path in (r1, r2):
        if path in scan.unpaired_files:
            scan.unpaired_files.remove(path)
        if path in scan.ambiguous_files:
            scan.ambiguous_files.remove(path)
    return scan


def _pair_sample(sample: str, files: list[FastqInfo], scan: FolderScan) -> SampleFastqSet:
    record = SampleFastqSet(
        sample=sample,
        r1_files=[item.path for item in files if item.read == 1],
        r2_files=[item.path for item in files if item.read == 2],
    )
    slots: dict[tuple[str | None, str | None], dict[int, list[FastqInfo]]] = defaultdict(lambda: {1: [], 2: []})
    for info in files:
        slots[(info.lane, info.chunk)][info.read].append(info)

    for (lane, chunk), mates in sorted(slots.items(), key=lambda item: (_key(item[0][0]), _key(item[0][1]))):
        where = _slot_label(sample, lane, chunk)
        r1_files = mates[1]
        r2_files = mates[2]
        if len(r1_files) > 1:
            record.errors.append(f"样本 {where}: 发现多个 R1 文件。")
            record.status = "ERROR"
            scan.conflict_samples[sample] = [item.path for item in files]
            continue
        if len(r2_files) > 1:
            record.errors.append(f"样本 {where}: 发现多个 R2 文件。")
            record.status = "ERROR"
            scan.conflict_samples[sample] = [item.path for item in files]
            continue
        if len(r1_files) == 1 and not r2_files:
            record.errors.append(f"样本 {sample}: 找到 R1 文件，但缺少对应的 R2。")
            record.status = "ERROR"
            scan.unpaired_files.append(r1_files[0].path)
            continue
        if len(r2_files) == 1 and not r1_files:
            record.errors.append(f"样本 {sample}: 找到 R2 文件，但缺少对应的 R1。")
            record.status = "ERROR"
            scan.unpaired_files.append(r2_files[0].path)
            continue
        left = r1_files[0]
        right = r2_files[0]
        record.pairs.append(
            FastqPair(
                sample=sample,
                lane=lane,
                chunk=chunk,
                r1=left.path,
                r2=right.path,
                naming_format=left.naming_format,
            )
        )

    if record.errors:
        record.status = "ERROR"
        record.pairs = []
    elif any("手动" in text for text in record.warnings):
        record.status = "WARNING"
    else:
        record.status = "PASS"
    return record


def _slot_label(sample: str, lane: str | None, chunk: str | None) -> str:
    parts = [sample]
    if lane:
        parts.append(f"Lane {lane}")
    if chunk:
        parts.append(f"Chunk {chunk}")
    return ", ".join(parts) if len(parts) > 1 else sample


def _key(value: str | None) -> str:
    return value or ""
