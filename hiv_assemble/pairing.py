from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
MATE_SUFFIXES = (("_R1", "R1"), ("_R2", "R2"), ("_1", "R1"), ("_2", "R2"))


@dataclass
class SamplePair:
    name: str
    r1: Path
    r2: Path


@dataclass
class ScanResult:
    samples: list[SamplePair] = field(default_factory=list)
    unpaired_files: list[Path] = field(default_factory=list)
    conflict_samples: dict[str, list[Path]] = field(default_factory=dict)


def split_fastq_name(filename: str) -> tuple[str, str] | None:
    lower = filename.lower()
    extension = next((ext for ext in FASTQ_EXTENSIONS if lower.endswith(ext)), None)
    if extension is None:
        return None
    stem = filename[: -len(extension)]
    for suffix, mate in MATE_SUFFIXES:
        if stem.endswith(suffix) and len(stem) > len(suffix):
            return stem[: -len(suffix)], mate
    return None


def scan_input_folder(folder: Path) -> ScanResult:
    grouped: dict[str, dict[str, list[Path]]] = {}
    unpaired: list[Path] = []

    for path in sorted(folder.iterdir(), key=lambda item: item.name):
        if not path.is_file():
            continue
        parsed = split_fastq_name(path.name)
        if parsed is None:
            if _looks_like_fastq(path.name):
                unpaired.append(path)
            continue
        sample_name, mate = parsed
        grouped.setdefault(sample_name, {"R1": [], "R2": []})[mate].append(path)

    result = ScanResult(unpaired_files=unpaired)
    for sample_name in sorted(grouped):
        r1_files = grouped[sample_name]["R1"]
        r2_files = grouped[sample_name]["R2"]
        files = r1_files + r2_files
        if len(r1_files) > 1 or len(r2_files) > 1:
            result.conflict_samples[sample_name] = files
            continue
        if len(r1_files) == 1 and len(r2_files) == 1:
            result.samples.append(SamplePair(sample_name, r1_files[0], r2_files[0]))
            continue
        unpaired.extend(files)

    result.unpaired_files = sorted(result.unpaired_files, key=lambda item: item.name)
    result.samples.sort(key=lambda sample: sample.name)
    return result


def _looks_like_fastq(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in FASTQ_EXTENSIONS)
