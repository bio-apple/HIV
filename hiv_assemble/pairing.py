from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from hiv_assemble.fastq.filename_parser import FASTQ_EXTENSIONS, parse_fastq_filename, strip_fastq_extension
from hiv_assemble.fastq.models import FastqPair
from hiv_assemble.fastq.pairing import scan_fastq_folder

MATE_SUFFIXES = (("_R1", "R1"), ("_R2", "R2"), ("_1", "R1"), ("_2", "R2"))


@dataclass
class SamplePair:
    name: str
    r1: Path
    r2: Path
    pairs: list[FastqPair] = field(default_factory=list)


@dataclass
class ScanResult:
    samples: list[SamplePair] = field(default_factory=list)
    unpaired_files: list[Path] = field(default_factory=list)
    conflict_samples: dict[str, list[Path]] = field(default_factory=dict)
    pairing_errors: list[str] = field(default_factory=list)
    folder_scan: object | None = None


def split_fastq_name(filename: str) -> tuple[str, str] | None:
    parsed = parse_fastq_filename(filename)
    if parsed is None or isinstance(parsed, str):
        stem = strip_fastq_extension(filename)
        if stem is None:
            return None
        for suffix, mate in MATE_SUFFIXES:
            if stem.endswith(suffix) and len(stem) > len(suffix):
                return stem[: -len(suffix)], mate
        return None
    return parsed.sample, f"R{parsed.read}"


def scan_input_folder(folder: Path) -> ScanResult:
    scan = scan_fastq_folder(folder)
    result = ScanResult(
        unpaired_files=list(scan.unpaired_files) + list(scan.ambiguous_files) + list(scan.index_files),
        conflict_samples=dict(scan.conflict_samples),
        pairing_errors=[error for sample in scan.samples for error in sample.errors] + list(scan.notes),
        folder_scan=scan,
    )
    for sample in scan.samples:
        if sample.status == "ERROR" or not sample.pairs:
            if sample.sample not in result.conflict_samples and sample.errors:
                result.conflict_samples.setdefault(sample.sample, sample.r1_files + sample.r2_files)
            continue
        first = sample.pairs[0]
        result.samples.append(SamplePair(sample.sample, first.r1, first.r2, list(sample.pairs)))
    result.unpaired_files = sorted(set(result.unpaired_files), key=lambda item: item.name)
    result.samples.sort(key=lambda sample: sample.name)
    return result


def _looks_like_fastq(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in FASTQ_EXTENSIONS)
