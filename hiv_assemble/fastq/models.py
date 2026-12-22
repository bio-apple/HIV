from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class FastqInfo:
    path: Path
    sample: str
    read: int
    lane: str | None
    chunk: str | None
    naming_format: str


@dataclass
class FastqPair:
    sample: str
    lane: str | None
    chunk: str | None
    r1: Path
    r2: Path
    naming_format: str = ""


@dataclass
class SampleFastqSet:
    sample: str
    pairs: list[FastqPair] = field(default_factory=list)
    status: str = "PASS"
    warnings: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)
    r1_files: list[Path] = field(default_factory=list)
    r2_files: list[Path] = field(default_factory=list)


@dataclass
class FolderScan:
    samples: list[SampleFastqSet] = field(default_factory=list)
    unpaired_files: list[Path] = field(default_factory=list)
    conflict_samples: dict[str, list[Path]] = field(default_factory=dict)
    ambiguous_files: list[Path] = field(default_factory=list)
    index_files: list[Path] = field(default_factory=list)
    unsupported_files: list[Path] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)
