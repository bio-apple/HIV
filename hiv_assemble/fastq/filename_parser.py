from __future__ import annotations

import re
from pathlib import Path

from hiv_assemble.fastq.models import FastqInfo

FASTQ_EXTENSIONS = (".fastq.gz", ".fq.gz", ".fastq", ".fq")
UNSUPPORTED_EXTENSIONS = (".fast5", ".pod5", ".bam", ".cram")

_ILLUMINA = re.compile(
    r"^(?P<sample>.+)_S(?P<slot>\d+)_L(?P<lane>\d+)_R(?P<read>[12])(?:_(?P<chunk>\d+))?$",
    re.IGNORECASE,
)
_LANE_R = re.compile(
    r"^(?P<sample>.+)_L(?P<lane>\d+)_R(?P<read>[12])(?:_(?P<chunk>\d+))?$",
    re.IGNORECASE,
)
_MGI_LANE_NUM = re.compile(
    r"^(?P<sample>.+)_L(?P<lane>\d+)_(?P<read>[12])$",
    re.IGNORECASE,
)
_CHUNK_R = re.compile(
    r"^(?P<sample>.+)_R(?P<read>[12])_(?P<chunk>\d+)$",
    re.IGNORECASE,
)
_GENERIC_R = re.compile(
    r"^(?P<sample>.+?)(?:_R|-R|\.R|- R|_read|-read|\.read)(?P<read>[12])$",
    re.IGNORECASE,
)
_GENERIC_NUM = re.compile(
    r"^(?P<sample>.+?)(?:_|-|\.)(?P<read>[12])$",
)
_INDEX = re.compile(r"(?:^|[_\-.])I[12](?:$|[_\-.])", re.IGNORECASE)
_READ_TOKEN = re.compile(
    r"(?:^|[_\-. ])(?:R[12]|read[12]|I[12])(?=$|[_\-. ])",
    re.IGNORECASE,
)


def strip_fastq_extension(filename: str) -> str | None:
    lower = filename.lower()
    for extension in FASTQ_EXTENSIONS:
        if lower.endswith(extension):
            return filename[: -len(extension)]
    return None


def looks_like_fastq(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in FASTQ_EXTENSIONS)


def looks_unsupported(filename: str) -> bool:
    lower = filename.lower()
    return any(lower.endswith(ext) for ext in UNSUPPORTED_EXTENSIONS)


def parse_fastq_filename(path: Path | str) -> FastqInfo | str | None:
    """Return FastqInfo, a reason string, or None if the name is not FASTQ."""
    file_path = Path(path)
    filename = file_path.name
    if looks_unsupported(filename):
        return "unsupported"
    stem = strip_fastq_extension(filename)
    if stem is None:
        return None
    if _INDEX.search(stem) and not _has_mate_token(stem):
        return "index"
    if _ambiguous_read_tokens(stem):
        return "ambiguous"

    for pattern, naming, lane_prefix in (
        (_ILLUMINA, "illumina", "L"),
        (_LANE_R, "illumina", "L"),
        (_MGI_LANE_NUM, "mgi", "L"),
        (_CHUNK_R, "illumina", None),
        (_GENERIC_R, "generic_r", None),
        (_GENERIC_NUM, "generic_number", None),
    ):
        match = pattern.match(stem)
        if match is None:
            continue
        sample = match.group("sample").rstrip("._- ")
        if not sample:
            return "ambiguous"
        lane = None
        chunk = None
        if "lane" in match.groupdict() and match.group("lane"):
            lane = f"{lane_prefix}{match.group('lane')}"
            naming = "mgi" if pattern is _MGI_LANE_NUM or len(match.group("lane")) <= 2 else naming
        if "chunk" in match.groupdict() and match.group("chunk"):
            chunk = match.group("chunk")
        return FastqInfo(
            path=file_path,
            sample=sample,
            read=int(match.group("read")),
            lane=lane,
            chunk=chunk,
            naming_format=naming,
        )
    return "unparsed"


def _has_mate_token(stem: str) -> bool:
    return bool(re.search(r"(?:^|[_\-. ])(?:R[12]|read[12])(?=$|[_\-. ])", stem, re.IGNORECASE))


def _ambiguous_read_tokens(stem: str) -> bool:
    tokens = [item.group(0).upper().lstrip("_.- ") for item in _READ_TOKEN.finditer(stem)]
    reads = {token for token in tokens if token in {"R1", "R2", "READ1", "READ2"}}
    return len(reads) > 1
