#!/usr/bin/env python3
"""fastp stand-in: copy paired FASTQ through and write a minimal JSON report."""

import gzip
import json
import sys
from pathlib import Path


def _read_text(path: Path) -> str:
    raw = path.read_bytes()
    if raw.startswith(b"\x1f\x8b"):
        return gzip.decompress(raw).decode("ascii")
    return raw.decode("ascii")


def _write_gzip(path: Path, text: str) -> None:
    with gzip.open(path, "wt", encoding="ascii") as handle:
        handle.write(text)


def _count_reads(text: str) -> int:
    return sum(1 for line in text.splitlines() if line.startswith("@"))


def main() -> int:
    args = sys.argv[1:]
    values = {}
    index = 0
    while index < len(args):
        key = args[index]
        if key in {
            "--cut_front",
            "--cut_tail",
            "--correction",
            "--detect_adapter_for_pe",
            "--dedup",
        }:
            values[key] = True
            index += 1
            continue
        if key.startswith("-") and index + 1 < len(args) and not args[index + 1].startswith("-"):
            values[key] = args[index + 1]
            index += 2
            continue
        index += 1
    r1 = _read_text(Path(values["-i"]))
    r2 = _read_text(Path(values["-I"]))
    before = _count_reads(r1) + _count_reads(r2)
    _write_gzip(Path(values["-o"]), r1)
    _write_gzip(Path(values["-O"]), r2)
    Path(values["-h"]).write_text("<html><body>fastp fake report</body></html>\n", encoding="utf-8")
    Path(values["-j"]).write_text(
        json.dumps(
            {
                "summary": {
                    "before_filtering": {"total_reads": before},
                    "after_filtering": {"total_reads": before},
                }
            }
        ),
        encoding="utf-8",
    )
    print("fake fastp ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
