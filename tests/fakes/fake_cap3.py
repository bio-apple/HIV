#!/usr/bin/env python3
"""Minimal CAP3 stand-in for tests: write one contig per input record."""

from pathlib import Path
import sys


def main() -> int:
    fasta = next(Path(arg) for arg in sys.argv[1:] if Path(arg).is_file())
    records = []
    name = None
    chunks = []
    for raw in fasta.read_text(encoding="ascii").splitlines():
        if raw.startswith(">"):
            if name is not None:
                records.append((name, "".join(chunks)))
            name = raw[1:]
            chunks = []
        elif raw.strip():
            chunks.append(raw.strip())
    if name is not None:
        records.append((name, "".join(chunks)))
    out = Path(str(fasta) + ".cap.contigs")
    with out.open("w", encoding="ascii") as handle:
        if not records:
            return 0
        # Assemble by taking the longest unique sequence as a toy contig.
        sequence = max((seq for _, seq in records), key=len)
        handle.write(">Contig1\n")
        handle.write(sequence + "\n")
    Path(str(fasta) + ".cap.singlets").write_text("", encoding="ascii")
    print("fake cap3 ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
