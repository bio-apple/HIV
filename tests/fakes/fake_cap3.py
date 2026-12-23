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
            name = raw[1:].split()[0]
            chunks = []
        elif raw.strip():
            chunks.append(raw.strip())
    if name is not None:
        records.append((name, "".join(chunks)))
    out = Path(str(fasta) + ".cap.contigs")
    ace = Path(str(fasta) + ".cap.ace")
    with out.open("w", encoding="ascii") as handle:
        if not records:
            ace.write_text("AS 0 0\n", encoding="ascii")
            return 0
        # Assemble by taking the longest unique sequence as a toy contig.
        sequence = max((seq for _, seq in records), key=len)
        handle.write(">Contig1\n")
        handle.write(sequence + "\n")
    ace_lines = [f"AS 1 {len(records)}", "", f"CO Contig1 {len(sequence)} {len(records)} 0 U", sequence, ""]
    for name, seq in records:
        ace_lines.extend([f"RD {name} {len(seq)} 0 0", seq, ""])
    ace.write_text("\n".join(ace_lines) + "\n", encoding="ascii")
    Path(str(fasta) + ".cap.singlets").write_text("", encoding="ascii")
    print("fake cap3 ok")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
