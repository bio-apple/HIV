from __future__ import annotations

from collections import Counter

from hiv_assemble.errors import SampleError
from hiv_assemble.reads import representative_sequence, validate_sequence, write_fasta


def dereplicate(sequences: list[str], max_unique: int) -> list[tuple[str, str]]:
    counts: Counter[str] = Counter()
    for sequence in sequences:
        counts[representative_sequence(validate_sequence(sequence))] += 1

    if not counts:
        raise SampleError("FLASH 没有合并出任何读段")
    if len(counts) > max_unique:
        raise SampleError(
            f"去冗余后序列条数为 {len(counts)}，超过上限 {max_unique}"
        )

    ordered = sorted(counts.items(), key=lambda item: (-item[1], item[0]))
    records = []
    for index, (sequence, count) in enumerate(ordered, start=1):
        records.append((f"seq{index}_{count}_{len(sequence)}", sequence))
    return records


def write_derep_fasta(path, sequences: list[str], max_unique: int) -> int:
    records = dereplicate(sequences, max_unique)
    write_fasta(path, records)
    return len(records)
