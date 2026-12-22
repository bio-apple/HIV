from __future__ import annotations

import gzip
from pathlib import Path

from hiv_assemble.errors import SampleError

ALLOWED_BASES = set("ACGTN")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def open_text(path: Path):
    with path.open("rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="ascii", newline="")
    return path.open("rt", encoding="ascii", newline="")


def read_id_key(header: str) -> str:
    text = header[1:] if header.startswith("@") else header
    token = text.split()[0]
    if token.endswith("/1") or token.endswith("/2"):
        token = token[:-2]
    return token


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def representative_sequence(sequence: str) -> str:
    reverse = reverse_complement(sequence)
    return sequence if sequence <= reverse else reverse


def validate_sequence(sequence: str) -> str:
    sequence = sequence.upper()
    if not sequence:
        raise SampleError("序列为空")
    illegal = sorted({base for base in sequence if base not in ALLOWED_BASES})
    if illegal:
        raise SampleError("发现非法碱基: " + ",".join(illegal))
    return sequence


def iter_fastq(path: Path):
    try:
        with open_text(path) as handle:
            while True:
                header = handle.readline()
                if not header:
                    break
                sequence = handle.readline()
                plus = handle.readline()
                quality = handle.readline()
                if not sequence or not plus or not quality:
                    raise SampleError(f"FASTQ 格式不完整: {path.name}")
                header = header.rstrip("\n\r")
                sequence = sequence.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                quality = quality.rstrip("\n\r")
                if not header.startswith("@"):
                    raise SampleError(f"FASTQ 标题行无效: {path.name}")
                if not plus.startswith("+"):
                    raise SampleError(f"FASTQ 分隔行无效: {path.name}")
                if len(sequence) != len(quality):
                    raise SampleError(f"FASTQ 序列与质量长度不一致: {path.name}")
                yield header, sequence, quality
    except SampleError:
        raise
    except OSError as exc:
        raise SampleError(f"无法读取文件 {path.name}: {exc}") from exc
    except UnicodeDecodeError as exc:
        raise SampleError(f"文件不是有效的 FASTQ 文本: {path.name}") from exc


def validate_pair(r1: Path, r2: Path, sample_name: str = "", after_qc: bool = False) -> int:
    who = f"样本 {sample_name} 的 " if sample_name else ""
    count = 0
    left = iter_fastq(r1)
    right = iter_fastq(r2)
    while True:
        rec1 = next(left, None)
        rec2 = next(right, None)
        if rec1 is None and rec2 is None:
            break
        if rec1 is None or rec2 is None:
            raise SampleError(f"{who}R1 和 R2 文件行数不匹配，请检查文件完整性")
        if read_id_key(rec1[0]) != read_id_key(rec2[0]):
            raise SampleError(f"{who}R1 和 R2 读段名不一致，请检查文件完整性")
        count += 1
    if count == 0:
        if after_qc and sample_name:
            raise SampleError(f"样本 {sample_name} 在质量控制后没有剩余读段")
        raise SampleError(f"{who}FASTQ 中没有读段" if who else "FASTQ 中没有读段")
    return count


def fastq_to_fasta_sequences(path: Path) -> list[str]:
    sequences = []
    for _, sequence, _ in iter_fastq(path):
        sequences.append(validate_sequence(sequence))
    return sequences


def write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    with path.open("w", encoding="ascii", newline="\n") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


def read_fasta_records(path: Path) -> list[tuple[str, str]]:
    records: list[tuple[str, str]] = []
    name = None
    chunks: list[str] = []
    with path.open("rt", encoding="ascii") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(chunks)))
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line)
    if name is not None:
        records.append((name, "".join(chunks)))
    return records
