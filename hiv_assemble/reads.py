from __future__ import annotations

import gzip
from pathlib import Path

from hiv_assemble.errors import CancelledError, SampleError
from hiv_assemble.fastq.header_parser import parse_header

ALLOWED_BASES = set("ACGTN")
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def open_text(path: Path):
    with path.open("rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="ascii", newline="")
    return path.open("rt", encoding="ascii", newline="")


def read_id_key(header: str) -> str:
    return parse_header(header).read_id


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
    except (OSError, EOFError) as exc:
        raise SampleError(f"无法读取文件 {path.name}: {exc}") from exc
    except UnicodeDecodeError as exc:
        raise SampleError(f"文件不是有效的 FASTQ 文本: {path.name}") from exc


def validate_pair(
    r1: Path,
    r2: Path,
    sample_name: str = "",
    after_qc: bool = False,
    mode: str = "strict",
    sample_size: int = 10000,
    cancel_event=None,
) -> tuple[int, list[str]]:
    who = f"样本 {sample_name}" if sample_name else "样本"
    limit = None if mode == "strict" else sample_size if mode == "sampled" else 1000
    count = 0
    checked = 0
    saw_direction = False
    warnings: list[str] = []
    left = iter_fastq(r1)
    right = iter_fastq(r2)
    while True:
        if cancel_event is not None and cancel_event.is_set():
            raise CancelledError("用户取消")
        rec1 = next(left, None)
        rec2 = next(right, None)
        if rec1 is None and rec2 is None:
            break
        if rec1 is None or rec2 is None:
            label = f"{who} 的 " if sample_name else ""
            raise SampleError(f"{label}R1 和 R2 文件行数不匹配，请检查文件完整性")
        count += 1
        if limit is not None and checked >= limit:
            continue
        checked += 1
        info1 = parse_header(rec1[0])
        info2 = parse_header(rec2[0])
        if info1.contradictory or info2.contradictory:
            raise SampleError(f"{who}: FASTQ 标题中的读段方向互相矛盾。")
        if info1.read_id != info2.read_id:
            raise SampleError(f"{who}: R1 和 R2 读段标识不一致。")
        if info1.direction is not None:
            saw_direction = True
            if info1.direction != 1:
                raise SampleError(f"{who}: R1 文件中的读段被标记为 Read {info1.direction}。")
        if info2.direction is not None:
            saw_direction = True
            if info2.direction != 2:
                raise SampleError(f"{who}: R2 文件中的读段被标记为 Read {info2.direction}。")
    if count == 0:
        if after_qc and sample_name:
            raise SampleError(f"样本 {sample_name} 在质量控制后没有剩余读段")
        raise SampleError(f"{who} 的 FASTQ 中没有读段" if sample_name else "FASTQ 中没有读段")
    if not saw_direction:
        warnings.append(f"{who}: 标题没有读段方向标记，已按读段标识核对，无法确认 R1/R2 方向。")
    return count, warnings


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


def concatenate_fastq(paths: list[Path], destination: Path) -> None:
    with gzip.open(destination, "wt", encoding="ascii", newline="\n") as out:
        for path in paths:
            with open_text(path) as handle:
                while True:
                    chunk = handle.read(1024 * 1024)
                    if not chunk:
                        break
                    out.write(chunk)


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
