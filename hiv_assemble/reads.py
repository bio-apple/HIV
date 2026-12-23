from __future__ import annotations

import gzip
from pathlib import Path

from hiv_assemble.errors import CancelledError, SampleError
from hiv_assemble.fastq.header_parser import parse_header

ALLOWED_BASES = set("ACGTN")


def _gzip_name(path: Path) -> bool | None:
    lower = path.name.lower()
    if lower.endswith(".fastq.gz") or lower.endswith(".fq.gz"):
        return True
    if lower.endswith(".fastq") or lower.endswith(".fq"):
        return False
    return None


def open_text(path: Path):
    try:
        with path.open("rb") as handle:
            magic = handle.read(2)
    except OSError as exc:
        raise SampleError(f"无法读取文件 {path.name}: {exc}") from exc
    is_gzip = magic == b"\x1f\x8b"
    expected = _gzip_name(path)
    if expected is True and not is_gzip:
        raise SampleError(f"扩展名与内容不符: {path.name} 不是 gzip 文件")
    if expected is False and is_gzip:
        raise SampleError(f"扩展名与内容不符: {path.name} 实际是 gzip 文件")
    if is_gzip:
        return gzip.open(path, "rt", encoding="ascii", newline="")
    return path.open("rt", encoding="ascii", newline="")


def read_id_key(header: str) -> str:
    return parse_header(header).read_id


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
                    raise SampleError(f"FASTQ 不完整: {path.name}")
                header = header.rstrip("\n\r")
                sequence = sequence.rstrip("\n\r")
                plus = plus.rstrip("\n\r")
                quality = quality.rstrip("\n\r")
                if not header.startswith("@"):
                    raise SampleError(f"FASTQ 不完整: {path.name} 标题行无效")
                if not plus.startswith("+"):
                    raise SampleError(f"FASTQ 不完整: {path.name} 分隔行无效")
                if len(sequence) != len(quality):
                    raise SampleError(f"FASTQ 不完整: {path.name} 序列与质量长度不一致")
                yield header, sequence, quality
    except SampleError:
        raise
    except (OSError, EOFError, gzip.BadGzipFile) as exc:
        if _gzip_name(path) is True or path.name.lower().endswith(".gz"):
            raise SampleError(f"gzip 文件损坏: {path.name}") from exc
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
            count1 = count + (0 if rec1 is None else 1)
            count2 = count + (0 if rec2 is None else 1)
            if rec1 is None:
                for _ in right:
                    if cancel_event is not None and cancel_event.is_set():
                        raise CancelledError("用户取消")
                    count2 += 1
            else:
                for _ in left:
                    if cancel_event is not None and cancel_event.is_set():
                        raise CancelledError("用户取消")
                    count1 += 1
            raise SampleError(
                f"{who} 的 R1 和 R2 reads 数量不一致：{r1.name} 有 {count1} 条，{r2.name} 有 {count2} 条"
            )
        count += 1
        if limit is not None and checked >= limit:
            continue
        checked += 1
        info1 = parse_header(rec1[0])
        info2 = parse_header(rec2[0])
        if info1.contradictory or info2.contradictory:
            raise SampleError(f"{who}: FASTQ 标题中的 reads 方向互相矛盾。")
        if info1.read_id != info2.read_id:
            raise SampleError(f"{who}: R1 和 R2 reads 标识不一致。")
        if info1.direction is not None:
            saw_direction = True
            if info1.direction != 1:
                raise SampleError(f"{who}: R1 文件中的 reads 被标记为 Read {info1.direction}。")
        if info2.direction is not None:
            saw_direction = True
            if info2.direction != 2:
                raise SampleError(f"{who}: R2 文件中的 reads 被标记为 Read {info2.direction}。")
    if count == 0:
        if after_qc and sample_name:
            raise SampleError(f"样本 {sample_name} 在质量控制后没有剩余 reads")
        raise SampleError(f"{who} 的 FASTQ 中没有 reads" if sample_name else "FASTQ 中没有 reads")
    if not saw_direction:
        warnings.append(f"{who}: 标题没有 reads 方向标记，已按 reads 标识核对，无法确认 R1/R2 方向。")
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
