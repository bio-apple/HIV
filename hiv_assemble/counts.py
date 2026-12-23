from __future__ import annotations

import re
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.reads import read_fasta_records, write_fasta

_CLSTR_NAME = re.compile(r">(\S+)\.\.\.")
_INPUT_HEADER = re.compile(r"^(\S+)_count(\d+)_len(\d+)$")


def parse_cluster_counts(clstr_path: Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    members = 0
    representative = ""
    try:
        lines = clstr_path.read_text(encoding="ascii").splitlines()
    except OSError as exc:
        raise SampleError(f"无法读取聚类文件: {clstr_path.name}") from exc
    for raw in lines:
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">Cluster"):
            if representative:
                counts[representative] = members
            members = 0
            representative = ""
            continue
        match = _CLSTR_NAME.search(line)
        if match is None:
            raise SampleError(f"聚类文件格式无效: {clstr_path.name}")
        members += 1
        if line.endswith("*"):
            representative = match.group(1)
    if representative:
        counts[representative] = members
    if not counts:
        raise SampleError("聚类文件中没有代表序列")
    return counts


def write_cap3_input(
    unique_fasta: Path,
    clstr_path: Path,
    output_path: Path,
    min_cluster_count: int,
) -> list[tuple[str, str]]:
    counts = parse_cluster_counts(clstr_path)
    selected: list[tuple[str, str]] = []
    for name, sequence in read_fasta_records(unique_fasta):
        if name not in counts:
            raise SampleError(f"代表序列 {name} 不在聚类文件中")
        count = counts[name]
        if count >= min_cluster_count:
            selected.append((f"{name}_count{count}_len{len(sequence)}", sequence))
    write_fasta(output_path, selected)
    return selected


def annotate_contig_counts(contigs_path: Path, ace_path: Path, cap3_input: Path) -> list[tuple[str, str]]:
    input_counts = _read_input_counts(cap3_input)
    members = _read_ace_members(ace_path)
    annotated: list[tuple[str, str]] = []
    for name, sequence in read_fasta_records(contigs_path):
        if name not in members:
            raise SampleError(f"无法汇总 contig {name} 的来源 count")
        total = 0
        for read_name in members[name]:
            if read_name not in input_counts:
                raise SampleError(f"无法汇总 contig {name} 的来源 count")
            total += input_counts[read_name]
        annotated.append((f"{name}_count{total}_len{len(sequence)}", sequence))
    return annotated


def _read_input_counts(cap3_input: Path) -> dict[str, int]:
    counts: dict[str, int] = {}
    for name, _sequence in read_fasta_records(cap3_input):
        match = _INPUT_HEADER.match(name)
        if match is None:
            raise SampleError(f"CAP3 输入标题无效: {name}")
        counts[name] = int(match.group(2))
    return counts


def _read_ace_members(ace_path: Path) -> dict[str, list[str]]:
    if not ace_path.exists():
        raise SampleError("CAP3 未生成 ACE 文件")
    members: dict[str, list[str]] = {}
    current = ""
    try:
        lines = ace_path.read_text(encoding="ascii", errors="replace").splitlines()
    except OSError as exc:
        raise SampleError(f"无法读取 ACE 文件: {ace_path.name}") from exc
    for raw in lines:
        line = raw.strip()
        if line.startswith("CO "):
            parts = line.split()
            if len(parts) < 2:
                raise SampleError("ACE 文件中的 contig 标题无效")
            current = parts[1]
            members[current] = []
        elif line.startswith("RD ") and current:
            parts = line.split()
            if len(parts) < 2:
                raise SampleError("ACE 文件中的 reads 标题无效")
            members[current].append(parts[1])
    if not members:
        raise SampleError("ACE 文件中没有 contig")
    return members
