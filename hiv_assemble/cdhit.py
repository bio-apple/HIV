from __future__ import annotations

from hiv_assemble.errors import SampleError
from hiv_assemble.reads import validate_sequence


def records_from_clusters(sequences_by_id: dict[str, str], clusters: list[list[str]]) -> list[tuple[str, str]]:
    grouped: list[tuple[str, int]] = []
    for members in clusters:
        if not members:
            continue
        if members[0] not in sequences_by_id:
            raise SampleError(f"聚类结果中的序列不在合并读段 FASTA 中: {members[0]}")
        representative = validate_sequence(sequences_by_id[members[0]])
        grouped.append((representative, len(members)))
    if not grouped:
        raise SampleError("FLASH 没有合并出任何读段")
    grouped.sort(key=lambda item: (-item[1], item[0]))
    records = []
    for index, (sequence, count) in enumerate(grouped, start=1):
        records.append((f"seq{index}_{count}_{len(sequence)}", sequence))
    return records


def parse_cdhit_clusters(path) -> list[list[str]]:
    clusters: list[list[str]] = []
    current: list[str] = []
    with open(path, encoding="ascii", errors="replace") as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">Cluster"):
                if current:
                    clusters.append(current)
                current = []
                continue
            marker = line.find(">")
            if marker < 0:
                raise SampleError(f"无法解析 cd-hit-est 聚类文件: {path}")
            name = line[marker + 1 :].split("...")[0].split()[0]
            current.append(name)
    if current:
        clusters.append(current)
    return clusters
