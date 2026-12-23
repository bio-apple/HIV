from __future__ import annotations

import csv
from pathlib import Path

QC_COLUMNS = (
    ("sample", "sample"),
    ("raw_pairs", "raw_read_pairs"),
    ("clean_reads", "clean_reads"),
    ("primer_pairs", "primer_kept_pairs"),
    ("merged", "merged_reads"),
    ("unique", "unique_sequences"),
    ("filtered", "filtered_sequences"),
    ("contigs", "contigs"),
    ("status_text", "status"),
    ("note", "note"),
)
STATUS_TEXT = {
    "success": "success",
    "failed": "failed",
    "skipped": "skipped",
    "pending": "not_run",
}
COUNT_KEYS = (
    "raw_pairs",
    "clean_reads",
    "primer_pairs",
    "merged",
    "unique",
    "filtered",
    "contigs",
)


def empty_qc() -> dict:
    return {key: None for key in COUNT_KEYS} | {"warnings": []}


def write_batch_summary(path: Path, rows: list[dict], unpaired: list[str], conflicts: list[str]) -> str:
    lines = ["HIV 扩增子组装批次清单", ""]
    groups = (
        ("成功", "success"),
        ("失败", "failed"),
        ("跳过", "skipped"),
        ("未运行", "pending"),
    )
    for title, status in groups:
        lines.append(f"{title}:")
        items = [row for row in rows if row["status"] == status]
        if not items:
            lines.append("  （无）")
        for row in items:
            detail = f"  {row['sample']}"
            if row.get("reason"):
                detail += f"  {row['reason']}"
            lines.append(detail)
        lines.append("")
    lines.append("无法配对文件:")
    if unpaired:
        lines.extend(f"  {name}" for name in unpaired)
    else:
        lines.append("  （无）")
    lines.append("")
    lines.append("配对冲突:")
    if conflicts:
        lines.extend(f"  {name}" for name in conflicts)
    else:
        lines.append("  （无）")
    text = "\n".join(lines) + "\n"
    path.write_text(text, encoding="utf-8")
    return text


def write_sample_summary(path: Path, row: dict) -> None:
    write_qc_table(path, [row])


def write_batch_qc_summary(path: Path, rows: list[dict]) -> None:
    write_qc_table(path, rows)


def write_qc_table(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow([title for _key, title in QC_COLUMNS])
        for row in rows:
            writer.writerow([_cell(row, key) for key, _title in QC_COLUMNS])


def read_qc_table(path: Path) -> list[list[str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return [list(row) for row in csv.reader(handle)]


def format_qc_display_row(headers: list[str], row: list[str]) -> list[str]:
    count_headers = {title for key, title in QC_COLUMNS if key in COUNT_KEYS}
    formatted = []
    for header, value in zip(headers, row):
        if header in count_headers and value.isdigit():
            formatted.append(f"{int(value):,}")
        else:
            formatted.append(value)
    if len(row) > len(headers):
        formatted.extend(row[len(headers) :])
    return formatted


def _cell(row: dict, key: str) -> str:
    if key == "status_text":
        return STATUS_TEXT.get(row.get("status", ""), "")
    if key == "note":
        return str(row.get("note") or "")
    if key == "sample":
        return str(row.get("sample") or "")
    value = row.get(key)
    if value is None:
        return ""
    return str(value)
