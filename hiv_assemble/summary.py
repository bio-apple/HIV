from __future__ import annotations

import csv
from pathlib import Path

QC_COLUMNS = (
    ("sample", "sample"),
    ("raw_pairs", "raw_read_pairs"),
    ("clean_reads", "clean_reads"),
    ("primer_pairs", "primer_kept_pairs"),
    ("cap_primer_pairs", "cap_primer_kept_pairs"),
    ("ncap_primer_pairs", "ncap_primer_kept_pairs"),
    ("merged", "merged_reads"),
    ("cap_merged", "cap_merged_reads"),
    ("ncap_merged", "ncap_merged_reads"),
    ("unique", "unique_sequences"),
    ("cap_unique", "cap_unique_sequences"),
    ("ncap_unique", "ncap_unique_sequences"),
    ("filtered", "filtered_sequences"),
    ("cap_filtered", "cap_filtered_sequences"),
    ("ncap_filtered", "ncap_filtered_sequences"),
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
    "cap_primer_pairs",
    "ncap_primer_pairs",
    "merged",
    "cap_merged",
    "ncap_merged",
    "unique",
    "cap_unique",
    "ncap_unique",
    "filtered",
    "cap_filtered",
    "ncap_filtered",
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


OLD_RESULT_LABEL = "旧结果"
OVERVIEW_STATUS_TEXT = {
    "success": "成功",
    "failed": "失败",
    "skipped": "跳过",
    "not_run": "未运行",
}


def _summary_mtime(folder: Path) -> float:
    times = []
    for name in ("batch_summary.csv", "batch_summary.txt"):
        path = folder / name
        if path.is_file():
            times.append(path.stat().st_mtime)
    return max(times) if times else 0.0


def batch_status_counts(folder: Path) -> dict[str, int] | None:
    csv_path = folder / "batch_summary.csv"
    txt_path = folder / "batch_summary.txt"
    if not csv_path.is_file() and not txt_path.is_file():
        return None
    counts = {"success": 0, "failed": 0, "skipped": 0, "not_run": 0}
    if not csv_path.is_file():
        return counts
    rows = read_qc_table(csv_path)
    if not rows:
        return counts
    headers = rows[0]
    try:
        status_index = headers.index("status")
    except ValueError:
        return counts
    for row in rows[1:]:
        if status_index >= len(row):
            continue
        status = row[status_index]
        if status in counts:
            counts[status] += 1
    return counts


def list_analysis_records(output_dir: Path | None) -> list[dict]:
    if output_dir is None or not output_dir.is_dir():
        return []
    records: list[dict] = []
    root_counts = batch_status_counts(output_dir)
    if root_counts is not None:
        records.append(
            {
                "batch_name": "",
                "label": OLD_RESULT_LABEL,
                "success": root_counts["success"],
                "failed": root_counts["failed"],
                "skipped": root_counts["skipped"],
                "not_run": root_counts["not_run"],
                "samples": _record_sample_count(root_counts),
                "has_summary": True,
                "mtime": _summary_mtime(output_dir),
            }
        )
    for child in output_dir.iterdir():
        if not child.is_dir():
            continue
        counts = batch_status_counts(child)
        if counts is None:
            continue
        records.append(
            {
                "batch_name": child.name,
                "label": child.name,
                "success": counts["success"],
                "failed": counts["failed"],
                "skipped": counts["skipped"],
                "not_run": counts["not_run"],
                "samples": _record_sample_count(counts),
                "has_summary": True,
                "mtime": _summary_mtime(child),
            }
        )
    records.sort(key=lambda item: item["mtime"], reverse=True)
    return records


def _record_sample_count(counts: dict[str, int]) -> int:
    return counts["success"] + counts["failed"] + counts["skipped"] + counts["not_run"]


def overview_totals(records: list[dict]) -> dict[str, int]:
    return {
        "batches": len(records),
        "samples": sum(int(record.get("samples", 0)) for record in records),
        "success": sum(int(record.get("success", 0)) for record in records),
        "failed": sum(int(record.get("failed", 0)) for record in records),
    }


def default_overview_record(records: list[dict], current_batch_name: str) -> dict | None:
    if not records:
        return None
    current = current_batch_name.strip()
    if current:
        for record in records:
            if record["batch_name"] == current:
                return record
    return records[0]


def overview_status_text(status: str) -> str:
    return OVERVIEW_STATUS_TEXT.get(status, status)


def read_overview_sample_rows(folder: Path) -> list[tuple[str, str, str]] | None:
    csv_path = folder / "batch_summary.csv"
    if not csv_path.is_file():
        return None
    rows = read_qc_table(csv_path)
    if not rows:
        return []
    headers = rows[0]
    try:
        sample_index = headers.index("sample")
        status_index = headers.index("status")
        note_index = headers.index("note")
    except ValueError:
        return []
    samples: list[tuple[str, str, str]] = []
    for row in rows[1:]:
        sample = row[sample_index] if sample_index < len(row) else ""
        status = row[status_index] if status_index < len(row) else ""
        note = row[note_index] if note_index < len(row) else ""
        samples.append((sample, overview_status_text(status), note))
    return samples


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
