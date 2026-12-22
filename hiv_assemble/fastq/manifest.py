from __future__ import annotations

import csv
import json
from pathlib import Path

from hiv_assemble.fastq.models import FolderScan


def write_sample_manifest(output_dir: Path, scan: FolderScan) -> None:
    rows = []
    for sample in scan.samples:
        if not sample.pairs:
            rows.append(
                {
                    "sample": sample.sample,
                    "gene_region": "",
                    "lane": "",
                    "chunk": "",
                    "r1_path": "",
                    "r2_path": "",
                    "naming_format": "",
                    "validation_status": sample.status,
                    "warnings": "; ".join(sample.warnings + sample.errors),
                }
            )
            continue
        for pair in sample.pairs:
            rows.append(
                {
                    "sample": sample.sample,
                    "gene_region": "",
                    "lane": pair.lane or "",
                    "chunk": pair.chunk or "",
                    "r1_path": str(pair.r1),
                    "r2_path": str(pair.r2),
                    "naming_format": pair.naming_format,
                    "validation_status": sample.status,
                    "warnings": "; ".join(sample.warnings + sample.errors),
                }
            )
    csv_path = output_dir / "sample_manifest.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=[
                "sample",
                "gene_region",
                "lane",
                "chunk",
                "r1_path",
                "r2_path",
                "naming_format",
                "validation_status",
                "warnings",
            ],
        )
        writer.writeheader()
        writer.writerows(rows)
    payload = {
        "samples": [
            {
                "sample": sample.sample,
                "status": sample.status,
                "warnings": sample.warnings,
                "errors": sample.errors,
                "pairs": [
                    {
                        "lane": pair.lane,
                        "chunk": pair.chunk,
                        "r1": str(pair.r1),
                        "r2": str(pair.r2),
                        "naming_format": pair.naming_format,
                    }
                    for pair in sample.pairs
                ],
            }
            for sample in scan.samples
        ],
        "unpaired_files": [path.name for path in scan.unpaired_files],
        "ambiguous_files": [path.name for path in scan.ambiguous_files],
        "index_files": [path.name for path in scan.index_files],
        "unsupported_files": [path.name for path in scan.unsupported_files],
    }
    (output_dir / "sample_manifest.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2),
        encoding="utf-8",
    )
