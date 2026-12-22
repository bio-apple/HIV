from __future__ import annotations

import json
import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.primers import reverse_complement_primer
from hiv_assemble.runtime import (
    Toolchain,
    copy_if_needed,
    native_path,
    prepare_work_paths,
    run_logged,
)
from hiv_assemble.versions import CDHIT_MIN_LENGTH, PRIMER_MISMATCH_RATE


def run_cutadapt(
    toolchain: Toolchain,
    sample_name: str,
    r1: Path,
    r2: Path,
    sample_dir: Path,
    forward: str,
    reverse: str,
    cancel_event,
) -> tuple[Path, Path, int, int]:
    if not toolchain.cutadapt_command:
        raise SampleError("未找到 cutadapt")
    out_r1 = sample_dir / f"{sample_name}.primer_R1.fastq.gz"
    out_r2 = sample_dir / f"{sample_name}.primer_R2.fastq.gz"
    report = sample_dir / f"{sample_name}.cutadapt.json"
    work_r1, work_r2, work_dir, cleanup = prepare_work_paths(r1, r2, sample_dir)
    work_out1 = work_dir / out_r1.name
    work_out2 = work_dir / out_r2.name
    work_json = work_dir / report.name
    command = toolchain.cutadapt_command + [
        "-a",
        f"^{forward}...{reverse_complement_primer(reverse)}",
        "-A",
        f"^{reverse}...{reverse_complement_primer(forward)}",
        "-e",
        str(PRIMER_MISMATCH_RATE),
        "-m",
        str(CDHIT_MIN_LENGTH),
        "--discard-untrimmed",
        "--json",
        native_path(work_json),
        "-o",
        native_path(work_out1),
        "-p",
        native_path(work_out2),
        native_path(work_r1),
        native_path(work_r2),
    ]
    try:
        run_logged(command, sample_dir / "cutadapt.log", cancel_event, env=None, cwd=work_dir)
        copy_if_needed(work_out1, out_r1)
        copy_if_needed(work_out2, out_r2)
        copy_if_needed(work_json, report)
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
    if not out_r1.exists() or not out_r2.exists() or not report.exists():
        raise SampleError("cutadapt 未生成去引物读段或 JSON 报告")
    kept, dropped = read_cutadapt_counts(report)
    return out_r1, out_r2, kept, dropped


def read_cutadapt_counts(path: Path) -> tuple[int, int]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        counts = data["read_counts"]
        kept = int(counts["output"])
        total = int(counts["input"])
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise SampleError(f"无法读取 cutadapt JSON 报告: {path.name}") from exc
    return kept, total - kept
