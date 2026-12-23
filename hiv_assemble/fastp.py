from __future__ import annotations

import json
import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.runtime import (
    Toolchain,
    copy_if_needed,
    prepare_work_paths,
    run_logged,
    tool_path,
)

ROUND1_FLAGS = [
    "--qualified_quality_phred",
    "20",
    "--unqualified_percent_limit",
    "10",
    "--n_base_limit",
    "5",
    "--cut_front",
    "--cut_front_window_size",
    "4",
    "--cut_front_mean_quality",
    "20",
    "--cut_tail",
    "--cut_tail_window_size",
    "4",
    "--cut_tail_mean_quality",
    "20",
    "--correction",
    "--detect_adapter_for_pe",
    "--dedup",
]
ROUND2_FLAGS = [
    "--cut_front",
    "--cut_front_window_size",
    "1",
    "--cut_front_mean_quality",
    "20",
    "--cut_tail",
    "--cut_tail_window_size",
    "1",
    "--cut_tail_mean_quality",
    "20",
]


def run_fastp(
    toolchain: Toolchain,
    sample_name: str,
    r1: Path,
    r2: Path,
    sample_dir: Path,
    cancel_event,
) -> tuple[Path, Path, int, int | None]:
    clean_r1 = sample_dir / f"{sample_name}.clean_R1.fastq.gz"
    clean_r2 = sample_dir / f"{sample_name}.clean_R2.fastq.gz"
    before, after = _run_fastp_pass(
        toolchain,
        r1,
        r2,
        clean_r1,
        clean_r2,
        sample_dir / f"{sample_name}.fastp.html",
        sample_dir / f"{sample_name}.fastp.json",
        sample_dir / "fastp.log",
        ROUND1_FLAGS,
        cancel_event,
    )
    if after == 0:
        return clean_r1, clean_r2, before, None

    round2_r1 = sample_dir / f"{sample_name}.fastp2_R1.fastq.gz"
    round2_r2 = sample_dir / f"{sample_name}.fastp2_R2.fastq.gz"
    _before2, after2 = _run_fastp_pass(
        toolchain,
        clean_r1,
        clean_r2,
        round2_r1,
        round2_r2,
        sample_dir / f"{sample_name}.fastp2.html",
        sample_dir / f"{sample_name}.fastp2.json",
        sample_dir / "fastp2.log",
        ROUND2_FLAGS,
        cancel_event,
    )
    shutil.copy2(round2_r1, clean_r1)
    shutil.copy2(round2_r2, clean_r2)
    round2_r1.unlink(missing_ok=True)
    round2_r2.unlink(missing_ok=True)
    return clean_r1, clean_r2, before, after2


def _run_fastp_pass(
    toolchain: Toolchain,
    r1: Path,
    r2: Path,
    clean_r1: Path,
    clean_r2: Path,
    html: Path,
    report: Path,
    log_path: Path,
    flags: list[str],
    cancel_event,
) -> tuple[int, int]:
    work_r1, work_r2, work_dir, cleanup = prepare_work_paths(r1, r2, log_path.parent)
    out1 = work_dir / clean_r1.name
    out2 = work_dir / clean_r2.name
    out_html = work_dir / html.name
    out_json = work_dir / report.name
    command = toolchain.fastp_command + [
        "-i",
        tool_path(toolchain.fastp_mode, work_r1),
        "-I",
        tool_path(toolchain.fastp_mode, work_r2),
        "-o",
        tool_path(toolchain.fastp_mode, out1),
        "-O",
        tool_path(toolchain.fastp_mode, out2),
        "-h",
        tool_path(toolchain.fastp_mode, out_html),
        "-j",
        tool_path(toolchain.fastp_mode, out_json),
        *flags,
    ]
    try:
        run_logged(command, log_path, cancel_event, env=None, cwd=_fastp_cwd(toolchain))
        copy_if_needed(out1, clean_r1)
        copy_if_needed(out2, clean_r2)
        copy_if_needed(out_html, html)
        copy_if_needed(out_json, report)
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
    if not clean_r1.exists() or not clean_r2.exists() or not report.exists():
        raise SampleError("fastp 未生成清洁 reads 或 JSON 报告")
    return read_fastp_counts(report)


def read_fastp_counts(path: Path) -> tuple[int, int]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        summary = data["summary"]
        before = int(summary["before_filtering"]["total_reads"])
        after = int(summary["after_filtering"]["total_reads"])
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise SampleError(f"无法读取 fastp JSON 报告: {path.name}") from exc
    return before, after


def _fastp_cwd(toolchain: Toolchain) -> Path | None:
    if toolchain.fastp_mode == "windows" and toolchain.fastp_command:
        return Path(toolchain.fastp_command[0]).parent
    return None
