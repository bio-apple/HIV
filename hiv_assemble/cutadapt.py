from __future__ import annotations

import gzip
import json
import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.primers import PrimerPair, reverse_complement_primer
from hiv_assemble.reads import iter_fastq, read_id_key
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
    primer_pairs: list[PrimerPair],
    cancel_event,
) -> dict[str, tuple[Path, Path, int]]:
    if not toolchain.cutadapt_command:
        raise SampleError("未找到 cutadapt")
    if not primer_pairs:
        raise SampleError("去引物需要至少一对引物")

    temp_dir = sample_dir / "primer_pairs"
    if temp_dir.exists():
        shutil.rmtree(temp_dir)
    temp_dir.mkdir(parents=True, exist_ok=True)
    kept = {
        "CAP": ({}, {}),
        "NCAP": ({}, {}),
    }
    pair_stats: list[dict[str, int | str]] = []
    log_chunks: list[str] = []
    input_pairs = 0
    try:
        for index, pair in enumerate(primer_pairs, start=1):
            pair_dir = temp_dir / f"pair{index}"
            pair_dir.mkdir()
            pair_r1 = pair_dir / f"{sample_name}.primer_R1.fastq.gz"
            pair_r2 = pair_dir / f"{sample_name}.primer_R2.fastq.gz"
            pair_json = pair_dir / f"{sample_name}.cutadapt.json"
            pair_log = pair_dir / "cutadapt.log"
            pair_kept, pair_dropped = _run_cutadapt_pair(
                toolchain,
                r1,
                r2,
                pair_r1,
                pair_r2,
                pair_json,
                pair_log,
                (pair.forward, pair.reverse),
                cancel_event,
                pair_dir,
            )
            input_pairs = pair_kept + pair_dropped
            kept_r1, kept_r2 = kept[pair.group]
            before = len(kept_r1)
            _collect_trimmed_pairs(pair_r1, pair_r2, kept_r1, kept_r2, kept)
            assigned = len(kept_r1) - before
            pair_stats.append(
                {
                    "pair": index,
                    "group": pair.group,
                    "forward": pair.forward,
                    "reverse": pair.reverse,
                    "kept": assigned,
                    "dropped": pair_dropped,
                }
            )
            log_chunks.append(
                f"===== pair {index} {pair.group} =====\n" + pair_log.read_text(encoding="utf-8", errors="replace")
            )
        outputs: dict[str, tuple[Path, Path, int]] = {}
        for group, (kept_r1, kept_r2) in kept.items():
            prefix = sample_name if group == "CAP" else f"{sample_name}.ncap"
            out_r1 = sample_dir / f"{prefix}.primer_R1.fastq.gz"
            out_r2 = sample_dir / f"{prefix}.primer_R2.fastq.gz"
            _write_fastq(out_r1, kept_r1)
            _write_fastq(out_r2, kept_r2)
            outputs[group] = (out_r1, out_r2, len(kept_r1))
        kept_pairs = outputs["CAP"][2] + outputs["NCAP"][2]
        report = {
            "read_counts": {"input": input_pairs, "output": kept_pairs},
            "cap_kept_pairs": outputs["CAP"][2],
            "ncap_kept_pairs": outputs["NCAP"][2],
            "primer_pairs": pair_stats,
        }
        (sample_dir / f"{sample_name}.cutadapt.json").write_text(
            json.dumps(report, ensure_ascii=False, indent=2) + "\n",
            encoding="utf-8",
        )
        (sample_dir / "cutadapt.log").write_text("\n".join(log_chunks), encoding="utf-8")
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)
    return outputs


def _run_cutadapt_pair(
    toolchain: Toolchain,
    r1: Path,
    r2: Path,
    out_r1: Path,
    out_r2: Path,
    report: Path,
    log_path: Path,
    primer_pair: tuple[str, str],
    cancel_event,
    work_parent: Path,
) -> tuple[int, int]:
    forward, reverse = primer_pair
    work_r1, work_r2, work_dir, cleanup = prepare_work_paths(r1, r2, work_parent)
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
        run_logged(command, log_path, cancel_event, env=None, cwd=work_dir)
        copy_if_needed(work_out1, out_r1)
        copy_if_needed(work_out2, out_r2)
        copy_if_needed(work_json, report)
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
    if not out_r1.exists() or not out_r2.exists() or not report.exists():
        raise SampleError("cutadapt 未生成去引物 reads 或 JSON 报告")
    return read_cutadapt_counts(report)


def _collect_trimmed_pairs(
    r1: Path,
    r2: Path,
    kept_r1: dict[str, tuple[str, str, str]],
    kept_r2: dict[str, tuple[str, str, str]],
    all_kept: dict[str, tuple[dict, dict]],
) -> None:
    left = list(iter_fastq(r1))
    right = list(iter_fastq(r2))
    if len(left) != len(right):
        raise SampleError("去引物后的 R1 和 R2 条数不一致")
    claimed = set()
    for group_r1, _group_r2 in all_kept.values():
        claimed.update(group_r1)
    for rec1, rec2 in zip(left, right):
        key = read_id_key(rec1[0])
        if key != read_id_key(rec2[0]):
            raise SampleError("去引物后的 R1 和 R2 reads 标识不一致")
        if key in claimed:
            continue
        kept_r1[key] = rec1
        kept_r2[key] = rec2
        claimed.add(key)


def _write_fastq(path: Path, records: dict[str, tuple[str, str, str]]) -> None:
    with gzip.open(path, "wt", encoding="ascii") as handle:
        for header, sequence, quality in records.values():
            handle.write(f"{header}\n{sequence}\n+\n{quality}\n")


def read_cutadapt_counts(path: Path) -> tuple[int, int]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        counts = data["read_counts"]
        kept = int(counts["output"])
        total = int(counts["input"])
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise SampleError(f"无法读取 cutadapt JSON 报告: {path.name}") from exc
    return kept, total - kept
