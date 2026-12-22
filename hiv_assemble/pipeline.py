from __future__ import annotations

import shutil
from pathlib import Path

from hiv_assemble.derep import write_derep_fasta
from hiv_assemble.errors import BatchError, CancelledError, SampleError
from hiv_assemble.external import run_cap3, run_flash
from hiv_assemble.pairing import scan_input_folder
from hiv_assemble.reads import fastq_to_fasta_sequences, read_fasta_records, validate_pair, write_fasta
from hiv_assemble.runtime import Toolchain, detect_toolchain
from hiv_assemble.summary import write_batch_summary

DEFAULT_MAX_UNIQUE = 20000


def run_batch(
    input_dir: Path,
    output_dir: Path,
    max_unique: int = DEFAULT_MAX_UNIQUE,
    overwrite: bool = False,
    confirm_overwrite=None,
    progress=None,
    cancel_event=None,
    toolchain: Toolchain | None = None,
) -> str:
    input_dir = input_dir.resolve()
    output_dir = output_dir.resolve()
    if not input_dir.is_dir():
        raise BatchError("输入文件夹不存在")
    if max_unique < 1:
        raise BatchError("去冗余后序列上限必须大于 0")

    scan = scan_input_folder(input_dir)
    unpaired = [path.name for path in scan.unpaired_files]
    conflicts = sorted(scan.conflict_samples)
    if not scan.samples:
        raise BatchError(_empty_batch_message(unpaired, conflicts))

    tools = toolchain or detect_toolchain()
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = [{"sample": sample.name, "status": "pending", "reason": ""} for sample in scan.samples]

    for index, sample in enumerate(scan.samples):
        if cancel_event is not None and cancel_event.is_set():
            _mark_remaining_cancelled(rows, index)
            break
        _report(progress, sample.name, "准备", index, len(scan.samples), tools.cap3_label)
        sample_dir = output_dir / sample.name
        if sample_dir.exists():
            allow = overwrite
            if not allow and confirm_overwrite is not None:
                allow = bool(confirm_overwrite(sample.name))
            if not allow:
                rows[index] = {"sample": sample.name, "status": "skipped", "reason": "结果目录已存在，未覆盖"}
                continue
            shutil.rmtree(sample_dir)
        sample_dir.mkdir(parents=True, exist_ok=True)
        try:
            _run_sample(sample, sample_dir, max_unique, tools, progress, cancel_event, index, len(scan.samples))
            rows[index] = {"sample": sample.name, "status": "success", "reason": ""}
        except CancelledError:
            rows[index] = {"sample": sample.name, "status": "failed", "reason": "用户取消"}
            _mark_remaining_cancelled(rows, index + 1)
            break
        except SampleError as exc:
            rows[index] = {"sample": sample.name, "status": "failed", "reason": str(exc)}
        except Exception as exc:  # noqa: BLE001
            rows[index] = {"sample": sample.name, "status": "failed", "reason": f"未预期错误: {exc}"}

    summary = write_batch_summary(output_dir / "batch_summary.txt", rows, unpaired, conflicts)
    _report(progress, "", "完成", len(scan.samples), len(scan.samples), tools.cap3_label)
    return summary


def _run_sample(sample, sample_dir, max_unique, tools, progress, cancel_event, index, total) -> None:
    _report(progress, sample.name, "核对读段", index, total, tools.cap3_label)
    validate_pair(sample.r1, sample.r2)

    _report(progress, sample.name, "FLASH 合并", index, total, tools.cap3_label)
    merged_fastq = run_flash(tools, sample.r1, sample.r2, sample_dir, cancel_event)
    sequences = fastq_to_fasta_sequences(merged_fastq)
    if not sequences:
        raise SampleError("FLASH 没有合并出任何读段")

    merged_fasta = sample_dir / "merged.fasta"
    write_fasta(merged_fasta, [(f"merged{i}", seq) for i, seq in enumerate(sequences, start=1)])

    _report(progress, sample.name, "去冗余", index, total, tools.cap3_label)
    derep_fasta = sample_dir / "derep.fasta"
    write_derep_fasta(derep_fasta, sequences, max_unique)

    _report(progress, sample.name, "CAP3 组装", index, total, tools.cap3_label)
    cap3_contigs = run_cap3(tools, derep_fasta, sample_dir, cancel_event)
    records = read_fasta_records(cap3_contigs)
    if not records:
        raise SampleError("CAP3 没有产出 contig")
    write_fasta(sample_dir / f"{sample.name}.contigs.fasta", records)


def _mark_remaining_cancelled(rows: list[dict], start: int) -> None:
    for row in rows[start:]:
        if row["status"] == "pending":
            row["status"] = "pending"
            row["reason"] = "未运行"


def _empty_batch_message(unpaired: list[str], conflicts: list[str]) -> str:
    lines = ["没有可分析的样本。"]
    if unpaired:
        lines.append("无法配对文件: " + ", ".join(unpaired))
    if conflicts:
        lines.append("配对冲突: " + ", ".join(conflicts))
    return "\n".join(lines)


def _report(progress, sample, step, index, total, runtime) -> None:
    if progress is not None:
        progress(sample=sample, step=step, index=index, total=total, runtime=runtime)
