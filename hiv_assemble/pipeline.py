from __future__ import annotations

import shutil
from pathlib import Path

from hiv_assemble.derep import write_derep_fasta
from hiv_assemble.errors import BatchError, CancelledError, SampleError
from hiv_assemble.external import run_cap3, run_fastp, run_flash
from hiv_assemble.logging_setup import configure_batch_logging
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.pairing import scan_input_folder
from hiv_assemble.reads import fastq_to_fasta_sequences, read_fasta_records, validate_pair, write_fasta
from hiv_assemble.runtime import Toolchain, detect_toolchain
from hiv_assemble.summary import write_batch_summary
from hiv_assemble.versions import DEFAULT_MAX_UNIQUE


def run_batch(
    input_dir: Path,
    output_dir: Path,
    max_unique: int = DEFAULT_MAX_UNIQUE,
    overwrite: bool = False,
    confirm_overwrite=None,
    progress=None,
    cancel_event=None,
    toolchain: Toolchain | None = None,
    options: AnalysisOptions | None = None,
) -> str:
    input_dir = input_dir.resolve()
    output_dir = output_dir.resolve()
    if not input_dir.is_dir():
        raise BatchError("输入文件夹不存在")
    chosen = options or AnalysisOptions(max_unique=max_unique)
    if options is None:
        chosen.max_unique = max_unique
    chosen.validate()

    scan = scan_input_folder(input_dir)
    unpaired = [path.name for path in scan.unpaired_files]
    conflicts = sorted(scan.conflict_samples)
    if not scan.samples:
        raise BatchError(_empty_batch_message(unpaired, conflicts))

    tools = toolchain or detect_toolchain()
    output_dir.mkdir(parents=True, exist_ok=True)
    logger = configure_batch_logging(output_dir)
    runtime = _runtime_text(tools)
    logger.info("开始批次。系统架构：%s", tools.host_arch or "未知")
    logger.info(
        "工具版本：FLASH %s（%s）；fastp %s（%s）；CAP3 %s（%s）",
        tools.flash_version,
        tools.flash_arch or "未知",
        tools.fastp_version,
        tools.fastp_label,
        tools.cap3_version,
        tools.cap3_label,
    )
    rows = [{"sample": sample.name, "status": "pending", "reason": ""} for sample in scan.samples]

    for index, sample in enumerate(scan.samples):
        if cancel_event is not None and cancel_event.is_set():
            _mark_remaining_cancelled(rows, index)
            break
        _report(progress, sample.name, "准备", index, len(scan.samples), runtime)
        sample_dir = output_dir / sample.name
        if sample_dir.exists():
            allow = overwrite
            if not allow and confirm_overwrite is not None:
                allow = bool(confirm_overwrite(sample.name))
            if not allow:
                rows[index] = {"sample": sample.name, "status": "skipped", "reason": "结果目录已存在，未覆盖"}
                logger.info("跳过样本 %s：结果目录已存在，未覆盖", sample.name)
                continue
            shutil.rmtree(sample_dir)
        sample_dir.mkdir(parents=True, exist_ok=True)
        (sample_dir / "versions.txt").write_text(
            (
                f"host {tools.host_arch or '未知'}\n"
                f"FLASH {tools.flash_version} ({tools.flash_arch or '未知'})\n"
                f"fastp {tools.fastp_version} ({tools.fastp_label}, {tools.fastp_arch or '未知'})\n"
                f"CAP3 {tools.cap3_version} ({tools.cap3_label}, {tools.cap3_arch or '未知'})\n"
            ),
            encoding="utf-8",
        )
        try:
            reason = _run_sample(
                sample, sample_dir, chosen, tools, progress, cancel_event, index, len(scan.samples), runtime
            )
            rows[index] = {"sample": sample.name, "status": "success", "reason": reason}
            logger.info("样本 %s 完成。%s", sample.name, reason)
        except CancelledError:
            rows[index] = {"sample": sample.name, "status": "failed", "reason": "用户取消"}
            logger.error("样本 %s 用户取消", sample.name)
            _mark_remaining_cancelled(rows, index + 1)
            break
        except SampleError as exc:
            rows[index] = {"sample": sample.name, "status": "failed", "reason": str(exc)}
            logger.error("%s", exc)
        except Exception as exc:  # noqa: BLE001
            message = f"样本 {sample.name} 出现未预期错误: {exc}"
            rows[index] = {"sample": sample.name, "status": "failed", "reason": message}
            logger.error("%s", message)

    summary = write_batch_summary(output_dir / "batch_summary.txt", rows, unpaired, conflicts)
    logger.info("批次结束")
    _report(progress, "", "完成", len(scan.samples), len(scan.samples), runtime)
    return summary


def _run_sample(sample, sample_dir, options, tools, progress, cancel_event, index, total, runtime) -> str:
    _report(progress, sample.name, "核对读段", index, total, runtime)
    validate_pair(sample.r1, sample.r2, sample_name=sample.name)

    _report(progress, sample.name, "质量控制", index, total, runtime)
    clean_r1, clean_r2, before, after = run_fastp(
        tools, sample.name, sample.r1, sample.r2, sample_dir, cancel_event
    )
    if after == 0:
        raise SampleError(f"样本 {sample.name} 在质量控制后没有剩余读段")
    validate_pair(clean_r1, clean_r2, sample_name=sample.name, after_qc=True)

    _report(progress, sample.name, "FLASH 合并", index, total, runtime)
    merged_fastq = run_flash(tools, clean_r1, clean_r2, sample_dir, cancel_event, options)
    sequences = fastq_to_fasta_sequences(merged_fastq)
    if not sequences:
        raise SampleError("FLASH 没有合并出任何读段")

    merged_fasta = sample_dir / "merged.fasta"
    write_fasta(merged_fasta, [(f"merged{i}", seq) for i, seq in enumerate(sequences, start=1)])

    _report(progress, sample.name, "去冗余", index, total, runtime)
    derep_fasta = sample_dir / "derep.fasta"
    write_derep_fasta(derep_fasta, sequences, options.max_unique)

    _report(progress, sample.name, "CAP3 组装", index, total, runtime)
    cap3_contigs = run_cap3(tools, derep_fasta, sample_dir, cancel_event, options)
    records = read_fasta_records(cap3_contigs)
    if not records:
        raise SampleError("CAP3 没有产出 contig")
    write_fasta(sample_dir / f"{sample.name}.contigs.fasta", records)
    return f"过滤前读段 {before}，过滤后读段 {after}"


def _runtime_text(tools: Toolchain) -> str:
    return f"fastp {tools.fastp_label}；CAP3 {tools.cap3_label}"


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
