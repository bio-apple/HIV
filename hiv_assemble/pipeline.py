from __future__ import annotations

import shutil
from pathlib import Path

from hiv_assemble.cap3 import run_cap3
from hiv_assemble.cd_hit_est import run_cdhit_est
from hiv_assemble.counts import annotate_contig_counts, write_cap3_input
from hiv_assemble.cutadapt import run_cutadapt
from hiv_assemble.errors import BatchError, CancelledError, SampleError
from hiv_assemble.fastp import run_fastp
from hiv_assemble.flash import run_flash
from hiv_assemble.fastq.manifest import write_sample_manifest
from hiv_assemble.fastq.pairing import apply_manual_pair, scan_fastq_files, scan_fastq_folder
from hiv_assemble.input_selection import MISSING_FILES, missing_files
from hiv_assemble.logging_setup import configure_batch_logging
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.pairing import SamplePair
from hiv_assemble.paths import prepare_output_dir, require_existing_file, require_input_dir
from hiv_assemble.reads import (
    concatenate_fastq,
    fastq_to_fasta_sequences,
    read_fasta_records,
    validate_pair,
    write_fasta,
)
from hiv_assemble.runtime import Toolchain, detect_toolchain
from hiv_assemble.summary import empty_qc, write_batch_qc_summary, write_batch_summary, write_sample_summary
from hiv_assemble.versions import DEFAULT_MAX_UNIQUE, MERGED_MIN_LENGTH


def run_batch(
    input_dir: Path | None,
    output_dir: Path,
    max_unique: int = DEFAULT_MAX_UNIQUE,
    overwrite: bool = False,
    confirm_overwrite=None,
    progress=None,
    cancel_event=None,
    toolchain: Toolchain | None = None,
    options: AnalysisOptions | None = None,
    manual_pairs: list[tuple[str, Path, Path]] | None = None,
    input_files: list[Path] | None = None,
) -> str:
    output_dir = prepare_output_dir(output_dir)
    chosen = options or AnalysisOptions(max_unique=max_unique)
    if options is None:
        chosen.max_unique = max_unique
    chosen.validate()

    if input_files:
        absent = missing_files(list(input_files))
        if absent:
            raise BatchError(MISSING_FILES.format(names="、".join(path.name for path in absent)))
        folder_scan = scan_fastq_files(list(input_files))
    else:
        input_dir = require_input_dir(input_dir)
        folder_scan = scan_fastq_folder(input_dir)
    for sample_name, r1, r2 in manual_pairs or []:
        apply_manual_pair(
            folder_scan,
            sample_name,
            require_existing_file(r1, "R1 文件"),
            require_existing_file(r2, "R2 文件"),
        )
    scan = _scan_from_folder(folder_scan)
    unpaired = [path.name for path in scan.unpaired_files]
    conflicts = sorted(scan.conflict_samples)
    if not scan.samples:
        raise BatchError(_empty_batch_message(unpaired, conflicts))

    tools = toolchain or detect_toolchain()
    output_dir.mkdir(parents=True, exist_ok=True)
    write_sample_manifest(output_dir, folder_scan)
    logger = configure_batch_logging(output_dir)
    runtime = _runtime_text(tools)
    logger.info("开始批次。系统架构：%s", tools.host_arch or "未知")
    logger.info(
        "工具版本：FLASH %s（%s）；fastp %s（%s）；cutadapt %s；cd-hit-est %s；CAP3 %s（%s）",
        tools.flash_version,
        tools.flash_arch or "未知",
        tools.fastp_version,
        tools.fastp_label,
        tools.cutadapt_version or "未记录",
        tools.cdhit_version or "未记录",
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
                rows[index] = {
                    "sample": sample.name,
                    "status": "skipped",
                    "reason": "结果目录已存在，未覆盖",
                    "note": "result directory already exists, not overwritten",
                }
                logger.info("跳过样本 %s：结果目录已存在，未覆盖", sample.name)
                continue
            shutil.rmtree(sample_dir)
        sample_dir.mkdir(parents=True, exist_ok=True)
        (sample_dir / "versions.txt").write_text(
            (
                f"host {tools.host_arch or '未知'}\n"
                f"FLASH {tools.flash_version} ({tools.flash_arch or '未知'})\n"
                f"fastp {tools.fastp_version} ({tools.fastp_label}, {tools.fastp_arch or '未知'})\n"
                f"cutadapt {tools.cutadapt_version or '未记录'} ({tools.cutadapt_label or '未记录'})\n"
                f"cd-hit-est {tools.cdhit_version or '未记录'} ({tools.cdhit_label or '未记录'})\n"
                f"CAP3 {tools.cap3_version} ({tools.cap3_label}, {tools.cap3_arch or '未知'})\n"
            ),
            encoding="utf-8",
        )
        qc = empty_qc()
        try:
            reason = _run_sample(
                sample,
                sample_dir,
                chosen,
                tools,
                progress,
                cancel_event,
                index,
                len(scan.samples),
                runtime,
                logger,
                qc,
            )
            rows[index] = _qc_row(sample.name, "success", reason, qc, "；".join(qc["warnings"]))
            logger.info("样本 %s 完成。%s", sample.name, reason)
        except CancelledError:
            rows[index] = _qc_row(sample.name, "failed", "用户取消", qc, "用户取消")
            logger.error("样本 %s 用户取消", sample.name)
            write_sample_summary(sample_dir / "sample_summary.tsv", rows[index])
            _mark_remaining_cancelled(rows, index + 1)
            break
        except SampleError as exc:
            rows[index] = _qc_row(sample.name, "failed", str(exc), qc, str(exc))
            logger.error("%s", exc)
        except Exception as exc:  # noqa: BLE001
            message = f"样本 {sample.name} 出现未预期错误: {exc}"
            rows[index] = _qc_row(sample.name, "failed", message, qc, message)
            logger.error("%s", message)
        write_sample_summary(sample_dir / "sample_summary.tsv", rows[index])

    summary = write_batch_summary(output_dir / "batch_summary.txt", rows, unpaired, conflicts)
    write_batch_qc_summary(output_dir / "batch_summary.tsv", rows)
    logger.info("批次结束")
    _report(progress, "", "完成", len(scan.samples), len(scan.samples), runtime)
    return summary


def _run_sample(sample, sample_dir, options, tools, progress, cancel_event, index, total, runtime, logger, qc) -> str:
    _report(progress, sample.name, "核对读段", index, total, runtime)
    r1, r2 = _prepare_sample_reads(sample, sample_dir, options, cancel_event, qc, logger)

    _report(progress, sample.name, "质量控制", index, total, runtime)
    clean_r1, clean_r2, before, after = run_fastp(
        tools, sample.name, r1, r2, sample_dir, cancel_event
    )
    if before % 2:
        if after is not None:
            qc["clean_reads"] = after
        raise SampleError(f"样本 {sample.name} 的过滤前总读段数 {before} 不是偶数，无法计为读段对")
    qc["raw_pairs"] = before // 2
    if after is not None:
        qc["clean_reads"] = after
    if after is None or after == 0:
        raise SampleError(f"样本 {sample.name} 在质量控制后没有剩余读段")
    _count, warnings = validate_pair(
        clean_r1,
        clean_r2,
        sample_name=sample.name,
        after_qc=True,
        mode=options.header_validation,
        sample_size=options.header_sample_size,
        cancel_event=cancel_event,
    )
    _record_warnings(qc, warnings, logger)

    merge_r1, merge_r2 = clean_r1, clean_r2
    primer_note = ""
    if options.trim_primers():
        _report(progress, sample.name, "去引物", index, total, runtime)
        merge_r1, merge_r2, kept, dropped = run_cutadapt(
            tools,
            sample.name,
            clean_r1,
            clean_r2,
            sample_dir,
            options.primer_pairs,
            cancel_event,
        )
        qc["primer_pairs"] = kept
        pair_lines = "".join(
            f"pair{index} forward {forward} reverse {reverse}\n"
            for index, (forward, reverse) in enumerate(options.primer_pairs, start=1)
        )
        (sample_dir / "primer.log").write_text(
            (
                f"tool cutadapt\n"
                f"pairs {len(options.primer_pairs)}\n"
                f"{pair_lines}"
                f"kept_pairs {kept}\n"
                f"dropped_pairs {dropped}\n"
            ),
            encoding="utf-8",
        )
        logger.info("样本 %s 去引物后保留 %s 对，丢掉 %s 对", sample.name, kept, dropped)
        if kept == 0:
            raise SampleError(f"样本 {sample.name} 在去引物后没有剩余读段")
        _count, warnings = validate_pair(
            merge_r1,
            merge_r2,
            sample_name=sample.name,
            after_qc=True,
            mode=options.header_validation,
            sample_size=options.header_sample_size,
            cancel_event=cancel_event,
        )
        _record_warnings(qc, warnings, logger)
        primer_note = f"，去引物后读段对 {kept}"

    _report(progress, sample.name, "FLASH 合并", index, total, runtime)
    merged_fastq = run_flash(tools, merge_r1, merge_r2, sample_dir, cancel_event, options)
    sequences = fastq_to_fasta_sequences(merged_fastq)
    qc["merged"] = len(sequences)
    if not sequences:
        raise SampleError("FLASH 没有合并出任何读段")

    merged_fasta = sample_dir / "merged.fasta"
    write_fasta(merged_fasta, [(f"merged{i}", seq) for i, seq in enumerate(sequences, start=1)])
    kept = [(f"merged{i}", seq) for i, seq in enumerate(sequences, start=1) if len(seq) >= MERGED_MIN_LENGTH]
    if not kept:
        raise SampleError(f"去掉短于 {MERGED_MIN_LENGTH} bp 的序列后没有剩余合并读段")
    cdhit_fasta = sample_dir / "merged.long.fasta"
    write_fasta(cdhit_fasta, kept)

    _report(progress, sample.name, "去冗余", index, total, runtime)
    unique_fasta = run_cdhit_est(tools, cdhit_fasta, sample_dir, cancel_event)
    records = read_fasta_records(unique_fasta)
    qc["unique"] = len(records)
    if not records:
        raise SampleError("cd-hit-est 没有留下任何序列")

    _report(progress, sample.name, "筛选代表序列", index, total, runtime)
    cap3_input = sample_dir / "cap3_input.fasta"
    records = write_cap3_input(
        unique_fasta,
        sample_dir / "cd-hit-est.fasta.clstr",
        cap3_input,
        options.min_cluster_count,
    )
    qc["filtered"] = len(records)
    if not records:
        raise SampleError(f"没有代表序列达到 cluster 最小计数 {options.min_cluster_count}")
    if len(records) > options.max_unique:
        raise SampleError(
            f"筛选后序列条数为 {len(records)}，超过上限 {options.max_unique}"
        )

    _report(progress, sample.name, "CAP3 组装", index, total, runtime)
    cap3_contigs = run_cap3(tools, cap3_input, sample_dir, cancel_event, options)
    records = read_fasta_records(cap3_contigs)
    if not records:
        qc["contigs"] = 0
        raise SampleError("CAP3 没有产出 contig")
    records = annotate_contig_counts(
        cap3_contigs,
        sample_dir / "cap3_input.fasta.cap.ace",
        cap3_input,
    )
    write_fasta(sample_dir / f"{sample.name}.contigs.fasta", records)
    qc["contigs"] = len(records)
    return f"过滤前读段 {before}，过滤后读段 {after}{primer_note}"


def _scan_from_folder(folder_scan) -> object:
    from hiv_assemble.pairing import ScanResult

    result = ScanResult(
        unpaired_files=list(folder_scan.unpaired_files) + list(folder_scan.ambiguous_files) + list(folder_scan.index_files),
        conflict_samples=dict(folder_scan.conflict_samples),
        pairing_errors=[error for sample in folder_scan.samples for error in sample.errors] + list(folder_scan.notes),
        folder_scan=folder_scan,
    )
    for sample in folder_scan.samples:
        if sample.status == "ERROR" or not sample.pairs:
            continue
        first = sample.pairs[0]
        result.samples.append(SamplePair(sample.sample, first.r1, first.r2, list(sample.pairs)))
    result.samples.sort(key=lambda sample: sample.name)
    return result


def _prepare_sample_reads(sample, sample_dir, options, cancel_event, qc, logger) -> tuple[Path, Path]:
    pairs = sample.pairs or []
    validate_kwargs = {
        "sample_name": sample.name,
        "mode": options.header_validation,
        "sample_size": options.header_sample_size,
        "cancel_event": cancel_event,
    }
    if len(pairs) > 1:
        ordered = sorted(pairs, key=lambda pair: (pair.lane or "", pair.chunk or ""))
        for pair in ordered:
            _count, warnings = validate_pair(pair.r1, pair.r2, **validate_kwargs)
            _record_warnings(qc, warnings, logger)
        r1 = sample_dir / f"{sample.name}.lanes_R1.fastq.gz"
        r2 = sample_dir / f"{sample.name}.lanes_R2.fastq.gz"
        concatenate_fastq([pair.r1 for pair in ordered], r1)
        concatenate_fastq([pair.r2 for pair in ordered], r2)
    else:
        r1, r2 = sample.r1, sample.r2
    _count, warnings = validate_pair(r1, r2, **validate_kwargs)
    _record_warnings(qc, warnings, logger)
    return r1, r2


def _runtime_text(tools: Toolchain) -> str:
    return f"FLASH {tools.flash}；fastp {tools.fastp_label}；CAP3 {tools.cap3_label}"


def _qc_row(sample: str, status: str, reason: str, qc: dict, note: str) -> dict:
    row = {"sample": sample, "status": status, "reason": reason, "note": note}
    row.update({key: qc.get(key) for key in empty_qc() if key != "warnings"})
    return row


def _record_warnings(qc: dict, warnings: list[str], logger) -> None:
    for warning in warnings:
        logger.warning("%s", warning)
        if warning not in qc["warnings"]:
            qc["warnings"].append(warning)


def _mark_remaining_cancelled(rows: list[dict], start: int) -> None:
    for row in rows[start:]:
        if row["status"] == "pending":
            row["status"] = "pending"
            row["reason"] = "not run"
            row["note"] = "not run"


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
