from __future__ import annotations

import json
import os
import shlex
import shutil
import subprocess
import tempfile
import time
from pathlib import Path

from hiv_assemble.errors import CancelledError, SampleError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.primers import reverse_complement_primer
from hiv_assemble.runtime import Toolchain, needs_ascii_workdir, to_guest_path
from hiv_assemble.versions import CDHIT_MIN_LENGTH, PRIMER_MISMATCH_RATE, TOOL_TIMEOUT_SECONDS


def run_fastp(
    toolchain: Toolchain,
    sample_name: str,
    r1: Path,
    r2: Path,
    sample_dir: Path,
    cancel_event,
) -> tuple[Path, Path, int, int]:
    clean_r1 = sample_dir / f"{sample_name}.clean_R1.fastq.gz"
    clean_r2 = sample_dir / f"{sample_name}.clean_R2.fastq.gz"
    html = sample_dir / f"{sample_name}.fastp.html"
    report = sample_dir / f"{sample_name}.fastp.json"
    work_r1, work_r2, work_dir, cleanup = _prepare_work_paths(r1, r2, sample_dir)
    out1 = work_dir / clean_r1.name
    out2 = work_dir / clean_r2.name
    out_html = work_dir / html.name
    out_json = work_dir / report.name
    command = toolchain.fastp_command + [
        "-i",
        _tool_path(toolchain.fastp_mode, work_r1),
        "-I",
        _tool_path(toolchain.fastp_mode, work_r2),
        "-o",
        _tool_path(toolchain.fastp_mode, out1),
        "-O",
        _tool_path(toolchain.fastp_mode, out2),
        "-h",
        _tool_path(toolchain.fastp_mode, out_html),
        "-j",
        _tool_path(toolchain.fastp_mode, out_json),
        "-q",
        "20",
        "--cut_tail_mean_quality",
        "20",
        "--cut_window_size",
        "1",
        "--cut_front",
        "--cut_tail",
        "--length_required",
        "75",
    ]
    try:
        _run_logged(command, sample_dir / "fastp.log", cancel_event, env=None, cwd=_fastp_cwd(toolchain))
        _copy_if_needed(out1, clean_r1)
        _copy_if_needed(out2, clean_r2)
        _copy_if_needed(out_html, html)
        _copy_if_needed(out_json, report)
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
    if not clean_r1.exists() or not clean_r2.exists() or not report.exists():
        raise SampleError("fastp 未生成清洁读段或 JSON 报告")
    before, after = read_fastp_counts(report)
    return clean_r1, clean_r2, before, after


def read_fastp_counts(path: Path) -> tuple[int, int]:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        summary = data["summary"]
        before = int(summary["before_filtering"]["total_reads"])
        after = int(summary["after_filtering"]["total_reads"])
    except (OSError, KeyError, TypeError, ValueError, json.JSONDecodeError) as exc:
        raise SampleError(f"无法读取 fastp JSON 报告: {path.name}") from exc
    return before, after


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
    work_r1, work_r2, work_dir, cleanup = _prepare_work_paths(r1, r2, sample_dir)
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
        _native_path(work_json),
        "-o",
        _native_path(work_out1),
        "-p",
        _native_path(work_out2),
        _native_path(work_r1),
        _native_path(work_r2),
    ]
    try:
        _run_logged(command, sample_dir / "cutadapt.log", cancel_event, env=None, cwd=work_dir)
        _copy_if_needed(work_out1, out_r1)
        _copy_if_needed(work_out2, out_r2)
        _copy_if_needed(work_json, report)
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


def run_flash(
    toolchain: Toolchain,
    r1: Path,
    r2: Path,
    sample_dir: Path,
    cancel_event,
    options: AnalysisOptions,
) -> Path:
    work_r1, work_r2, work_dir, cleanup = _prepare_work_paths(r1, r2, sample_dir)
    log_path = sample_dir / "flash.log"
    command = [
        str(toolchain.flash),
        "-m",
        str(options.flash_min_overlap),
        "-x",
        str(options.flash_max_mismatch),
        "-o",
        "flash",
        "-d",
        _native_path(work_dir),
        _native_path(work_r1),
        _native_path(work_r2),
    ]
    try:
        _run_logged(command, log_path, cancel_event, env=None)
        merged = work_dir / "flash.extendedFrags.fastq"
        if not merged.exists():
            raise SampleError("FLASH 未生成合并读段文件")
        target = sample_dir / "flash.extendedFrags.fastq"
        if merged.resolve() != target.resolve():
            shutil.copy2(merged, target)
            for extra in work_dir.glob("flash.*"):
                dest = sample_dir / extra.name
                if extra.resolve() != dest.resolve():
                    shutil.copy2(extra, dest)
        return target
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)


def run_cdhit_est(toolchain: Toolchain, fasta: Path, sample_dir: Path, cancel_event) -> Path:
    if not toolchain.cdhit_command:
        raise SampleError("未找到 cd-hit-est")
    work_fasta, work_dir, cleanup = _prepare_single_path(fasta, sample_dir)
    output = work_dir / "cdhit.fasta"
    command = toolchain.cdhit_command + [
        "-i",
        _native_path(work_fasta),
        "-o",
        _native_path(output),
        "-c",
        "1.0",
        "-n",
        "10",
        "-r",
        "0",
        "-d",
        "0",
        "-M",
        "0",
        "-T",
        "1",
        "-g",
        "1",
        "-aS",
        "1.0",
        "-aL",
        "1.0",
        "-l",
        "10",
    ]
    try:
        _run_logged(command, sample_dir / "cdhit.log", cancel_event, env=None, cwd=work_dir)
        cluster_path = Path(str(output) + ".clstr")
        if not output.exists():
            raise SampleError("cd-hit-est 未生成去冗余 FASTA")
        if not cluster_path.exists():
            raise SampleError("cd-hit-est 未生成聚类文件")
        target_fasta = sample_dir / "cdhit.fasta"
        target_clstr = sample_dir / "cdhit.fasta.clstr"
        if output.resolve() != target_fasta.resolve():
            shutil.copy2(output, target_fasta)
        if cluster_path.resolve() != target_clstr.resolve():
            shutil.copy2(cluster_path, target_clstr)
        return target_fasta
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)


def run_cap3(
    toolchain: Toolchain,
    fasta: Path,
    sample_dir: Path,
    cancel_event,
    options: AnalysisOptions,
) -> Path:
    work_fasta, work_dir, cleanup = _prepare_single_path(fasta, sample_dir)
    log_path = sample_dir / "cap3.log"
    fasta_arg = _tool_path(toolchain.cap3_mode, work_fasta)
    command = toolchain.cap3_command + [
        fasta_arg,
        "-o",
        str(options.cap3_overlap),
        "-p",
        str(options.cap3_identity),
    ]
    env = os.environ.copy()
    if toolchain.cygwin_bin is not None:
        env["PATH"] = str(toolchain.cygwin_bin) + os.pathsep + env.get("PATH", "")
    try:
        _run_logged(command, log_path, cancel_event, env=env, cwd=work_dir)
        contigs = Path(str(work_fasta) + ".cap.contigs")
        if not contigs.exists():
            raise SampleError("CAP3 未生成 contig 文件")
        for extra in work_dir.glob(work_fasta.name + ".cap.*"):
            dest = sample_dir / extra.name.replace(work_fasta.name, fasta.name)
            if extra.resolve() != dest.resolve():
                shutil.copy2(extra, dest)
        copied = sample_dir / (fasta.name + ".cap.contigs")
        if not copied.exists():
            copied = sample_dir / contigs.name
        return copied
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)


def _run_logged(command, log_path: Path, cancel_event, env=None, cwd=None, timeout_seconds=TOOL_TIMEOUT_SECONDS) -> None:
    if cancel_event is not None and cancel_event.is_set():
        raise CancelledError("用户取消")
    stderr_path = log_path.with_name(log_path.stem + ".stderr.log")
    with log_path.open("w", encoding="utf-8", errors="replace") as log, stderr_path.open(
        "w", encoding="utf-8", errors="replace"
    ) as err:
        log.write("command: " + shlex.join(command) + "\n\n")
        log.flush()
        err.write("command: " + shlex.join(command) + "\n\n")
        err.flush()
        process = subprocess.Popen(
            command,
            stdout=log,
            stderr=err,
            env=env,
            cwd=cwd,
        )
        deadline = time.monotonic() + timeout_seconds
        while True:
            if cancel_event is not None and cancel_event.is_set():
                _stop_process(process)
                raise CancelledError("用户取消")
            if time.monotonic() > deadline:
                _stop_process(process)
                raise SampleError(f"外部程序超过 {timeout_seconds} 秒仍未结束，已终止。详见 {log_path.name}")
            try:
                code = process.wait(timeout=0.2)
                break
            except subprocess.TimeoutExpired:
                continue
        log.write(f"\nexit_code: {code}\n")
        err.write(f"\nexit_code: {code}\n")
    if code != 0:
        raise SampleError(f"外部程序退出码 {code}，详见 {log_path.name} 和 {stderr_path.name}")


def _stop_process(process: subprocess.Popen) -> None:
    process.terminate()
    try:
        process.wait(timeout=5)
    except subprocess.TimeoutExpired:
        process.kill()
        process.wait(timeout=5)


def _prepare_work_paths(r1: Path, r2: Path, sample_dir: Path):
    if not needs_ascii_workdir([r1, r2, sample_dir]):
        return r1, r2, sample_dir, None
    temp_dir = Path(tempfile.mkdtemp(prefix="hivasm_"))
    work_r1 = temp_dir / ("R1" + _suffix(r1))
    work_r2 = temp_dir / ("R2" + _suffix(r2))
    shutil.copy2(r1, work_r1)
    shutil.copy2(r2, work_r2)
    return work_r1, work_r2, temp_dir, temp_dir


def _prepare_single_path(path: Path, sample_dir: Path):
    if not needs_ascii_workdir([path, sample_dir]):
        return path, sample_dir, None
    temp_dir = Path(tempfile.mkdtemp(prefix="hivasm_"))
    work_path = temp_dir / "reads.fasta"
    shutil.copy2(path, work_path)
    return work_path, temp_dir, temp_dir


def _copy_if_needed(source: Path, target: Path) -> None:
    if source.resolve() != target.resolve() and source.exists():
        shutil.copy2(source, target)


def _tool_path(mode: str, path: Path) -> str:
    if mode == "wsl":
        return _wsl_path(path)
    if mode == "cygwin":
        return _cygwin_path(path)
    return _native_path(path)


def _native_path(path: Path) -> str:
    return str(path.resolve())


def _fastp_cwd(toolchain: Toolchain) -> Path | None:
    if toolchain.fastp_mode == "windows" and toolchain.fastp_command:
        return Path(toolchain.fastp_command[0]).parent
    return None


def _suffix(path: Path) -> str:
    name = path.name.lower()
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(ext):
            return path.name[-len(ext) :]
    return path.suffix


def _wsl_path(path: Path) -> str:
    resolved = str(path.resolve())
    if os.name == "nt":
        return to_guest_path(resolved, "wsl")
    return resolved


def _cygwin_path(path: Path) -> str:
    resolved = str(path.resolve())
    if os.name == "nt":
        return to_guest_path(resolved, "cygwin")
    return resolved
