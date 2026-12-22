from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path

from hiv_assemble.errors import CancelledError, SampleError
from hiv_assemble.runtime import Toolchain, needs_ascii_workdir


def run_flash(toolchain: Toolchain, r1: Path, r2: Path, sample_dir: Path, cancel_event) -> Path:
    work_r1, work_r2, work_dir, cleanup = _prepare_work_paths(r1, r2, sample_dir)
    log_path = sample_dir / "flash.log"
    command = [
        str(toolchain.flash),
        "-o",
        "flash",
        "-d",
        str(work_dir),
        str(work_r1),
        str(work_r2),
    ]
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
    if cleanup is not None:
        shutil.rmtree(cleanup, ignore_errors=True)
    return target


def run_cap3(toolchain: Toolchain, fasta: Path, sample_dir: Path, cancel_event) -> Path:
    work_fasta, work_dir, cleanup = _prepare_single_path(fasta, sample_dir)
    log_path = sample_dir / "cap3.log"
    command = toolchain.cap3_command + [str(work_fasta)]
    env = os.environ.copy()
    if toolchain.cygwin_bin is not None:
        env["PATH"] = str(toolchain.cygwin_bin) + os.pathsep + env.get("PATH", "")
        command = toolchain.cap3_command + [_cygwin_path(work_fasta)]
    if toolchain.cap3_mode == "wsl":
        command = toolchain.cap3_command + [_wsl_path(work_fasta)]
    _run_logged(command, log_path, cancel_event, env=env, cwd=work_dir)
    contigs = Path(str(work_fasta) + ".cap.contigs")
    if not contigs.exists():
        raise SampleError("CAP3 未生成 contig 文件")
    for extra in work_dir.glob(work_fasta.name + ".cap.*"):
        dest = sample_dir / extra.name.replace(work_fasta.name, fasta.name)
        if extra.resolve() != dest.resolve():
            shutil.copy2(extra, dest)
    if cleanup is not None:
        shutil.rmtree(cleanup, ignore_errors=True)
    copied = sample_dir / (fasta.name + ".cap.contigs")
    if not copied.exists():
        copied = sample_dir / contigs.name
    return copied


def _run_logged(command, log_path: Path, cancel_event, env=None, cwd=None) -> None:
    if cancel_event is not None and cancel_event.is_set():
        raise CancelledError("用户取消")
    with log_path.open("w", encoding="utf-8", errors="replace") as log:
        log.write(" ".join(command) + "\n\n")
        log.flush()
        process = subprocess.Popen(
            command,
            stdout=log,
            stderr=subprocess.STDOUT,
            env=env,
            cwd=cwd,
        )
        while True:
            if cancel_event is not None and cancel_event.is_set():
                process.terminate()
                try:
                    process.wait(timeout=5)
                except subprocess.TimeoutExpired:
                    process.kill()
                raise CancelledError("用户取消")
            try:
                code = process.wait(timeout=0.2)
                break
            except subprocess.TimeoutExpired:
                continue
    if code != 0:
        raise SampleError(f"外部程序退出码 {code}，详见 {log_path.name}")


def _prepare_work_paths(r1: Path, r2: Path, sample_dir: Path):
    if not needs_ascii_workdir([r1, r2, sample_dir]):
        return r1, r2, sample_dir, None
    temp_dir = sample_dir / "_ascii_work"
    temp_dir.mkdir(parents=True, exist_ok=True)
    work_r1 = temp_dir / ("R1" + _suffix(r1))
    work_r2 = temp_dir / ("R2" + _suffix(r2))
    shutil.copy2(r1, work_r1)
    shutil.copy2(r2, work_r2)
    return work_r1, work_r2, temp_dir, temp_dir


def _prepare_single_path(path: Path, sample_dir: Path):
    if not needs_ascii_workdir([path, sample_dir]):
        return path, sample_dir, None
    temp_dir = sample_dir / "_ascii_work_cap3"
    temp_dir.mkdir(parents=True, exist_ok=True)
    work_path = temp_dir / "reads.fasta"
    shutil.copy2(path, work_path)
    return work_path, temp_dir, temp_dir


def _suffix(path: Path) -> str:
    name = path.name.lower()
    for ext in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
        if name.endswith(ext):
            return path.name[-len(ext) :]
    return path.suffix


def _wsl_path(path: Path) -> str:
    resolved = path.resolve()
    text = str(resolved)
    if os.name == "nt":
        drive, rest = text[0], text[2:].replace("\\", "/")
        return f"/mnt/{drive.lower()}{rest}"
    return text


def _cygwin_path(path: Path) -> str:
    resolved = path.resolve()
    text = str(resolved)
    if os.name == "nt":
        drive, rest = text[0], text[2:].replace("\\", "/")
        return f"/cygdrive/{drive.lower()}{rest}"
    return text
