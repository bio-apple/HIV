from __future__ import annotations

import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.runtime import Toolchain, native_path, prepare_work_paths, run_logged


def run_flash(
    toolchain: Toolchain,
    r1: Path,
    r2: Path,
    sample_dir: Path,
    cancel_event,
    options: AnalysisOptions,
    output_stem: str = "flash",
) -> Path:
    work_r1, work_r2, work_dir, cleanup = prepare_work_paths(r1, r2, sample_dir)
    log_path = sample_dir / f"{output_stem}.log"
    command = [
        str(toolchain.flash),
        "-m",
        str(options.flash_min_overlap),
        "-x",
        str(options.flash_max_mismatch),
        "-o",
        output_stem,
        "-d",
        native_path(work_dir),
        native_path(work_r1),
        native_path(work_r2),
    ]
    try:
        run_logged(command, log_path, cancel_event, env=None)
        merged = work_dir / f"{output_stem}.extendedFrags.fastq"
        if not merged.exists():
            raise SampleError("FLASH 未生成合并 reads 文件")
        target = sample_dir / f"{output_stem}.extendedFrags.fastq"
        if merged.resolve() != target.resolve():
            shutil.copy2(merged, target)
            for extra in work_dir.glob(f"{output_stem}.*"):
                dest = sample_dir / extra.name
                if extra.resolve() != dest.resolve():
                    shutil.copy2(extra, dest)
        return target
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
