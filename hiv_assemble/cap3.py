from __future__ import annotations

import os
import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.runtime import Toolchain, prepare_single_path, run_logged, tool_path


def run_cap3(
    toolchain: Toolchain,
    fasta: Path,
    sample_dir: Path,
    cancel_event,
    options: AnalysisOptions,
) -> Path:
    work_fasta, work_dir, cleanup = prepare_single_path(fasta, sample_dir)
    log_path = sample_dir / "cap3.log"
    fasta_arg = tool_path(toolchain.cap3_mode, work_fasta)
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
        run_logged(command, log_path, cancel_event, env=env, cwd=work_dir)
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
