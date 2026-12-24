from __future__ import annotations

import shutil
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.runtime import Toolchain, native_path, prepare_single_path, run_logged


def run_cdhit_est(
    toolchain: Toolchain,
    fasta: Path,
    sample_dir: Path,
    cancel_event,
    output_stem: str = "cd-hit-est",
) -> Path:
    if not toolchain.cdhit_command:
        raise SampleError("未找到 cd-hit-est")
    work_fasta, work_dir, cleanup = prepare_single_path(fasta, sample_dir)
    output = work_dir / f"{output_stem}.fasta"
    command = toolchain.cdhit_command + [
        "-i",
        native_path(work_fasta),
        "-o",
        native_path(output),
        "-c",
        "1.0",
        "-n",
        "10",
        "-r",
        "1",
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
        "0.0",
        "-l",
        "10",
    ]
    try:
        run_logged(command, sample_dir / f"{output_stem}.log", cancel_event, env=None, cwd=work_dir)
        cluster_path = Path(str(output) + ".clstr")
        if not output.exists():
            raise SampleError("cd-hit-est 未生成去冗余 FASTA")
        if not cluster_path.exists():
            raise SampleError("cd-hit-est 未生成聚类文件")
        target_fasta = sample_dir / f"{output_stem}.fasta"
        target_clstr = sample_dir / f"{output_stem}.fasta.clstr"
        if output.resolve() != target_fasta.resolve():
            shutil.copy2(output, target_fasta)
        if cluster_path.resolve() != target_clstr.resolve():
            shutil.copy2(cluster_path, target_clstr)
        return target_fasta
    finally:
        if cleanup is not None:
            shutil.rmtree(cleanup, ignore_errors=True)
