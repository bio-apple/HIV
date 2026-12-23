from __future__ import annotations

import argparse
import sys
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.pipeline import run_batch
from hiv_assemble.paths import require_existing_file
from hiv_assemble.primer_config import ensure_primer_config, load_primer_config
from hiv_assemble.versions import (
    CAP3_IDENTITY,
    CAP3_OVERLAP,
    DEFAULT_MAX_UNIQUE,
    DEFAULT_MIN_CLUSTER_COUNT,
    FLASH_MAX_MISMATCH,
    FLASH_MIN_OVERLAP,
)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="HIV 扩增子质控、引物切除、双端合并、去冗余与 CAP3 组装")
    parser.add_argument("--input", help="输入文件夹")
    parser.add_argument("--output", help="输出目录")
    parser.add_argument("--max-unique", type=int, default=DEFAULT_MAX_UNIQUE, help="组装前序列上限")
    parser.add_argument(
        "--min-cluster-count",
        type=int,
        default=DEFAULT_MIN_CLUSTER_COUNT,
        help="cluster 最小计数，默认 10",
    )
    parser.add_argument("--flash-min-overlap", type=int, default=FLASH_MIN_OVERLAP, help="FLASH 最小重叠，默认 10")
    parser.add_argument(
        "--flash-max-mismatch",
        type=float,
        default=FLASH_MAX_MISMATCH,
        help="FLASH 最大错配比例，默认 0",
    )
    parser.add_argument("--cap3-overlap", type=int, default=CAP3_OVERLAP, help="CAP3 重叠长度下限，默认 40")
    parser.add_argument("--cap3-identity", type=int, default=CAP3_IDENTITY, help="CAP3 重叠一致性，默认 100")
    parser.add_argument("--overwrite", action="store_true", help="覆盖已有样本结果目录")
    parser.add_argument("--header-validation", choices=("strict", "sampled", "basic"), default="strict")
    parser.add_argument("--header-sample-size", type=int, default=10000)
    parser.add_argument(
        "--manual-pair",
        action="append",
        default=[],
        help="手动配对，格式为 样本名,R1路径,R2路径，可重复",
    )
    parser.add_argument("--forward-primer", default=None, help="正向引物。与反向引物一起提供时，在 fastp 之后切除")
    parser.add_argument("--reverse-primer", default=None, help="反向引物。与正向引物一起提供时，在 fastp 之后切除")
    parser.add_argument("--primers-config", default="", help="引物配置文件。默认使用程序目录中的 primers.ini")
    parser.add_argument("--gui", action="store_true", help="打开图形界面")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.gui or (args.input is None and args.output is None):
        from hiv_assemble.gui import run_gui

        run_gui()
        return 0
    if not args.input or not args.output:
        parser.error("命令行模式需要同时提供 --input 和 --output")
    config_path = Path(args.primers_config) if args.primers_config else None
    try:
        if config_path is None:
            ensure_primer_config()
        else:
            config_path = require_existing_file(config_path, "引物配置文件")
        config_pairs = load_primer_config(config_path)
    except BatchError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    if args.forward_primer is None and args.reverse_primer is None:
        primer_pairs = config_pairs
        forward_primer = config_pairs[0][0] if config_pairs else ""
        reverse_primer = config_pairs[0][1] if config_pairs else ""
    else:
        forward_primer = args.forward_primer or ""
        reverse_primer = args.reverse_primer or ""
        primer_pairs = []
    options = AnalysisOptions(
        max_unique=args.max_unique,
        min_cluster_count=args.min_cluster_count,
        flash_min_overlap=args.flash_min_overlap,
        flash_max_mismatch=args.flash_max_mismatch,
        cap3_overlap=args.cap3_overlap,
        cap3_identity=args.cap3_identity,
        header_validation=args.header_validation,
        header_sample_size=args.header_sample_size,
        forward_primer=forward_primer,
        reverse_primer=reverse_primer,
        primer_pairs=primer_pairs,
    )
    manual_pairs = []
    for item in args.manual_pair:
        parts = item.split(",")
        if len(parts) != 3:
            parser.error("--manual-pair 需要 样本名,R1路径,R2路径")
        manual_pairs.append((parts[0], Path(parts[1]), Path(parts[2])))
    try:
        summary = run_batch(
            Path(args.input),
            Path(args.output),
            overwrite=args.overwrite,
            options=options,
            manual_pairs=manual_pairs,
        )
    except BatchError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    print(summary, end="")
    return 0
