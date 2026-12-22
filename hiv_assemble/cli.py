from __future__ import annotations

import argparse
import sys
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.pipeline import DEFAULT_MAX_UNIQUE, run_batch


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="HIV 扩增子双端合并与 CAP3 组装")
    parser.add_argument("--input", help="输入文件夹")
    parser.add_argument("--output", help="输出目录")
    parser.add_argument("--max-unique", type=int, default=DEFAULT_MAX_UNIQUE, help="去冗余后序列上限")
    parser.add_argument("--overwrite", action="store_true", help="覆盖已有样本结果目录")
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
    try:
        summary = run_batch(
            Path(args.input),
            Path(args.output),
            max_unique=args.max_unique,
            overwrite=args.overwrite,
        )
    except BatchError as exc:
        print(str(exc), file=sys.stderr)
        return 2
    print(summary, end="")
    return 0
