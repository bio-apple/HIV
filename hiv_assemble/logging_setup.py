from __future__ import annotations

import logging
import sys
from pathlib import Path

LOGGER_NAME = "hiv_assemble"


def get_logger() -> logging.Logger:
    return logging.getLogger(LOGGER_NAME)


def configure_batch_logging(output_dir: Path) -> logging.Logger:
    logger = get_logger()
    logger.setLevel(logging.INFO)
    for handler in list(logger.handlers):
        handler.close()
        logger.removeHandler(handler)
    logger.propagate = False
    formatter = logging.Formatter("[%(levelname)s] %(message)s")
    file_handler = logging.FileHandler(output_dir / "batch.log", encoding="utf-8")
    stream_handler = logging.StreamHandler(sys.stderr)
    file_handler.setFormatter(formatter)
    stream_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    logger.addHandler(stream_handler)
    return logger
