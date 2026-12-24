from __future__ import annotations

import json
import os
from pathlib import Path

from hiv_assemble import APP_NAME
from hiv_assemble.options import AnalysisOptions


def settings_path() -> Path:
    if os.name == "nt":
        root = Path(os.environ.get("APPDATA", Path.home()))
    else:
        root = Path.home() / "Library" / "Application Support"
        if not root.exists():
            root = Path.home() / ".config"
    folder = root / APP_NAME
    folder.mkdir(parents=True, exist_ok=True)
    return folder / "settings.json"


def load_settings() -> dict:
    path = settings_path()
    if not path.exists():
        return {}
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}


def save_analysis_params(options: AnalysisOptions) -> None:
    payload = load_settings()
    payload.update(
        {
            "max_unique": options.max_unique,
            "min_cluster_count": options.min_cluster_count,
            "flash_min_overlap": options.flash_min_overlap,
            "flash_max_mismatch": options.flash_max_mismatch,
            "cap3_overlap": options.cap3_overlap,
            "cap3_identity": options.cap3_identity,
            "forward_primer": options.forward_primer,
            "reverse_primer": options.reverse_primer,
            "primer_pairs": [
                {"forward": pair.forward, "reverse": pair.reverse, "group": pair.group} for pair in options.primer_pairs
            ],
        }
    )
    settings_path().write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")


def save_settings(
    input_dir: str,
    output_dir: str,
    options,
    input_files: list[str] | None = None,
    batch_name: str = "",
) -> None:
    payload = {
        "input_dir": input_dir,
        "input_files": list(input_files or []),
        "output_dir": output_dir,
        "batch_name": batch_name,
        "max_unique": options.max_unique,
        "min_cluster_count": options.min_cluster_count,
        "flash_min_overlap": options.flash_min_overlap,
        "flash_max_mismatch": options.flash_max_mismatch,
        "cap3_overlap": options.cap3_overlap,
        "cap3_identity": options.cap3_identity,
        "forward_primer": options.forward_primer,
        "reverse_primer": options.reverse_primer,
        "primer_pairs": [
            {"forward": pair.forward, "reverse": pair.reverse, "group": pair.group} for pair in options.primer_pairs
        ],
    }
    settings_path().write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
