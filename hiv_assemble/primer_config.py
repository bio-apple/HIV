from __future__ import annotations

import re
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.runtime import app_root

CONFIG_NAME = "primers.ini"
FORWARD_KEYS = {"forward_primer", "正向引物"}
REVERSE_KEYS = {"reverse_primer", "反向引物"}
NUMBERED_FORWARD = re.compile(r"^(?:forward_primer|正向引物)_(\d+)$")
NUMBERED_REVERSE = re.compile(r"^(?:reverse_primer|反向引物)_(\d+)$")
PAIR_SECTION = re.compile(r"^pair[._]?(\d+)$", re.IGNORECASE)
TEMPLATE = """# 可填写一对或多对引物。每一对都必须同时有正向引物和反向引物。
# 都留空则跳过去引物。可以包含空格，程序会去掉空格并转为大写。
# 引物可以包含 IUPAC 兼并碱基，例如 Y、R、K。匹配时按兼并含义处理。
# 第一对沿用下面两行；更多引物对用编号，例如 forward_primer_2 / reverse_primer_2。
forward_primer =
reverse_primer =
"""


def primer_config_path(path: Path | None = None) -> Path:
    if path is not None:
        return path
    return app_root() / CONFIG_NAME


def ensure_primer_config(path: Path | None = None) -> Path:
    config_path = primer_config_path(path)
    if not config_path.exists():
        config_path.write_text(TEMPLATE, encoding="utf-8")
    return config_path


def load_primer_config(path: Path | None = None) -> list[tuple[str, str]]:
    config_path = primer_config_path(path)
    if not config_path.exists():
        return []
    try:
        text = config_path.read_text(encoding="utf-8")
    except OSError as exc:
        raise BatchError(f"无法读取引物配置文件: {config_path}") from exc

    pairs: dict[int, dict[str, str]] = {}
    current_pair = 1
    for line_no, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip()
            matched = PAIR_SECTION.match(section)
            if not matched:
                raise BatchError(f"引物配置文件第 {line_no} 行无法识别的段落: {section}")
            current_pair = int(matched.group(1))
            if current_pair < 1:
                raise BatchError(f"引物配置文件第 {line_no} 行的引物对编号必须大于 0")
            continue
        if "=" not in line:
            raise BatchError(f"引物配置文件第 {line_no} 行缺少等号: {config_path.name}")
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        pair_index, direction = _parse_primer_key(key, current_pair, line_no)
        if pair_index < 1:
            raise BatchError(f"引物配置文件第 {line_no} 行的引物对编号必须大于 0")
        slot = pairs.setdefault(pair_index, {})
        if direction in slot:
            raise BatchError(f"引物配置文件第 {pair_index} 对重复写了{direction}: {config_path.name}")
        slot[direction] = value

    result: list[tuple[str, str]] = []
    for pair_index in sorted(pairs):
        slot = pairs[pair_index]
        forward = slot.get("正向引物", "")
        reverse = slot.get("反向引物", "")
        if not forward and not reverse:
            continue
        if not forward or not reverse:
            raise BatchError(f"引物配置文件第 {pair_index} 对需要同时提供正向引物和反向引物")
        result.append((forward, reverse))
    return result


def save_primer_config(pairs: list[tuple[str, str]], path: Path | None = None) -> Path:
    config_path = primer_config_path(path)
    lines = [
        "# 可填写一对或多对引物。每一对都必须同时有正向引物和反向引物。",
        "# 都留空则跳过去引物。可以包含空格，程序会去掉空格并转为大写。",
        "# 引物可以包含 IUPAC 兼并碱基，例如 Y、R、K。匹配时按兼并含义处理。",
        "# 第一对沿用下面两行；更多引物对用编号，例如 forward_primer_2 / reverse_primer_2。",
    ]
    if not pairs:
        lines.extend(["forward_primer =", "reverse_primer ="])
    else:
        for index, (forward, reverse) in enumerate(pairs, start=1):
            if index == 1:
                lines.append(f"forward_primer = {forward}")
                lines.append(f"reverse_primer = {reverse}")
            else:
                lines.append(f"forward_primer_{index} = {forward}")
                lines.append(f"reverse_primer_{index} = {reverse}")
    config_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return config_path


def _parse_primer_key(key: str, current_pair: int, line_no: int) -> tuple[int, str]:
    if key in FORWARD_KEYS:
        return current_pair, "正向引物"
    if key in REVERSE_KEYS:
        return current_pair, "反向引物"
    matched = NUMBERED_FORWARD.match(key)
    if matched:
        return int(matched.group(1)), "正向引物"
    matched = NUMBERED_REVERSE.match(key)
    if matched:
        return int(matched.group(1)), "反向引物"
    raise BatchError(f"引物配置文件第 {line_no} 行无法识别: {key}")
