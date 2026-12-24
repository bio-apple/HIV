from __future__ import annotations

import re
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.primers import PRIMER_GROUPS, PrimerPair
from hiv_assemble.runtime import app_root

CONFIG_NAME = "primers.ini"
NUMBERED_FORWARD = re.compile(r"^(?:forward_primer|正向引物)_(\d+)$")
NUMBERED_REVERSE = re.compile(r"^(?:reverse_primer|反向引物)_(\d+)$")
TEMPLATE = """# 引物必须分成 [CAP] 和 [NCAP] 两个段落。某一类可以没有引物对。
# 每一对都必须同时有正向引物和反向引物。都留空则跳过去引物。
# 可以包含空格，程序会去掉空格并转为大写。
# 引物可以包含 IUPAC 兼并碱基，例如 Y、R、K。匹配时按兼并含义处理。
# 键名使用编号，例如 forward_primer_1 / reverse_primer_1。
[CAP]
[NCAP]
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


def load_primer_config(path: Path | None = None) -> list[PrimerPair]:
    config_path = primer_config_path(path)
    if not config_path.exists():
        return []
    try:
        text = config_path.read_text(encoding="utf-8")
    except OSError as exc:
        raise BatchError(f"无法读取引物配置文件: {config_path}") from exc

    pairs: dict[int, dict[str, str]] = {}
    seen_groups: set[str] = set()
    current_group = ""
    for line_no, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("[") and line.endswith("]"):
            section = line[1:-1].strip().upper()
            if section not in PRIMER_GROUPS:
                raise BatchError(f"引物配置文件第 {line_no} 行无法识别的段落: {line[1:-1].strip()}")
            if section in seen_groups:
                raise BatchError(f"引物配置文件重复写了 [{section}]")
            seen_groups.add(section)
            current_group = section
            continue
        if "=" not in line:
            raise BatchError(f"引物配置文件第 {line_no} 行缺少等号: {config_path.name}")
        if not current_group:
            raise BatchError("引物配置文件必须分成 [CAP] 和 [NCAP] 两个段落")
        key, value = line.split("=", 1)
        key = key.strip()
        value = value.strip()
        pair_index, direction = _parse_primer_key(key, line_no)
        slot = pairs.setdefault(pair_index, {})
        if direction in slot:
            raise BatchError(f"引物配置文件第 {pair_index} 对重复写了{direction}: {config_path.name}")
        if "group" in slot and slot["group"] != current_group:
            raise BatchError(f"引物配置文件第 {pair_index} 对不能同时属于 CAP 和 NCAP")
        slot[direction] = value
        slot["group"] = current_group

    missing = [group for group in PRIMER_GROUPS if group not in seen_groups]
    if missing:
        raise BatchError("引物配置文件必须分成 [CAP] 和 [NCAP] 两个段落")

    result: list[PrimerPair] = []
    for pair_index in sorted(pairs):
        slot = pairs[pair_index]
        forward = slot.get("正向引物", "")
        reverse = slot.get("反向引物", "")
        if not forward and not reverse:
            continue
        if not forward or not reverse:
            raise BatchError(f"引物配置文件第 {pair_index} 对需要同时提供正向引物和反向引物")
        result.append(PrimerPair(forward, reverse, slot["group"]))
    return result


def save_primer_config(pairs: list[PrimerPair], path: Path | None = None) -> Path:
    config_path = primer_config_path(path)
    lines = [
        "# 引物必须分成 [CAP] 和 [NCAP] 两个段落。某一类可以没有引物对。",
        "# 每一对都必须同时有正向引物和反向引物。都留空则跳过去引物。",
        "# 可以包含空格，程序会去掉空格并转为大写。",
        "# 引物可以包含 IUPAC 兼并碱基，例如 Y、R、K。匹配时按兼并含义处理。",
        "# 键名使用编号，例如 forward_primer_1 / reverse_primer_1。",
    ]
    grouped = {group: [pair for pair in pairs if pair.group == group] for group in PRIMER_GROUPS}
    index = 1
    for group in PRIMER_GROUPS:
        lines.append(f"[{group}]")
        for pair in grouped[group]:
            lines.append(f"forward_primer_{index} = {pair.forward}")
            lines.append(f"reverse_primer_{index} = {pair.reverse}")
            index += 1
    config_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return config_path


def _parse_primer_key(key: str, line_no: int) -> tuple[int, str]:
    matched = NUMBERED_FORWARD.match(key)
    if matched:
        pair_index = int(matched.group(1))
        if pair_index < 1:
            raise BatchError(f"引物配置文件第 {line_no} 行的引物对编号必须大于 0")
        return pair_index, "正向引物"
    matched = NUMBERED_REVERSE.match(key)
    if matched:
        pair_index = int(matched.group(1))
        if pair_index < 1:
            raise BatchError(f"引物配置文件第 {line_no} 行的引物对编号必须大于 0")
        return pair_index, "反向引物"
    raise BatchError(f"引物配置文件第 {line_no} 行无法识别: {key}")
