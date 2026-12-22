from __future__ import annotations

from dataclasses import dataclass


@dataclass
class HeaderInfo:
    read_id: str
    direction: int | None
    contradictory: bool = False


def parse_header(header: str) -> HeaderInfo:
    text = header[1:] if header.startswith("@") else header
    parts = text.split()
    token = parts[0] if parts else ""
    suffix_direction = None
    if token.endswith("/1") or token.endswith("/2"):
        suffix_direction = int(token[-1])
        token = token[:-2]
    casava_direction = None
    if len(parts) > 1 and len(parts[1]) >= 2 and parts[1][0] in "12" and parts[1][1] == ":":
        casava_direction = int(parts[1][0])
    contradictory = (
        suffix_direction is not None
        and casava_direction is not None
        and suffix_direction != casava_direction
    )
    direction = suffix_direction if suffix_direction is not None else casava_direction
    return HeaderInfo(read_id=token, direction=direction, contradictory=contradictory)
