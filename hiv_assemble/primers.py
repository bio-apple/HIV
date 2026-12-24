from __future__ import annotations

from typing import NamedTuple

from hiv_assemble.errors import BatchError

PRIMER_GROUPS = ("CAP", "NCAP")


class PrimerPair(NamedTuple):
    forward: str
    reverse: str
    group: str

IUPAC = {
    "A": "A",
    "C": "C",
    "G": "G",
    "T": "T",
    "U": "T",
    "R": "AG",
    "Y": "CT",
    "S": "GC",
    "W": "AT",
    "K": "GT",
    "M": "AC",
    "B": "CGT",
    "D": "AGT",
    "H": "ACT",
    "V": "ACG",
    "N": "ACGT",
}

IUPAC_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVN",
    "TGCAYRSWMKVHDBN",
)


def normalize_primer(text: str, label: str) -> str:
    primer = "".join(text.split()).upper().replace("U", "T")
    if not primer:
        return ""
    illegal = sorted({base for base in primer if base not in IUPAC})
    if illegal:
        raise BatchError(f"{label}含有无法识别的碱基: {','.join(illegal)}")
    return primer


def primers_enabled(forward: str, reverse: str) -> bool:
    return bool(forward or reverse)


def validate_primers(forward: str, reverse: str) -> tuple[str, str]:
    left = normalize_primer(forward, "正向引物")
    right = normalize_primer(reverse, "反向引物")
    if bool(left) != bool(right):
        raise BatchError("去引物需要同时提供正向引物和反向引物")
    return left, right


def validate_primer_pairs(pairs: list[PrimerPair] | list[tuple]) -> list[PrimerPair]:
    validated: list[PrimerPair] = []
    for index, pair in enumerate(pairs, start=1):
        forward, reverse, group = _pair_fields(pair, index)
        left = normalize_primer(forward, f"第 {index} 对正向引物")
        right = normalize_primer(reverse, f"第 {index} 对反向引物")
        if not left and not right:
            continue
        if not left or not right:
            raise BatchError(f"第 {index} 对引物需要同时提供正向引物和反向引物")
        if group not in PRIMER_GROUPS:
            raise BatchError(f"第 {index} 对引物必须属于 CAP 或 NCAP")
        validated.append(PrimerPair(left, right, group))
    return validated


def _pair_fields(pair: PrimerPair | tuple, index: int) -> tuple[str, str, str]:
    if len(pair) == 3:
        return str(pair[0]), str(pair[1]), str(pair[2]).strip().upper()
    if len(pair) == 2:
        raise BatchError(f"第 {index} 对引物必须属于 CAP 或 NCAP")
    raise BatchError(f"第 {index} 对引物格式无效")


def reverse_complement_primer(primer: str) -> str:
    return primer.translate(IUPAC_COMPLEMENT)[::-1]
