from __future__ import annotations

from hiv_assemble.errors import BatchError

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


def validate_primer_pairs(pairs: list[tuple[str, str]]) -> list[tuple[str, str]]:
    validated: list[tuple[str, str]] = []
    for index, (forward, reverse) in enumerate(pairs, start=1):
        left = normalize_primer(forward, f"第 {index} 对正向引物")
        right = normalize_primer(reverse, f"第 {index} 对反向引物")
        if not left and not right:
            continue
        if not left or not right:
            raise BatchError(f"第 {index} 对引物需要同时提供正向引物和反向引物")
        validated.append((left, right))
    return validated


def reverse_complement_primer(primer: str) -> str:
    return primer.translate(IUPAC_COMPLEMENT)[::-1]
