from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.primers import validate_primer_pairs, validate_primers
from hiv_assemble.versions import (
    CAP3_IDENTITY,
    CAP3_OVERLAP,
    DEFAULT_MAX_UNIQUE,
    DEFAULT_MIN_CLUSTER_COUNT,
    FLASH_MAX_MISMATCH,
    FLASH_MIN_OVERLAP,
)


@dataclass
class AnalysisOptions:
    max_unique: int = DEFAULT_MAX_UNIQUE
    min_cluster_count: int = DEFAULT_MIN_CLUSTER_COUNT
    flash_min_overlap: int = FLASH_MIN_OVERLAP
    flash_max_mismatch: float = FLASH_MAX_MISMATCH
    cap3_overlap: int = CAP3_OVERLAP
    cap3_identity: int = CAP3_IDENTITY
    header_validation: str = "strict"
    header_sample_size: int = 10000
    forward_primer: str = ""
    reverse_primer: str = ""
    primer_pairs: list[tuple[str, str]] = field(default_factory=list)

    def validate(self) -> None:
        if self.max_unique < 1:
            raise BatchError("组装前序列上限必须大于 0")
        if self.min_cluster_count < 1:
            raise BatchError("cluster 最小计数必须大于等于 1")
        if self.flash_min_overlap < 1:
            raise BatchError("FLASH 最小重叠必须大于 0")
        if not 0 <= self.flash_max_mismatch <= 1:
            raise BatchError("FLASH 最大错配比例必须在 0 到 1 之间")
        if self.cap3_overlap <= 20:
            raise BatchError("CAP3 重叠长度下限必须大于 20")
        if not 65 < self.cap3_identity <= 100:
            raise BatchError("CAP3 重叠一致性必须大于 65 且不超过 100")
        if self.header_validation not in {"strict", "sampled", "basic"}:
            raise BatchError("标题校验模式必须是 strict、sampled 或 basic")
        if self.header_sample_size < 1:
            raise BatchError("标题抽查条数必须大于 0")
        if self.primer_pairs:
            self.primer_pairs = validate_primer_pairs(self.primer_pairs)
        else:
            self.forward_primer, self.reverse_primer = validate_primers(self.forward_primer, self.reverse_primer)
            if self.forward_primer and self.reverse_primer:
                self.primer_pairs = [(self.forward_primer, self.reverse_primer)]
        if self.primer_pairs:
            self.forward_primer, self.reverse_primer = self.primer_pairs[0]
        else:
            self.forward_primer, self.reverse_primer = "", ""

    def trim_primers(self) -> bool:
        return bool(self.primer_pairs)


def format_parameters(options: AnalysisOptions) -> str:
    lines = [
        f"FLASH 最小重叠: {options.flash_min_overlap}",
        f"FLASH 最大错配比例: {options.flash_max_mismatch}",
        f"CAP3 重叠长度: {options.cap3_overlap}",
        f"CAP3 重叠一致性: {options.cap3_identity}",
        f"cluster 最小计数: {options.min_cluster_count}",
        f"组装前序列上限: {options.max_unique}",
    ]
    if options.primer_pairs:
        lines.append("引物:")
        for index, (forward, reverse) in enumerate(options.primer_pairs, start=1):
            if len(options.primer_pairs) == 1:
                lines.append(f"正向引物: {forward}")
                lines.append(f"反向引物: {reverse}")
            else:
                lines.append(f"第{index}对正向引物: {forward}")
                lines.append(f"第{index}对反向引物: {reverse}")
    else:
        lines.append("引物: 跳过去引物")
    return "\n".join(lines) + "\n"


def write_parameters(path: Path, options: AnalysisOptions) -> None:
    path.write_text(format_parameters(options), encoding="utf-8")
