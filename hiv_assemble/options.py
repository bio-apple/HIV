from __future__ import annotations

from dataclasses import dataclass

from hiv_assemble.errors import BatchError
from hiv_assemble.primers import primers_enabled, validate_primers
from hiv_assemble.versions import (
    CAP3_IDENTITY,
    CAP3_OVERLAP,
    DEFAULT_MAX_UNIQUE,
    FLASH_MAX_MISMATCH,
    FLASH_MIN_OVERLAP,
)


@dataclass
class AnalysisOptions:
    max_unique: int = DEFAULT_MAX_UNIQUE
    flash_min_overlap: int = FLASH_MIN_OVERLAP
    flash_max_mismatch: float = FLASH_MAX_MISMATCH
    cap3_overlap: int = CAP3_OVERLAP
    cap3_identity: int = CAP3_IDENTITY
    header_validation: str = "strict"
    header_sample_size: int = 10000
    forward_primer: str = ""
    reverse_primer: str = ""

    def validate(self) -> None:
        if self.max_unique < 1:
            raise BatchError("去冗余后序列上限必须大于 0")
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
        self.forward_primer, self.reverse_primer = validate_primers(self.forward_primer, self.reverse_primer)

    def trim_primers(self) -> bool:
        return primers_enabled(self.forward_primer, self.reverse_primer)
