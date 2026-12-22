import tempfile
import threading
import unittest
from pathlib import Path

from hiv_assemble.cd_hit_est import run_cdhit_est
from hiv_assemble.runtime import Toolchain

CDHIT = Path("/Users/yfan/Desktop/bio-apple/HIV/tools/cd-hit-est")
LONG = "GATTACAGATTACAGATTACAGATTACAACGTACGTAAAA"


def _revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def _toolchain() -> Toolchain:
    return Toolchain(
        flash=Path("flash"),
        cap3_mode="local",
        cap3_label="fake",
        cap3_command=["cap3"],
        fastp_mode="local",
        fastp_label="fake",
        fastp_command=["fastp"],
        cdhit_command=[str(CDHIT)],
        cdhit_label="local",
        cdhit_version="4.8.1",
    )


def _write_fasta(path: Path, records: list[tuple[str, str]]) -> None:
    path.write_text("".join(f">{name}\n{seq}\n" for name, seq in records), encoding="ascii")


def _read_fasta(path: Path) -> dict[str, str]:
    records: dict[str, str] = {}
    name = ""
    chunks: list[str] = []
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(">"):
            if name:
                records[name] = "".join(chunks)
            name = line[1:].split()[0]
            chunks = []
        else:
            chunks.append(line.strip())
    if name:
        records[name] = "".join(chunks)
    return records


@unittest.skipUnless(CDHIT.exists(), "local cd-hit-est is required")
class CdHitEstTests(unittest.TestCase):
    def cluster(self, records: list[tuple[str, str]]) -> tuple[dict[str, str], str]:
        with tempfile.TemporaryDirectory() as tmp:
            sample_dir = Path(tmp)
            fasta = sample_dir / "in.fasta"
            _write_fasta(fasta, records)
            output = run_cdhit_est(_toolchain(), fasta, sample_dir, threading.Event())
            log = (sample_dir / "cd-hit-est.log").read_text(encoding="utf-8")
            return _read_fasta(output), log

    def test_command_allows_contained_shorter_sequence(self):
        kept, log = self.cluster([("B", LONG), ("A", LONG)])
        self.assertEqual(kept, {"B": LONG})
        self.assertIn("-aS 1.0", log)
        self.assertIn("-aL 0.0", log)
        self.assertIn("-c 1.0", log)
        self.assertIn("-r 1", log)

    def test_contained_prefix_suffix_and_internal_merge_into_longer(self):
        cases = {
            "prefix": LONG[:20],
            "suffix": LONG[-20:],
            "internal": LONG[10:30],
        }
        for label, short in cases.items():
            with self.subTest(label=label):
                kept, _log = self.cluster([("B", LONG), ("A", short)])
                self.assertEqual(kept, {"B": LONG})

    def test_partial_overlap_or_mismatch_does_not_merge(self):
        partial = LONG[:15] + "GGGGGGGGGG"
        mismatch = LONG[10:29] + ("A" if LONG[29] != "A" else "C")
        kept_partial, _ = self.cluster([("B", LONG), ("A", partial)])
        kept_mismatch, _ = self.cluster([("B", LONG), ("A", mismatch)])
        self.assertEqual(set(kept_partial), {"A", "B"})
        self.assertEqual(set(kept_mismatch), {"A", "B"})

    def test_reverse_complement_merges_into_one_cluster(self):
        kept, _ = self.cluster([("B", LONG), ("A", _revcomp(LONG))])
        self.assertEqual(kept, {"B": LONG})

    def test_reverse_complement_containment_merges_into_longer(self):
        cases = {
            "prefix": _revcomp(LONG[:20]),
            "suffix": _revcomp(LONG[-20:]),
            "internal": _revcomp(LONG[10:30]),
        }
        for label, short in cases.items():
            with self.subTest(label=label):
                kept, _log = self.cluster([("B", LONG), ("A", short)])
                self.assertEqual(kept, {"B": LONG})

    def test_reverse_complement_partial_overlap_or_mismatch_does_not_merge(self):
        partial = _revcomp(LONG[:15]) + "GGGGGGGGGG"
        mismatch = _revcomp(LONG[10:29] + ("A" if LONG[29] != "A" else "C"))
        kept_partial, _ = self.cluster([("B", LONG), ("A", partial)])
        kept_mismatch, _ = self.cluster([("B", LONG), ("A", mismatch)])
        self.assertEqual(set(kept_partial), {"A", "B"})
        self.assertEqual(set(kept_mismatch), {"A", "B"})
