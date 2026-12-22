import os
import stat
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.pipeline import run_batch
from hiv_assemble.runtime import Toolchain

FLASH = Path("/tmp/hiv-tools/FLASH-1.2.11/flash")
FAKE_CAP3 = Path(__file__).resolve().parent / "fakes" / "fake_cap3.py"


def _revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def write_pair(folder: Path, sample: str, overlap: bool = True) -> None:
    # 40 bp reads; overlapping pairs come from a 60 bp fragment.
    fragment = "ACGTACGTACGTACGTACGTAAAACCCCGGGGTTTTACGTGGGGCCCCAAAATTTTAGCT"
    left = fragment[:40]
    right = _revcomp(fragment[-40:]) if overlap else "TGCATGCATGCATGCATGCATGCATGCATGCATGCATGCA"
    r1 = folder / f"{sample}_R1.fastq"
    r2 = folder / f"{sample}_R2.fastq"
    r1.write_text(f"@{sample}/1\n{left}\n+\n{'I'*40}\n@{sample}b/1\n{left}\n+\n{'I'*40}\n", encoding="ascii")
    r2.write_text(f"@{sample}/2\n{right}\n+\n{'I'*40}\n@{sample}b/2\n{right}\n+\n{'I'*40}\n", encoding="ascii")


@unittest.skipUnless(FLASH.exists(), "local FLASH binary is required")
class PipelineTests(unittest.TestCase):
    def setUp(self):
        FAKE_CAP3.chmod(FAKE_CAP3.stat().st_mode | stat.S_IEXEC)

    def toolchain(self) -> Toolchain:
        return Toolchain(
            flash=FLASH,
            cap3_mode="local",
            cap3_label="fake",
            cap3_command=["python3", str(FAKE_CAP3)],
        )

    def test_success_and_continue_after_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "B_ok")
            write_pair(inp, "A_bad", overlap=False)
            (inp / "lonely_R1.fastq").write_text("@x\nACGT\n+\nIIII\n", encoding="ascii")

            summary = run_batch(inp, out, toolchain=self.toolchain())
            self.assertTrue((out / "B_ok" / "B_ok.contigs.fasta").exists())
            self.assertIn("成功:", summary)
            self.assertIn("B_ok", summary)
            self.assertIn("A_bad", summary)
            self.assertIn("lonely_R1.fastq", summary)
            self.assertTrue((out / "batch_summary.txt").exists())

    def test_empty_folder(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            inp.mkdir()
            with self.assertRaises(BatchError):
                run_batch(inp, root / "out", toolchain=self.toolchain())

    def test_skip_without_overwrite(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "S1")
            run_batch(inp, out, toolchain=self.toolchain())
            summary = run_batch(inp, out, overwrite=False, toolchain=self.toolchain())
            self.assertIn("跳过:", summary)
            self.assertIn("S1", summary)


if __name__ == "__main__":
    unittest.main()
