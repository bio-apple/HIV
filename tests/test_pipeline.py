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
FAKE_FASTP = Path(__file__).resolve().parent / "fakes" / "fake_fastp.py"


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
        FAKE_FASTP.chmod(FAKE_FASTP.stat().st_mode | stat.S_IEXEC)

    def toolchain(self) -> Toolchain:
        return Toolchain(
            flash=FLASH,
            cap3_mode="local",
            cap3_label="fake",
            cap3_command=["python3", str(FAKE_CAP3)],
            fastp_mode="local",
            fastp_label="fake",
            fastp_command=["python3", str(FAKE_FASTP)],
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
            self.assertTrue((out / "B_ok" / "B_ok.clean_R1.fastq.gz").exists())
            self.assertTrue((out / "B_ok" / "B_ok.fastp.json").exists())
            self.assertIn("过滤前读段", summary)
            self.assertIn("成功:", summary)
            self.assertIn("B_ok", summary)
            self.assertIn("A_bad", summary)
            self.assertIn("lonely_R1.fastq", summary)
            self.assertTrue((out / "batch_summary.txt").exists())
            log = (out / "batch.log").read_text(encoding="utf-8")
            self.assertIn("[INFO] 开始批次", log)
            self.assertIn("fastp 1.3.3", log)
            self.assertIn("[INFO] 批次结束", log)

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

    def test_count_mismatch_logs_and_continues(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            inp = root / "in"
            out = root / "out"
            inp.mkdir()
            write_pair(inp, "Good")
            (inp / "Sample1_R1.fastq").write_text(
                "@Sample1/1\nACGT\n+\nIIII\n@Sample1b/1\nACGT\n+\nIIII\n",
                encoding="ascii",
            )
            (inp / "Sample1_R2.fastq").write_text("@Sample1/2\nACGT\n+\nIIII\n", encoding="ascii")
            summary = run_batch(inp, out, toolchain=self.toolchain())
            self.assertIn("Sample1", summary)
            self.assertTrue((out / "Good" / "Good.contigs.fasta").exists())
            log = (out / "batch.log").read_text(encoding="utf-8")
            self.assertIn(
                "[ERROR] 样本 Sample1 的 R1 和 R2 文件行数不匹配，请检查文件完整性",
                log,
            )

    def test_chinese_and_long_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            chinese = root / "中文输入"
            chinese.mkdir()
            write_pair(chinese, "CN1")
            out = root / "中文输出"
            summary = run_batch(chinese, out, toolchain=self.toolchain())
            self.assertTrue((out / "CN1" / "CN1.contigs.fasta").exists())
            self.assertIn("CN1", summary)

            long_root = root
            while len(str(long_root)) < 200:
                long_root = long_root / ("segment_" + "x" * 20)
            long_in = long_root / "in"
            long_out = long_root / "out"
            long_in.mkdir(parents=True)
            write_pair(long_in, "LONG1")
            summary = run_batch(long_in, long_out, toolchain=self.toolchain())
            self.assertTrue((long_out / "LONG1" / "LONG1.contigs.fasta").exists())
            self.assertIn("LONG1", summary)


if __name__ == "__main__":
    unittest.main()
