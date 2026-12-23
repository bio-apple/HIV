import gzip
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.reads import read_id_key, validate_pair


def write_fastq(path: Path, records: list[tuple[str, str]], gz: bool = False) -> None:
    text = "".join(f"{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in records)
    if gz:
        with gzip.open(path, "wt", encoding="ascii") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="ascii")


class ReadTests(unittest.TestCase):
    def test_read_id_key(self):
        self.assertEqual(read_id_key("@r1/1"), "r1")
        self.assertEqual(read_id_key("@r1/2"), "r1")
        self.assertEqual(read_id_key("@INST 1:N:0:ATC"), "INST")

    def test_validate_pair_ok_and_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "a_R1.fastq.gz"
            r2 = folder / "a_R2.fastq"
            write_fastq(r1, [("@r1/1", "ACGT"), ("@r2/1", "GGGG")], gz=True)
            write_fastq(r2, [("@r1/2", "ACGT"), ("@r2/2", "CCCC")])
            count, _warnings = validate_pair(r1, r2)
            self.assertEqual(count, 2)

            write_fastq(r2, [("@r1/2", "ACGT")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(r1, r2, sample_name="Sample1")
            self.assertIn("样本 Sample1 的 R1 和 R2 reads 数量不一致", str(caught.exception))
            self.assertIn("a_R1.fastq.gz 有 2 条", str(caught.exception))
            self.assertIn("a_R2.fastq 有 1 条", str(caught.exception))

    def test_truncated_fastq_gzip_damage_and_extension_mismatch(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r2 = folder / "a_R2.fastq"
            write_fastq(r2, [("@r1/2", "ACGT")])

            truncated = folder / "cut_R1.fastq"
            truncated.write_text("@r1/1\nACGT\n+\n", encoding="ascii")
            with self.assertRaises(SampleError) as caught:
                validate_pair(truncated, r2)
            self.assertIn("FASTQ 不完整", str(caught.exception))
            self.assertIn("cut_R1.fastq", str(caught.exception))

            bad_gz = folder / "bad_R1.fastq.gz"
            bad_gz.write_bytes(b"\x1f\x8b\x08\x00truncated")
            with self.assertRaises(SampleError) as caught:
                validate_pair(bad_gz, r2)
            self.assertIn("gzip 文件损坏", str(caught.exception))
            self.assertIn("bad_R1.fastq.gz", str(caught.exception))

            plain_named_gz = folder / "plain_R1.fastq.gz"
            write_fastq(plain_named_gz, [("@r1/1", "ACGT")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(plain_named_gz, r2)
            self.assertIn("扩展名与内容不符", str(caught.exception))

            gz_named_plain = folder / "gz_R1.fastq"
            write_fastq(gz_named_plain, [("@r1/1", "ACGT")], gz=True)
            with self.assertRaises(SampleError) as caught:
                validate_pair(gz_named_plain, r2)
            self.assertIn("扩展名与内容不符", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
