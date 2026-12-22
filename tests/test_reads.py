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
            self.assertIn("样本 Sample1 的 R1 和 R2 文件行数不匹配，请检查文件完整性", str(caught.exception))


if __name__ == "__main__":
    unittest.main()
