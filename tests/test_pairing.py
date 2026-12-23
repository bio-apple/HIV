import tempfile
import unittest
from pathlib import Path

from hiv_assemble.pairing import scan_input_folder, split_fastq_name


class PairingTests(unittest.TestCase):
    def test_split_common_names(self):
        self.assertEqual(split_fastq_name("S1_R1.fastq.gz"), ("S1", "R1"))
        self.assertEqual(split_fastq_name("S1_R2.FQ"), ("S1", "R2"))
        self.assertEqual(split_fastq_name("HIV_A_1.fastq"), ("HIV_A", "R1"))
        self.assertEqual(split_fastq_name("HIV_A_2.fq.gz"), ("HIV_A", "R2"))
        self.assertIsNone(split_fastq_name("readme.txt"))

    def test_scan_pairs_and_conflicts(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "S1_R1.fastq.gz").write_text("", encoding="ascii")
            (folder / "S1_R2.fastq").write_text("", encoding="ascii")
            (folder / "S2_1.fastq").write_text("", encoding="ascii")
            (folder / "orphan_R1.fastq").write_text("", encoding="ascii")
            (folder / "S3_1.fastq").write_text("", encoding="ascii")
            (folder / "S3_2.fastq").write_text("", encoding="ascii")
            (folder / "S3_R1.fastq").write_text("", encoding="ascii")
            (folder / "S3_R2.fastq").write_text("", encoding="ascii")
            (folder / "notes.txt").write_text("", encoding="ascii")

            result = scan_input_folder(folder)
            names = [sample.name for sample in result.samples]
            self.assertEqual(names, ["S1"])
            self.assertIn("S3", result.conflict_samples)
            self.assertNotIn("S2", result.conflict_samples)
            unpaired = {path.name for path in result.unpaired_files}
            self.assertEqual(unpaired, {"S2_1.fastq", "orphan_R1.fastq"})


if __name__ == "__main__":
    unittest.main()
