import gzip
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import SampleError
from hiv_assemble.fastq.filename_parser import parse_fastq_filename
from hiv_assemble.fastq.header_parser import parse_header
from hiv_assemble.fastq.pairing import apply_manual_pair, scan_fastq_files, scan_fastq_folder
from hiv_assemble.reads import validate_pair


def touch(folder: Path, *names: str) -> None:
    for name in names:
        (folder / name).write_text("", encoding="ascii")


def write_fastq(path: Path, records: list[tuple[str, str]], gz: bool = False) -> None:
    text = "".join(f"{header}\n{seq}\n+\n{'I' * len(seq)}\n" for header, seq in records)
    if gz:
        with gzip.open(path, "wt", encoding="ascii") as handle:
            handle.write(text)
    else:
        path.write_text(text, encoding="ascii")


class FilenameParserTests(unittest.TestCase):
    def parse(self, name: str):
        info = parse_fastq_filename(name)
        self.assertFalse(isinstance(info, str), name)
        return info

    def test_illumina_standard_and_simple(self):
        info = self.parse("HIV001_S1_L001_R1_001.fastq.gz")
        self.assertEqual((info.sample, info.read, info.lane, info.chunk), ("HIV001", 1, "L001", "001"))
        simple = self.parse("HIV001_R2.fastq.gz")
        self.assertEqual((simple.sample, simple.read), ("HIV001", 2))
        numbered = self.parse("HIV001_1.fastq.gz")
        self.assertEqual((numbered.sample, numbered.read), ("HIV001", 1))

    def test_mgi_and_generic(self):
        mgi = self.parse("HIV001_L01_1.fq.gz")
        self.assertEqual((mgi.sample, mgi.read, mgi.lane, mgi.naming_format), ("HIV001", 1, "L01", "mgi"))
        lane_r = self.parse("HIV001_L01_R2.fq.gz")
        self.assertEqual((lane_r.sample, lane_r.read, lane_r.lane), ("HIV001", 2, "L01"))
        self.assertEqual(self.parse("HIV001_read1.fastq.gz").sample, "HIV001")
        self.assertEqual(self.parse("HIV001-R2.fastq.gz").read, 2)
        self.assertEqual(self.parse("HIV001- R1.fastq.gz").read, 1)
        dotted = self.parse("HIV001.1.fq.gz")
        self.assertEqual((dotted.sample, dotted.read), ("HIV001", 1))

    def test_sample_names_keep_numbers_and_gene_regions(self):
        info = self.parse("Patient_001_HIV_POL_R1.fastq.gz")
        self.assertEqual(info.sample, "Patient_001_HIV_POL")
        self.assertEqual(self.parse("HIV001_ENV_R2.fastq.gz").sample, "HIV001_ENV")

    def test_index_and_ambiguous_and_embedded_numbers(self):
        self.assertEqual(parse_fastq_filename("HIV001_S1_L001_I1_001.fastq.gz"), "index")
        self.assertEqual(parse_fastq_filename("HIV001_R1_R2.fastq.gz"), "ambiguous")
        self.assertEqual(parse_fastq_filename("Sample1.fastq.gz"), "unparsed")
        self.assertEqual(parse_fastq_filename("reads.fast5"), "unsupported")


class PairingEngineTests(unittest.TestCase):
    def test_lanes_chunks_and_gene_regions(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            touch(
                folder,
                "HIV001_L001_R1.fastq.gz",
                "HIV001_L001_R2.fastq.gz",
                "HIV001_L002_R1.fastq.gz",
                "HIV001_L002_R2.fastq.gz",
                "HIV001_S1_L001_R1_001.fastq.gz",
                "HIV001_S1_L001_R2_001.fastq.gz",
                "HIV001_S1_L001_R1_002.fastq.gz",
                "HIV001_S1_L001_R2_002.fastq.gz",
                "HIV002_POL_R1.fastq.gz",
                "HIV002_POL_R2.fastq.gz",
                "HIV002_ENV_R1.fastq.gz",
                "HIV002_ENV_R2.fastq.gz",
            )
            scan = scan_fastq_folder(folder)
            by_name = {sample.sample: sample for sample in scan.samples}
            self.assertEqual(sorted(by_name), ["HIV001", "HIV002_ENV", "HIV002_POL"])
            self.assertEqual(len(by_name["HIV001"].pairs), 4)
            self.assertEqual({pair.lane for pair in by_name["HIV001"].pairs}, {"L001", "L002"})
            self.assertEqual(len(by_name["HIV002_POL"].pairs), 1)

    def test_missing_duplicate_and_manual_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            touch(folder, "HIV003_R1.fastq.gz")
            scan = scan_fastq_folder(folder)
            missing = next(sample for sample in scan.samples if sample.sample == "HIV003")
            self.assertEqual(missing.status, "ERROR")
            self.assertTrue(any("缺少对应的 R2" in text for text in missing.errors))

            touch(folder, "DUP_R1.fastq.gz", "DUP_R2.fastq.gz", "DUP_1.fastq.gz", "DUP_2.fastq.gz")
            scan = scan_fastq_folder(folder)
            dup = next(sample for sample in scan.samples if sample.sample == "DUP")
            self.assertEqual(dup.status, "ERROR")
            self.assertTrue(any("多个 R1" in text for text in dup.errors))

            r1 = folder / "oddA.fastq.gz"
            r2 = folder / "oddB.fastq.gz"
            touch(folder, "oddA.fastq.gz", "oddB.fastq.gz")
            scan = scan_fastq_folder(folder)
            apply_manual_pair(scan, "MANUAL1", r1, r2)
            manual = next(sample for sample in scan.samples if sample.sample == "MANUAL1")
            self.assertEqual(manual.pairs[0].naming_format, "manual")

    def test_selected_files_ignore_unselected_siblings(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            touch(
                folder,
                "1_R1.fastq.gz",
                "1_R2.fastq.gz",
                "10_R1.fastq.gz",
                "10_R2.fastq.gz",
            )
            scan = scan_fastq_files([folder / "1_R1.fastq.gz", folder / "1_R2.fastq.gz"])
            self.assertEqual([sample.sample for sample in scan.samples], ["1"])

    def test_selected_files_from_different_folders_and_duplicates(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = root / "a"
            right = root / "b"
            left.mkdir()
            right.mkdir()
            touch(left, "S_R1.fastq.gz")
            touch(right, "S_R2.fastq.gz")
            scan = scan_fastq_files([left / "S_R1.fastq.gz", right / "S_R2.fastq.gz", left / "S_R1.fastq.gz"])
            self.assertEqual(len(scan.samples), 1)
            self.assertEqual(scan.samples[0].status, "PASS")
            self.assertEqual(len(scan.samples[0].pairs), 1)

            other = root / "c"
            other.mkdir()
            touch(other, "S_R1.fastq.gz")
            conflict = scan_fastq_files(
                [left / "S_R1.fastq.gz", other / "S_R1.fastq.gz", right / "S_R2.fastq.gz"]
            )
            self.assertEqual(conflict.samples[0].status, "ERROR")
            self.assertTrue(any("多个 R1" in text for text in conflict.samples[0].errors))


class HeaderValidationTests(unittest.TestCase):
    def test_header_formats(self):
        casava = parse_header("@A00123:100:HXXXX:1:1101:1000:1000 1:N:0:ATCG")
        self.assertEqual((casava.read_id, casava.direction), ("A00123:100:HXXXX:1:1101:1000:1000", 1))
        mgi = parse_header("@V300026024L4C001R0020131996/2")
        self.assertEqual((mgi.read_id, mgi.direction), ("V300026024L4C001R0020131996", 2))
        plain = parse_header("@READ00001")
        self.assertIsNone(plain.direction)

    def test_pair_validation_cases(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "a_R1.fastq.gz"
            r2 = folder / "a_R2.fastq"
            write_fastq(
                r1,
                [("@A00123:1:H:1:1:1:1 1:N:0:ATCG", "ACGT"), ("@V3000/1", "ACGT")],
                gz=True,
            )
            write_fastq(
                r2,
                [("@A00123:1:H:1:1:1:1 2:N:0:ATCG", "TGCA"), ("@V3000/2", "TGCA")],
            )
            count, warnings = validate_pair(r1, r2, sample_name="HIV002")
            self.assertEqual(count, 2)
            self.assertEqual(warnings, [])

            write_fastq(r1, [("@READ1", "ACGT")], gz=True)
            write_fastq(r2, [("@READ1", "TGCA")])
            _count, warnings = validate_pair(r1, r2, sample_name="HIV009")
            self.assertTrue(any("无法确认" in text for text in warnings))

            write_fastq(r2, [("@OTHER", "TGCA")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(r1, r2, sample_name="HIV002")
            self.assertIn("reads 标识不一致", str(caught.exception))

            write_fastq(r1, [("@READ1/2", "ACGT")], gz=True)
            write_fastq(r2, [("@READ1/2", "TGCA")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(r1, r2, sample_name="HIV004")
            self.assertIn("标记为 Read 2", str(caught.exception))

            write_fastq(r1, [("@READ1/1 2:N:0:A", "ACGT")], gz=True)
            write_fastq(r2, [("@READ1/2", "TGCA")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(r1, r2, sample_name="HIV005")
            self.assertIn("互相矛盾", str(caught.exception))

            write_fastq(r1, [("@READ1/1", "ACGT"), ("@READ2/1", "ACGT")], gz=True)
            write_fastq(r2, [("@READ1/2", "TGCA")])
            with self.assertRaises(SampleError) as caught:
                validate_pair(r1, r2, sample_name="Sample1")
            self.assertIn("reads 数量不一致", str(caught.exception))

            (folder / "bad_R1.fastq").write_text("@READ1\nACGT\n+\n", encoding="ascii")
            write_fastq(r2, [("@READ1", "TGCA")])
            with self.assertRaises(SampleError):
                validate_pair(folder / "bad_R1.fastq", r2)

            (folder / "len_R1.fastq").write_text("@READ1\nACGT\n+\nIII\n", encoding="ascii")
            with self.assertRaises(SampleError) as caught:
                validate_pair(folder / "len_R1.fastq", r2)
            self.assertIn("FASTQ 不完整", str(caught.exception))

            bad_gz = folder / "trunc_R1.fastq.gz"
            bad_gz.write_bytes(b"\x1f\x8b\x08\x00truncated")
            with self.assertRaises(SampleError):
                validate_pair(bad_gz, r2)


if __name__ == "__main__":
    unittest.main()
