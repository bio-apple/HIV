import gzip
import json
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.cutadapt import run_cutadapt
from hiv_assemble.options import AnalysisOptions, format_parameters
from hiv_assemble.primers import PrimerPair, reverse_complement_primer, validate_primer_pairs, validate_primers
from hiv_assemble.runtime import Toolchain

CUTADAPT = Path("/Users/yfan/Desktop/bio-apple/HIV/tools/cutadapt")
FORWARD = "GGAAGCTTCC"
REVERSE = "CCTTAATTGG"
INSERT = "TTGACCTGAACCGGTTAAGTTGACCTGAACCGGTTAAGTTGACCTGAACCGGTTAAGTTGACCTGAACCGGTTAAGTTGA"


def write_fastq(path: Path, records: list[tuple[str, str]]) -> None:
    text = "".join(f"{name}\n{seq}\n+\n{'I' * len(seq)}\n" for name, seq in records)
    with gzip.open(path, "wt", encoding="ascii") as handle:
        handle.write(text)


def _revcomp(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


class PrimerTests(unittest.TestCase):
    def test_validate_requires_both_primers(self):
        with self.assertRaises(BatchError):
            validate_primers(FORWARD, "")
        self.assertEqual(
            validate_primer_pairs([PrimerPair("", "", "CAP"), PrimerPair(FORWARD, REVERSE, "CAP")]),
            [PrimerPair(FORWARD, REVERSE, "CAP")],
        )
        with self.assertRaises(BatchError) as caught:
            validate_primer_pairs([PrimerPair(FORWARD, REVERSE, "CAP"), PrimerPair(FORWARD, "", "NCAP")])
        self.assertIn("第 2 对", str(caught.exception))
        options = AnalysisOptions(primer_pairs=[PrimerPair(" ggaa gcttcc ", REVERSE, "cap")])
        options.validate()
        self.assertEqual(options.primer_pairs, [PrimerPair(FORWARD, REVERSE, "CAP")])
        self.assertTrue(options.trim_primers())
        text = format_parameters(options)
        self.assertIn(f"第1对 CAP 正向引物: {FORWARD}", text)
        self.assertIn(f"第1对 CAP 反向引物: {REVERSE}", text)
        self.assertIn("引物: 跳过去引物", format_parameters(AnalysisOptions()))

    def test_reverse_complement_supports_iupac(self):
        self.assertEqual(reverse_complement_primer("ACGTRY"), "RYACGT")

    def test_validate_accepts_degenerate_primers(self):
        self.assertEqual(validate_primers("ACGTACGTAY", "TGCATGCAKR"), ("ACGTACGTAY", "TGCATGCAKR"))

    @unittest.skipUnless(CUTADAPT.exists(), "local cutadapt is required")
    def test_cutadapt_trims_primers_and_drops_untrimmed_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "in_R1.fastq.gz"
            r2 = folder / "in_R2.fastq.gz"
            good_r1 = FORWARD + INSERT
            good_r2 = REVERSE + _revcomp(INSERT)
            write_fastq(r1, [("@keep/1", good_r1), ("@drop/1", INSERT + "GG")])
            write_fastq(r2, [("@keep/2", good_r2), ("@drop/2", good_r2)])
            tools = Toolchain(
                flash=Path("flash"),
                cap3_mode="local",
                cap3_label="fake",
                cap3_command=["cap3"],
                fastp_mode="local",
                fastp_label="fake",
                fastp_command=["fastp"],
                cutadapt_command=[str(CUTADAPT)],
            )
            outputs = run_cutadapt(
                tools, "S1", r1, r2, folder, [PrimerPair(FORWARD, REVERSE, "CAP")], None
            )
            out1, out2, kept = outputs["CAP"]
            self.assertEqual(kept, 1)
            self.assertEqual(outputs["NCAP"][2], 0)
            self.assertTrue(out2.exists())
            with gzip.open(out1, "rt", encoding="ascii") as handle:
                text = handle.read()
            self.assertIn("@keep/1", text)
            self.assertNotIn("@drop/1", text)
            self.assertIn(INSERT, text)
            report = json.loads((folder / "S1.cutadapt.json").read_text(encoding="utf-8"))
            self.assertEqual(report["read_counts"]["output"], 1)
            self.assertEqual(report["cap_kept_pairs"], 1)

    @unittest.skipUnless(CUTADAPT.exists(), "local cutadapt is required")
    def test_cutadapt_keeps_pairs_matching_any_primer_pair(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "in_R1.fastq.gz"
            r2 = folder / "in_R2.fastq.gz"
            forward2 = "ACGTACGTAC"
            reverse2 = "TGCATGCATG"
            write_fastq(
                r1,
                [
                    ("@pair1/1", FORWARD + INSERT),
                    ("@pair2/1", forward2 + INSERT),
                    ("@drop/1", INSERT + "GG"),
                ],
            )
            write_fastq(
                r2,
                [
                    ("@pair1/2", REVERSE + _revcomp(INSERT)),
                    ("@pair2/2", reverse2 + _revcomp(INSERT)),
                    ("@drop/2", REVERSE + _revcomp(INSERT)),
                ],
            )
            tools = Toolchain(
                flash=Path("flash"),
                cap3_mode="local",
                cap3_label="fake",
                cap3_command=["cap3"],
                fastp_mode="local",
                fastp_label="fake",
                fastp_command=["fastp"],
                cutadapt_command=[str(CUTADAPT)],
            )
            outputs = run_cutadapt(
                tools,
                "S1",
                r1,
                r2,
                folder,
                [PrimerPair(FORWARD, REVERSE, "CAP"), PrimerPair(forward2, reverse2, "NCAP")],
                None,
            )
            self.assertEqual(outputs["CAP"][2], 1)
            self.assertEqual(outputs["NCAP"][2], 1)
            with gzip.open(outputs["CAP"][0], "rt", encoding="ascii") as handle:
                cap_text = handle.read()
            with gzip.open(outputs["NCAP"][0], "rt", encoding="ascii") as handle:
                ncap_text = handle.read()
            self.assertIn("@pair1/1", cap_text)
            self.assertIn("@pair2/1", ncap_text)
            self.assertNotIn("@drop/1", cap_text)
            self.assertTrue((folder / "S1.ncap.primer_R1.fastq.gz").exists())
            report = json.loads((folder / "S1.cutadapt.json").read_text(encoding="utf-8"))
            self.assertEqual(report["read_counts"]["output"], 2)
            self.assertEqual(len(report["primer_pairs"]), 2)

    @unittest.skipUnless(CUTADAPT.exists(), "local cutadapt is required")
    def test_cutadapt_matches_degenerate_primers(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "in_R1.fastq.gz"
            r2 = folder / "in_R2.fastq.gz"
            forward = "ACGTACGTAY"
            reverse = "TGCATGCAKR"
            write_fastq(
                r1,
                [
                    ("@keepC/1", "ACGTACGTAC" + INSERT),
                    ("@keepT/1", "ACGTACGTAT" + INSERT),
                    ("@drop/1", INSERT + "GG"),
                ],
            )
            write_fastq(
                r2,
                [
                    ("@keepC/2", "TGCATGCAGA" + _revcomp(INSERT)),
                    ("@keepT/2", "TGCATGCATG" + _revcomp(INSERT)),
                    ("@drop/2", "TGCATGCAGA" + _revcomp(INSERT)),
                ],
            )
            tools = Toolchain(
                flash=Path("flash"),
                cap3_mode="local",
                cap3_label="fake",
                cap3_command=["cap3"],
                fastp_mode="local",
                fastp_label="fake",
                fastp_command=["fastp"],
                cutadapt_command=[str(CUTADAPT)],
            )
            outputs = run_cutadapt(
                tools, "S1", r1, r2, folder, [PrimerPair(forward, reverse, "CAP")], None
            )
            out1 = outputs["CAP"][0]
            kept = outputs["CAP"][2]
            dropped = 3 - kept
            self.assertEqual((kept, dropped), (2, 1))
            with gzip.open(out1, "rt", encoding="ascii") as handle:
                text = handle.read()
            self.assertIn("@keepC/1", text)
            self.assertIn("@keepT/1", text)
            self.assertNotIn("@drop/1", text)
            self.assertIn(INSERT, text)
            self.assertNotIn(forward, text)


if __name__ == "__main__":
    unittest.main()
