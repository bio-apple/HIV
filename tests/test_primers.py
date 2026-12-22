import gzip
import json
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.cutadapt import run_cutadapt
from hiv_assemble.options import AnalysisOptions
from hiv_assemble.primers import reverse_complement_primer, validate_primers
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
        options = AnalysisOptions(forward_primer=" ggaa gcttcc ", reverse_primer=REVERSE)
        options.validate()
        self.assertEqual(options.forward_primer, FORWARD)
        self.assertTrue(options.trim_primers())

    def test_reverse_complement_supports_iupac(self):
        self.assertEqual(reverse_complement_primer("ACGTRY"), "RYACGT")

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
            out1, out2, kept, dropped = run_cutadapt(
                tools, "S1", r1, r2, folder, FORWARD, REVERSE, None
            )
            self.assertEqual((kept, dropped), (1, 1))
            self.assertTrue(out2.exists())
            with gzip.open(out1, "rt", encoding="ascii") as handle:
                text = handle.read()
            self.assertIn("@keep/1", text)
            self.assertNotIn("@drop/1", text)
            self.assertIn(INSERT, text)
            report = json.loads((folder / "S1.cutadapt.json").read_text(encoding="utf-8"))
            self.assertEqual(report["read_counts"]["output"], 1)


if __name__ == "__main__":
    unittest.main()
