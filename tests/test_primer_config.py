import tempfile
import unittest
from pathlib import Path

from hiv_assemble.cli import main
from hiv_assemble.errors import BatchError
from hiv_assemble.primer_config import load_primer_config, save_primer_config
from hiv_assemble.primers import PrimerPair


class PrimerConfigTests(unittest.TestCase):
    def test_load_cap_and_ncap_numbered_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "[CAP]\n"
                "forward_primer_1 = ACGTACGTAC\n"
                "reverse_primer_1 = TGCATGCATG\n"
                "[NCAP]\n"
                "正向引物_2 = GGAAGCTTCC\n"
                "反向引物_2 = CCTTAATTGG\n",
                encoding="utf-8",
            )
            self.assertEqual(
                load_primer_config(path),
                [
                    PrimerPair("ACGTACGTAC", "TGCATGCATG", "CAP"),
                    PrimerPair("GGAAGCTTCC", "CCTTAATTGG", "NCAP"),
                ],
            )

    def test_one_group_may_be_empty(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "[CAP]\nforward_primer_1 = ACGT\nreverse_primer_1 = TGCA\n[NCAP]\n",
                encoding="utf-8",
            )
            self.assertEqual(load_primer_config(path), [PrimerPair("ACGT", "TGCA", "CAP")])

    def test_missing_sections_are_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text("forward_primer_1 = ACGT\nreverse_primer_1 = TGCA\n", encoding="utf-8")
            with self.assertRaises(BatchError) as caught:
                load_primer_config(path)
            self.assertIn("[CAP]", str(caught.exception))

    def test_incomplete_pair_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "[CAP]\nforward_primer_1 = ACGT\nreverse_primer_1 = TGCA\nforward_primer_2 = GGAA\n[NCAP]\n",
                encoding="utf-8",
            )
            with self.assertRaises(BatchError) as caught:
                load_primer_config(path)
            self.assertIn("第 2 对", str(caught.exception))

    def test_missing_file_means_no_primers(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(load_primer_config(Path(tmp) / "missing.ini"), [])

    def test_unnumbered_key_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text("[CAP]\nforward_primer = ACGT\nreverse_primer = TGCA\n[NCAP]\n", encoding="utf-8")
            with self.assertRaises(BatchError):
                load_primer_config(path)

    def test_save_and_reload(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            save_primer_config(
                [
                    PrimerPair("ACGTACGTAC", "TGCATGCATG", "CAP"),
                    PrimerPair("GGAAGCTTCC", "CCTTAATTGG", "NCAP"),
                ],
                path,
            )
            text = path.read_text(encoding="utf-8")
            self.assertIn("[CAP]", text)
            self.assertIn("[NCAP]", text)
            self.assertIn("forward_primer_1 = ACGTACGTAC", text)
            self.assertIn("forward_primer_2 = GGAAGCTTCC", text)
            self.assertEqual(
                load_primer_config(path),
                [
                    PrimerPair("ACGTACGTAC", "TGCATGCATG", "CAP"),
                    PrimerPair("GGAAGCTTCC", "CCTTAATTGG", "NCAP"),
                ],
            )

    def test_cli_reads_primers_config_before_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "in").mkdir()
            config = root / "primers.ini"
            config.write_text("[CAP]\nforward_primer_1 = ACGT\n[NCAP]\n", encoding="utf-8")
            code = main(
                [
                    "--input",
                    str(root / "in"),
                    "--output",
                    str(root / "out"),
                    "--primers-config",
                    str(config),
                ]
            )
            self.assertEqual(code, 2)

    def test_cli_rejects_removed_primer_flags(self):
        with self.assertRaises(SystemExit):
            main(["--input", "in", "--output", "out", "--forward-primer", "ACGT", "--reverse-primer", "TGCA"])
