import tempfile
import unittest
from pathlib import Path

from hiv_assemble.cli import main
from hiv_assemble.errors import BatchError
from hiv_assemble.primer_config import load_primer_config, save_primer_config


class PrimerConfigTests(unittest.TestCase):
    def test_load_english_and_chinese_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "# comment\n正向引物 = ggaa gcttcc\n反向引物 = cctt aattgg\n",
                encoding="utf-8",
            )
            self.assertEqual(load_primer_config(path), [("ggaa gcttcc", "cctt aattgg")])

    def test_load_multiple_numbered_pairs(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "forward_primer = ACGTACGTAC\n"
                "reverse_primer = TGCATGCATG\n"
                "forward_primer_2 = GGAAGCTTCC\n"
                "reverse_primer_2 = CCTTAATTGG\n",
                encoding="utf-8",
            )
            self.assertEqual(
                load_primer_config(path),
                [("ACGTACGTAC", "TGCATGCATG"), ("GGAAGCTTCC", "CCTTAATTGG")],
            )

    def test_load_pair_sections(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "[pair1]\nforward_primer = ACGT\nreverse_primer = TGCA\n"
                "[pair2]\n正向引物 = GGAA\n反向引物 = CCTT\n",
                encoding="utf-8",
            )
            self.assertEqual(load_primer_config(path), [("ACGT", "TGCA"), ("GGAA", "CCTT")])

    def test_incomplete_pair_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text(
                "forward_primer = ACGT\nreverse_primer = TGCA\nforward_primer_2 = GGAA\n",
                encoding="utf-8",
            )
            with self.assertRaises(BatchError) as caught:
                load_primer_config(path)
            self.assertIn("第 2 对", str(caught.exception))

    def test_missing_file_means_no_primers(self):
        with tempfile.TemporaryDirectory() as tmp:
            self.assertEqual(load_primer_config(Path(tmp) / "missing.ini"), [])

    def test_unknown_key_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            path.write_text("foward_primer = ACGT\n", encoding="utf-8")
            with self.assertRaises(BatchError):
                load_primer_config(path)

    def test_save_and_reload(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "primers.ini"
            save_primer_config([("ACGTACGTAC", "TGCATGCATG"), ("GGAAGCTTCC", "CCTTAATTGG")], path)
            self.assertEqual(
                load_primer_config(path),
                [("ACGTACGTAC", "TGCATGCATG"), ("GGAAGCTTCC", "CCTTAATTGG")],
            )

    def test_cli_reads_primers_config_before_analysis(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root / "in").mkdir()
            config = root / "primers.ini"
            config.write_text("forward_primer = ACGT\n", encoding="utf-8")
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
