import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.runtime import choose_cap3, choose_fastp, needs_ascii_workdir


class RuntimeSelectionTests(unittest.TestCase):
    def test_no_wsl_falls_back_to_cygwin(self):
        mode, label, command, cygwin_bin = choose_cap3(
            "nt",
            None,
            (Path("C:/app/tools/cygwin/bin/cap3.exe"), Path("C:/app/tools/cygwin/bin")),
            None,
        )
        self.assertEqual(mode, "cygwin")
        self.assertIn("Cygwin", label)
        self.assertTrue(command[0].endswith("cap3.exe"))
        self.assertEqual(cygwin_bin, Path("C:/app/tools/cygwin/bin"))

    def test_wsl_preferred_over_cygwin(self):
        mode, label, command, _ = choose_cap3(
            "nt",
            ["wsl", "-d", "Ubuntu-24.04", "--", "/opt/hiv-amplicon/cap3"],
            (Path("cap3.exe"), Path("bin")),
            None,
        )
        self.assertEqual(mode, "wsl")
        self.assertIn("WSL", label)
        self.assertEqual(command[0], "wsl")

    def test_missing_cap3_is_clear_error(self):
        with self.assertRaises(BatchError) as caught:
            choose_cap3("nt", None, None, None)
        self.assertIn("未找到可用的 CAP3", str(caught.exception))

    def test_no_wsl_uses_windows_fastp(self):
        mode, label, command = choose_fastp("nt", None, Path("C:/app/tools/fastp/fastp.exe"), None)
        self.assertEqual(mode, "windows")
        self.assertIn("fastp.exe", label)
        self.assertTrue(command[0].endswith("fastp.exe"))

    def test_missing_fastp_is_clear_error(self):
        with self.assertRaises(BatchError) as caught:
            choose_fastp("nt", None, None, None)
        self.assertIn("未找到 fastp", str(caught.exception))

    def test_chinese_space_and_long_paths_need_ascii_workdir(self):
        self.assertTrue(needs_ascii_workdir([Path("/tmp/中文/reads.fastq")]))
        self.assertTrue(needs_ascii_workdir([Path("/tmp/has space/reads.fastq")]))
        self.assertTrue(needs_ascii_workdir([Path("/tmp/" + "a" * 200 + "/reads.fastq")]))
        self.assertFalse(needs_ascii_workdir([Path("/tmp/plain/reads.fastq")]))


if __name__ == "__main__":
    unittest.main()
