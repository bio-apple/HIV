import os
import stat
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError, SampleError
from hiv_assemble.gui import format_runtime_summary
from hiv_assemble.runtime import Toolchain, run_logged
from hiv_assemble.runtime import (
    binary_architecture,
    choose_cap3,
    choose_fastp,
    ensure_local_tool,
    host_architecture,
    needs_ascii_workdir,
    require_expected_version,
    to_guest_path,
)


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

    def test_wsl_preferred_for_fastp(self):
        mode, label, command = choose_fastp(
            "nt",
            ["wsl", "-d", "Ubuntu-24.04", "--", "/opt/hiv-amplicon/fastp"],
            Path("C:/app/tools/fastp/fastp.exe"),
            None,
        )
        self.assertEqual(mode, "wsl")
        self.assertIn("WSL", label)
        self.assertEqual(command[0], "wsl")

    def test_no_wsl_uses_windows_fastp(self):
        mode, label, command = choose_fastp("nt", None, Path("C:/app/tools/fastp/fastp.exe"), None)
        self.assertEqual(mode, "windows")
        self.assertIn("fastp.exe", label)
        self.assertTrue(command[0].endswith("fastp.exe"))

    def test_missing_fastp_is_clear_error(self):
        with self.assertRaises(BatchError) as caught:
            choose_fastp("nt", None, None, None)
        self.assertIn("未找到 fastp", str(caught.exception))

    def test_host_architecture_is_known(self):
        self.assertIn(host_architecture(), {"x64", "arm64", "x86"})

    def test_guest_paths_do_not_keep_windows_separators(self):
        self.assertEqual(to_guest_path(r"C:\data\样本\R1.fastq", "wsl"), "/mnt/c/data/样本/R1.fastq")
        self.assertEqual(to_guest_path(r"D:\out\reads.fasta", "cygwin"), "/cygdrive/d/out/reads.fasta")
        self.assertNotIn("\\", to_guest_path(r"C:\data\R1.fastq", "wsl"))

    def test_unc_path_is_rejected(self):
        with self.assertRaises(BatchError):
            to_guest_path(r"\\server\share\R1.fastq", "wsl")

    def test_elf_architecture_is_read(self):
        header = bytearray(64)
        header[0:4] = b"\x7fELF"
        header[18:20] = (62).to_bytes(2, "little")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "tool"
            path.write_bytes(header)
            self.assertEqual(binary_architecture(path), "x64")

    def test_missing_execute_permission_is_rejected(self):
        if os.name == "nt":
            self.skipTest("Windows 不使用执行位")
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "tool"
            path.write_text("#!/bin/sh\n", encoding="ascii")
            path.chmod(stat.S_IRUSR)
            with self.assertRaises(BatchError) as caught:
                ensure_local_tool(path, "fastp")
            self.assertIn("执行权限", str(caught.exception))

    def test_external_timeout_is_reported(self):
        with tempfile.TemporaryDirectory() as tmp:
            log_path = Path(tmp) / "tool.log"
            with self.assertRaises(SampleError) as caught:
                run_logged(
                    ["python3", "-c", "import time; time.sleep(5)"],
                    log_path,
                    None,
                    timeout_seconds=1,
                )
            self.assertIn("超过 1 秒", str(caught.exception))
            self.assertIn("command:", log_path.read_text(encoding="utf-8"))
            self.assertTrue(log_path.with_name("tool.stderr.log").exists())

    def test_expected_tool_versions_are_accepted(self):
        self.assertEqual(require_expected_version("FLASH v1.2.11", "1.2.11", "FLASH"), "1.2.11")
        self.assertEqual(require_expected_version("fastp 1.3.3", "1.3.3", "fastp"), "1.3.3")
        self.assertEqual(require_expected_version("5.2", "5.2", "cutadapt"), "5.2")
        self.assertEqual(require_expected_version("CD-HIT version 4.8.1", "4.8.1", "cd-hit-est"), "4.8.1")
        self.assertEqual(
            require_expected_version(
                "VersionDate: 02/10/15  Size of long: 8",
                "2015-02-11",
                "CAP3",
                ("2015-02-11", "02/10/15"),
            ),
            "2015-02-11",
        )

    def test_missing_or_wrong_tool_version_is_rejected(self):
        with self.assertRaises(BatchError) as missing:
            require_expected_version("", "1.2.11", "FLASH")
        self.assertIn("未能读取程序版本", str(missing.exception))
        with self.assertRaises(BatchError) as wrong:
            require_expected_version("FLASH v1.2.10", "1.2.11", "FLASH")
        self.assertIn("版本不符", str(wrong.exception))
        with self.assertRaises(BatchError) as cap3:
            require_expected_version("VersionDate: 01/01/00", "2015-02-11", "CAP3", ("2015-02-11", "02/10/15"))
        self.assertIn("版本不符", str(cap3.exception))

    def test_chinese_space_and_long_paths_need_ascii_workdir(self):
        self.assertTrue(needs_ascii_workdir([Path("/tmp/中文/reads.fastq")]))
        self.assertTrue(needs_ascii_workdir([Path("/tmp/has space/reads.fastq")]))
        self.assertTrue(needs_ascii_workdir([Path("/tmp/" + "a" * 200 + "/reads.fastq")]))
        self.assertFalse(needs_ascii_workdir([Path("/tmp/plain/reads.fastq")]))

    def test_runtime_summary_omits_tool_paths(self):
        tools = Toolchain(
            flash=Path("/tmp/flash"),
            cap3_mode="local",
            cap3_label="本机 CAP3 (/Users/yfan/tools/cap3)",
            cap3_command=["/Users/yfan/tools/cap3"],
            fastp_mode="local",
            fastp_label="本机 fastp (/Users/yfan/tools/fastp)",
            fastp_command=["/Users/yfan/tools/fastp"],
            host_arch="arm64",
            cutadapt_version="5.2",
            cdhit_version="4.8.1",
        )
        text = format_runtime_summary(tools)
        self.assertEqual(
            text,
            "运行环境：arm64；FLASH 1.2.11；fastp 1.3.3（本机）；cutadapt 5.2；cd-hit-est 4.8.1；CAP3 2015-02-11（本机）",
        )
        self.assertNotIn("/Users/yfan/tools", text)


if __name__ == "__main__":
    unittest.main()
