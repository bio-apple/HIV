import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from datetime import datetime

from hiv_assemble.paths import (
    default_batch_name,
    gui_artifact_dir,
    gui_open_dir,
    gui_write_dir,
    prepare_output_dir,
    require_existing_file,
    require_input_dir,
    validate_batch_name,
)


class PathCheckTests(unittest.TestCase):
    def test_input_must_be_existing_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            folder = root / "in"
            folder.mkdir()
            self.assertEqual(require_input_dir(folder), folder.resolve())
            missing = root / "missing"
            with self.assertRaises(BatchError) as caught:
                require_input_dir(missing)
            self.assertIn("输入文件夹不存在", str(caught.exception))
            file_path = root / "reads.txt"
            file_path.write_text("x", encoding="ascii")
            with self.assertRaises(BatchError) as caught:
                require_input_dir(file_path)
            self.assertIn("输入路径不是文件夹", str(caught.exception))

    def test_output_may_be_created_but_must_not_be_a_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            missing = root / "out"
            self.assertEqual(prepare_output_dir(missing), missing.resolve())
            file_path = root / "out.txt"
            file_path.write_text("x", encoding="ascii")
            with self.assertRaises(BatchError) as caught:
                prepare_output_dir(file_path)
            self.assertIn("输出路径不是文件夹", str(caught.exception))

    def test_manual_pair_and_primer_files_must_exist(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            present = root / "R1.fastq"
            present.write_text("@r\nACGT\n+\nIIII\n", encoding="ascii")
            self.assertEqual(require_existing_file(present, "R1 文件"), present.resolve())
            with self.assertRaises(BatchError) as caught:
                require_existing_file(root / "missing.ini", "引物配置文件")
            self.assertIn("引物配置文件不存在", str(caught.exception))

    def test_unc_paths_are_rejected(self):
        with self.assertRaises(BatchError) as caught:
            require_input_dir(r"\\server\share\reads")
        self.assertIn("不支持网络路径", str(caught.exception))

    def test_batch_name_accepts_chinese_and_inner_spaces(self):
        self.assertEqual(validate_batch_name("  批次 1  "), "批次 1")
        self.assertEqual(validate_batch_name(""), "")
        self.assertEqual(validate_batch_name("   "), "")

    def test_batch_name_rejects_illegal_folder_names(self):
        for name, message in (
            ("a/b", "单独一层"),
            (".", "单独一层"),
            ("..", "单独一层"),
            ("bad:name", "不能使用的字符"),
            ("trail.", "句点结尾"),
            ("CON", "系统保留名"),
            ("lpt1", "系统保留名"),
        ):
            with self.assertRaises(BatchError) as caught:
                validate_batch_name(name)
            self.assertIn(message, str(caught.exception))

    def test_default_batch_name_uses_local_timestamp(self):
        self.assertEqual(default_batch_name(datetime(2026, 12, 23, 17, 31, 0)), "20261223-173100")

    def test_gui_paths_use_batch_folder_when_named(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            self.assertEqual(gui_write_dir(root, "batch1"), root / "batch1")
            self.assertEqual(gui_artifact_dir(root, "batch1"), root / "batch1")
            self.assertEqual(gui_artifact_dir(root, ""), root)
            self.assertEqual(gui_open_dir(root, "batch1"), root)
            (root / "batch1").mkdir()
            self.assertEqual(gui_open_dir(root, "batch1"), root / "batch1")
            self.assertEqual(gui_open_dir(root, ""), root)


if __name__ == "__main__":
    unittest.main()
