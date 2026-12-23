import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.input_selection import classify_drop, classify_typed_input, unique_paths
from hiv_assemble.pipeline import run_batch


class InputSelectionTests(unittest.TestCase):
    def test_typed_folder_and_fastq(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            fastq = folder / "S_R1.fastq.gz"
            fastq.write_text("", encoding="ascii")
            self.assertEqual(classify_typed_input(str(folder))[0], "folder")
            self.assertEqual(classify_typed_input(str(fastq))[0], "files")
            self.assertEqual(classify_typed_input(str(folder / "missing"))[0], "invalid")
            self.assertEqual(classify_typed_input("")[0], "empty")

    def test_drop_folder_files_and_reject_mixed(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            r1 = folder / "S_R1.fastq.gz"
            r2 = folder / "S_R2.fq"
            note = folder / "readme.txt"
            r1.write_text("", encoding="ascii")
            r2.write_text("", encoding="ascii")
            note.write_text("", encoding="ascii")
            self.assertEqual(classify_drop([str(folder)])[0], "folder")
            kind, payload, error = classify_drop([str(r1), str(r2), str(r1)])
            self.assertEqual(kind, "files")
            self.assertIsNone(error)
            self.assertEqual(len(payload), 2)
            self.assertEqual(classify_drop([str(folder), str(r1)])[0], "reject")
            self.assertEqual(classify_drop([str(note)])[0], "reject")

    def test_unique_paths(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "S_R1.fastq"
            path.write_text("", encoding="ascii")
            self.assertEqual(unique_paths([path, path]), [path])

    def test_missing_selected_files_stop_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(BatchError) as caught:
                run_batch(None, root / "out", input_files=[root / "missing_R1.fastq"])
            self.assertIn("不存在", str(caught.exception))
