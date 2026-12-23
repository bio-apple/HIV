import sys
import tempfile
import unittest
from pathlib import Path

from hiv_assemble.errors import BatchError
from hiv_assemble.fastq.pairing import apply_manual_pair, scan_fastq_files
from hiv_assemble.gui import fastq_filetypes
from hiv_assemble.input_selection import (
    classify_drop,
    classify_typed_input,
    keep_manual_pairs,
    merge_selected_files,
    remove_selected_samples,
    unique_paths,
)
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
            other = Path(tmp) / "S_R2.fastq"
            other.write_text("", encoding="ascii")
            self.assertEqual(merge_selected_files([path], [path, other]), [path, other])

    def test_macos_file_dialog_patterns_are_single_extensions(self):
        if sys.platform != "darwin":
            self.skipTest("macOS file dialog is the crash site")
        for _label, pattern in fastq_filetypes():
            suffix = pattern.removeprefix("*").removeprefix(".")
            self.assertNotIn(".", suffix)
            self.assertNotIn(" ", pattern)

    def test_missing_selected_files_stop_batch(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            with self.assertRaises(BatchError) as caught:
                run_batch(None, root / "out", input_files=[root / "missing_R1.fastq"])
            self.assertIn("不存在", str(caught.exception))

    def test_remove_selected_samples_keeps_other_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            names = [
                "11_R2.fastq.gz",
                "23_R1.fastq.gz",
                "23_R2.fastq.gz",
                "24_R1.fastq.gz",
                "24_R2.fastq.gz",
                "notes.fastq.gz",
            ]
            files = []
            for name in names:
                path = folder / name
                path.write_text("", encoding="ascii")
                files.append(path)
            scan = scan_fastq_files(files)
            remaining = remove_selected_samples(files, scan, ["11"])
            self.assertEqual(
                [path.name for path in remaining],
                ["23_R1.fastq.gz", "23_R2.fastq.gz", "24_R1.fastq.gz", "24_R2.fastq.gz", "notes.fastq.gz"],
            )

    def test_remove_last_samples_keeps_unpaired_files(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            files = []
            for name in ["1_R1.fastq.gz", "1_R2.fastq.gz", "notes.fastq.gz"]:
                path = folder / name
                path.write_text("", encoding="ascii")
                files.append(path)
            scan = scan_fastq_files(files)
            remaining = remove_selected_samples(files, scan, ["1"])
            self.assertEqual([path.name for path in remaining], ["notes.fastq.gz"])

    def test_remove_selected_samples_keeps_shared_manual_pair_file(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            files = []
            for name in ["A_R1.fastq.gz", "A_R2.fastq.gz", "B_R2.fastq.gz"]:
                path = folder / name
                path.write_text("", encoding="ascii")
                files.append(path)
            scan = scan_fastq_files(files)
            apply_manual_pair(scan, "B", files[0], files[2])
            remaining = remove_selected_samples(files, scan, ["A"])
            self.assertEqual([path.name for path in remaining], ["A_R1.fastq.gz", "B_R2.fastq.gz"])
            kept = keep_manual_pairs([("B", files[0], files[2]), ("A", files[0], files[1])], remaining, ["A"])
            self.assertEqual(kept, [("B", files[0], files[2])])
