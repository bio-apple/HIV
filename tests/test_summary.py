import tempfile
import unittest
from pathlib import Path

from hiv_assemble.summary import (
    empty_qc,
    format_qc_display_row,
    read_qc_table,
    write_batch_qc_summary,
    write_sample_summary,
)


class SummaryTests(unittest.TestCase):
    def test_qc_table_uses_bom_commas_and_blank_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample_summary.csv"
            row = {
                "sample": "S1",
                "status": "failed",
                "note": "核对失败",
                **empty_qc(),
            }
            write_sample_summary(path, row)
            raw = path.read_bytes()
            self.assertTrue(raw.startswith(b"\xef\xbb\xbf"))
            self.assertIn(b"sample,raw_read_pairs,clean_reads", raw)
            self.assertNotIn(b"\t", raw)
            table = read_qc_table(path)
            self.assertEqual(
                table[0],
                [
                    "sample",
                    "raw_read_pairs",
                    "clean_reads",
                    "primer_kept_pairs",
                    "merged_reads",
                    "unique_sequences",
                    "filtered_sequences",
                    "contigs",
                    "status",
                    "note",
                ],
            )
            self.assertEqual(table[1][0], "S1")
            self.assertEqual(table[1][1:8], ["", "", "", "", "", "", ""])
            self.assertEqual(table[1][8:], ["failed", "核对失败"])

            batch = Path(tmp) / "batch_summary.csv"
            write_batch_qc_summary(
                batch,
                [
                    row,
                    {"sample": "S2", "status": "pending", "note": "not run"},
                ],
            )
            pending = read_qc_table(batch)[2]
            self.assertEqual(pending[0], "S2")
            self.assertEqual(pending[8:], ["not_run", "not run"])

    def test_qc_display_adds_thousands_separators_only_to_counts(self):
        headers = [
            "sample",
            "raw_read_pairs",
            "clean_reads",
            "primer_kept_pairs",
            "merged_reads",
            "unique_sequences",
            "filtered_sequences",
            "contigs",
            "status",
            "note",
        ]
        row = ["1", "595478", "699604", "250657", "7122", "5726", "17", "1", "success", "过滤前 reads 595478"]
        self.assertEqual(
            format_qc_display_row(headers, row),
            ["1", "595,478", "699,604", "250,657", "7,122", "5,726", "17", "1", "success", "过滤前 reads 595478"],
        )
        self.assertEqual(format_qc_display_row(headers, ["S2", "", "", "", "", "", "", "", "skipped", ""]), ["S2", "", "", "", "", "", "", "", "skipped", ""])


if __name__ == "__main__":
    unittest.main()
