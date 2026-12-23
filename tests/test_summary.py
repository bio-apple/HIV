import tempfile
import unittest
from pathlib import Path

from hiv_assemble.summary import empty_qc, read_qc_table, write_batch_qc_summary, write_sample_summary


class SummaryTests(unittest.TestCase):
    def test_qc_table_uses_bom_tabs_and_blank_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample_summary.tsv"
            row = {
                "sample": "S1",
                "status": "failed",
                "note": "核对失败",
                **empty_qc(),
            }
            write_sample_summary(path, row)
            self.assertTrue(path.read_bytes().startswith(b"\xef\xbb\xbf"))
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

            batch = Path(tmp) / "batch_summary.tsv"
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


if __name__ == "__main__":
    unittest.main()
