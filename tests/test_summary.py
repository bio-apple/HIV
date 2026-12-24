import tempfile
import unittest
from pathlib import Path

from hiv_assemble.summary import (
    empty_qc,
    format_qc_display_row,
    list_analysis_records,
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
                    "cap_primer_kept_pairs",
                    "ncap_primer_kept_pairs",
                    "merged_reads",
                    "cap_merged_reads",
                    "ncap_merged_reads",
                    "unique_sequences",
                    "cap_unique_sequences",
                    "ncap_unique_sequences",
                    "filtered_sequences",
                    "cap_filtered_sequences",
                    "ncap_filtered_sequences",
                    "contigs",
                    "status",
                    "note",
                ],
            )
            self.assertEqual(table[1][0], "S1")
            self.assertEqual(table[1][1:16], [""] * 15)
            self.assertEqual(table[1][16:], ["failed", "核对失败"])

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
            self.assertEqual(pending[16:], ["not_run", "not run"])

    def test_qc_display_adds_thousands_separators_only_to_counts(self):
        headers = [
            "sample",
            "raw_read_pairs",
            "clean_reads",
            "primer_kept_pairs",
            "cap_primer_kept_pairs",
            "ncap_primer_kept_pairs",
            "merged_reads",
            "cap_merged_reads",
            "ncap_merged_reads",
            "unique_sequences",
            "cap_unique_sequences",
            "ncap_unique_sequences",
            "filtered_sequences",
            "cap_filtered_sequences",
            "ncap_filtered_sequences",
            "contigs",
            "status",
            "note",
        ]
        row = ["1", "595478", "699604", "", "250657", "12", "7122", "7000", "122", "5726", "5600", "126", "17", "16", "1", "1", "success", "过滤前 reads 595478"]
        self.assertEqual(
            format_qc_display_row(headers, row),
            ["1", "595,478", "699,604", "", "250,657", "12", "7,122", "7,000", "122", "5,726", "5,600", "126", "17", "16", "1", "1", "success", "过滤前 reads 595478"],
        )
        blank = ["S2"] + [""] * 15 + ["skipped", ""]
        self.assertEqual(format_qc_display_row(headers, blank), blank)

    def test_list_analysis_records_includes_batch_folders_and_old_root_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_batch_qc_summary(
                root / "batch_summary.csv",
                [
                    {"sample": "11", "status": "skipped", "note": "", **empty_qc()},
                    {"sample": "23", "status": "skipped", "note": "", **empty_qc()},
                ],
            )
            (root / "11").mkdir()
            batch = root / "batch1"
            batch.mkdir()
            write_batch_qc_summary(
                batch / "batch_summary.csv",
                [
                    {"sample": "A", "status": "success", "note": "", **empty_qc()},
                    {"sample": "B", "status": "failed", "note": "x", **empty_qc()},
                ],
            )
            (batch / "batch_summary.txt").write_text("ok\n", encoding="utf-8")
            records = {item["label"]: item for item in list_analysis_records(root)}
            self.assertEqual(set(records), {"旧结果", "batch1"})
            self.assertEqual(records["旧结果"]["batch_name"], "")
            self.assertEqual(records["旧结果"]["skipped"], 2)
            self.assertEqual(records["batch1"]["success"], 1)
            self.assertEqual(records["batch1"]["failed"], 1)
            self.assertTrue(records["batch1"]["has_summary"])


if __name__ == "__main__":
    unittest.main()
