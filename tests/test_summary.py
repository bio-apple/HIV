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
                    "样本名",
                    "原始读段对",
                    "清洁读段",
                    "去引物保留读段对",
                    "合并读段",
                    "去冗余序列",
                    "筛选后序列",
                    "contig 数",
                    "状态",
                    "说明",
                ],
            )
            self.assertEqual(table[1][0], "S1")
            self.assertEqual(table[1][1:8], ["", "", "", "", "", "", ""])
            self.assertEqual(table[1][8:], ["失败", "核对失败"])

            batch = Path(tmp) / "batch_summary.tsv"
            write_batch_qc_summary(
                batch,
                [
                    row,
                    {"sample": "S2", "status": "pending", "note": "未运行"},
                ],
            )
            pending = read_qc_table(batch)[2]
            self.assertEqual(pending[0], "S2")
            self.assertEqual(pending[8:], ["未运行", "未运行"])


if __name__ == "__main__":
    unittest.main()
