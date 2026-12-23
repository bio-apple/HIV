import tempfile
import unittest
from pathlib import Path

from hiv_assemble.counts import annotate_contig_counts, parse_cluster_counts, write_cap3_input
from hiv_assemble.errors import SampleError
from hiv_assemble.reads import read_fasta_records


CLSTR = """>Cluster 0
0	8nt, >short... *
>Cluster 1
0	12nt, >keep... *
1	12nt, >keepb... at +/100.00%
2	12nt, >keepc... at +/100.00%
"""


class CountFilterTests(unittest.TestCase):
    def test_parse_cluster_counts_uses_member_lines(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "in.clstr"
            path.write_text(CLSTR, encoding="ascii")
            self.assertEqual(parse_cluster_counts(path), {"short": 1, "keep": 3})

    def test_write_cap3_input_keeps_high_count_representatives(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            fasta = root / "cd-hit-est.fasta"
            clstr = root / "cd-hit-est.fasta.clstr"
            output = root / "cap3_input.fasta"
            fasta.write_text(">short\nACGTACGT\n>keep\nACGTACGTACGT\n", encoding="ascii")
            clstr.write_text(CLSTR, encoding="ascii")
            selected = write_cap3_input(fasta, clstr, output, 3)
            self.assertEqual(selected, [("keep_count3_len12", "ACGTACGTACGT")])
            self.assertEqual(read_fasta_records(output), selected)
            self.assertEqual(read_fasta_records(fasta), [("short", "ACGTACGT"), ("keep", "ACGTACGTACGT")])

    def test_annotate_contig_counts_sums_member_counts(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cap3_input = root / "cap3_input.fasta"
            contigs = root / "cap3_input.fasta.cap.contigs"
            ace = root / "cap3_input.fasta.cap.ace"
            cap3_input.write_text(
                ">a_count10_len4\nACGT\n>b_count12_len4\nTGCA\n",
                encoding="ascii",
            )
            contigs.write_text(">Contig1\nACGTACGT\n", encoding="ascii")
            ace.write_text(
                "AS 1 2\n\nCO Contig1 8 2 0 U\nACGTACGT\n\nRD a_count10_len4 4 0 0\nACGT\n\nRD b_count12_len4 4 0 0\nTGCA\n",
                encoding="ascii",
            )
            self.assertEqual(
                annotate_contig_counts(contigs, ace, cap3_input),
                [("Contig1_count22_len8", "ACGTACGT")],
            )

    def test_annotate_contig_counts_fails_when_member_missing(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            cap3_input = root / "cap3_input.fasta"
            contigs = root / "cap3_input.fasta.cap.contigs"
            ace = root / "cap3_input.fasta.cap.ace"
            cap3_input.write_text(">a_count10_len4\nACGT\n", encoding="ascii")
            contigs.write_text(">Contig1\nACGT\n", encoding="ascii")
            ace.write_text("CO Contig1 4 1 0 U\nACGT\nRD missing 4 0 0\nACGT\n", encoding="ascii")
            with self.assertRaises(SampleError) as caught:
                annotate_contig_counts(contigs, ace, cap3_input)
            self.assertIn("无法汇总 contig Contig1 的来源 count", str(caught.exception))
