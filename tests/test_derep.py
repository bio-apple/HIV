import tempfile
import unittest
from pathlib import Path

from hiv_assemble.derep import dereplicate, parse_cdhit_clusters, records_from_clusters, write_derep_fasta
from hiv_assemble.errors import SampleError
from hiv_assemble.reads import representative_sequence


class DerepTests(unittest.TestCase):
    def test_reverse_complement_counts_together(self):
        records = dereplicate(["ACGT", "ACGT", "ACGT"], max_unique=10)
        self.assertEqual(records, [("seq1_3_4", "ACGT")])

        records = dereplicate(["ACGT", "ACGT"], max_unique=10)
        self.assertEqual(representative_sequence("ACGT"), "ACGT")

        records = dereplicate(["AAAC", "GTTT"], max_unique=10)
        self.assertEqual(records[0][0], "seq1_2_4")
        self.assertEqual(records[0][1], "AAAC")

    def test_sort_by_count_then_sequence(self):
        records = dereplicate(["GGGG", "ACGT", "ACGT", "TTTT"], max_unique=10)
        self.assertEqual([name for name, _ in records], ["seq1_2_4", "seq2_1_4", "seq3_1_4"])
        self.assertEqual(records[0][1], "ACGT")

    def test_limit(self):
        with self.assertRaises(SampleError):
            dereplicate(["AAAA", "CCCC"], max_unique=1)

    def test_limit_still_writes_derep_fasta(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "derep.fasta"
            with self.assertRaises(SampleError) as caught:
                write_derep_fasta(path, ["AAAA", "CCCC"], max_unique=1)
            self.assertIn("超过上限 1", str(caught.exception))
            text = path.read_text(encoding="ascii")
            self.assertIn(">seq1_1_4", text)
            self.assertIn(">seq2_1_4", text)

    def test_cluster_counts_and_representative(self):
        with tempfile.TemporaryDirectory() as tmp:
            clstr = Path(tmp) / "cdhit.fasta.clstr"
            clstr.write_text(
                ">Cluster 0\n0\t4nt, >merged1... *\n1\t4nt, >merged2... at -/100.00%\n>Cluster 1\n0\t4nt, >merged3... *\n",
                encoding="ascii",
            )
            records = records_from_clusters(
                {"merged1": "AAAC", "merged2": "GTTT", "merged3": "CCCC"},
                parse_cdhit_clusters(clstr),
            )
            self.assertEqual(records[0], ("seq1_2_4", "AAAC"))
            self.assertEqual(records[1][0], "seq2_1_4")

    def test_illegal_base(self):
        with self.assertRaises(SampleError):
            dereplicate(["ACGTX"], max_unique=10)


if __name__ == "__main__":
    unittest.main()
