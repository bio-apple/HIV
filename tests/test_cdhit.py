import tempfile
import unittest
from pathlib import Path

from hiv_assemble.cdhit import parse_cdhit_clusters, records_from_clusters
from hiv_assemble.errors import SampleError


class CdhitTests(unittest.TestCase):
    def test_cluster_counts_and_representative(self):
        with tempfile.TemporaryDirectory() as tmp:
            clstr = Path(tmp) / "cdhit.fasta.clstr"
            clstr.write_text(
                ">Cluster 0\n0\t4nt, >merged1... *\n1\t4nt, >merged2... at +/100.00%\n>Cluster 1\n0\t4nt, >merged3... *\n",
                encoding="ascii",
            )
            records = records_from_clusters(
                {"merged1": "AAAC", "merged2": "AAAC", "merged3": "CCCC"},
                parse_cdhit_clusters(clstr),
            )
            self.assertEqual(records[0], ("seq1_2_4", "AAAC"))
            self.assertEqual(records[1][0], "seq2_1_4")

    def test_missing_cluster_member(self):
        with self.assertRaises(SampleError):
            records_from_clusters({"merged1": "AAAC"}, [["merged2"]])


if __name__ == "__main__":
    unittest.main()
