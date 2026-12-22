import unittest

from hiv_assemble.derep import dereplicate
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

    def test_illegal_base(self):
        with self.assertRaises(SampleError):
            dereplicate(["ACGTX"], max_unique=10)


if __name__ == "__main__":
    unittest.main()
