"""Unit tests for bin/merge_featurecounts.py. Run from the repository root:
    python3 -m unittest discover -s tests/unit -p 'test_*.py'
"""
import importlib.util
import os
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SPEC = importlib.util.spec_from_file_location("mfc", os.path.join(HERE, "..", "..", "bin", "merge_featurecounts.py"))
mfc = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(mfc)

HEADER = "# Program:featureCounts v2.0.6\nGeneid\tChr\tStart\tEnd\tStrand\tLength\tgene_name\t{bam}\n"


def write_table(d, sample, rows):
    path = os.path.join(d, f"{sample}.featureCounts.tsv")
    with open(path, "w") as fh:
        fh.write(HEADER.format(bam=f"{sample}.sorted.bam"))
        for gene, name, count in rows:
            fh.write(f"{gene}\tI\t1\t10\t+\t10\t{name}\t{count}\n")
    return path


class MergeTest(unittest.TestCase):
    def test_merge_sorted_by_sample_with_names(self):
        with tempfile.TemporaryDirectory() as d:
            b = write_table(d, "B", [("g1", "GENE1", 5), ("g2", "GENE2", 0)])
            a = write_table(d, "A", [("g1", "GENE1", 1), ("g2", "GENE2", 2)])
            out = os.path.join(d, "merged.tsv")
            mfc.main(["-o", out, b, a])
            with open(out) as fh:
                lines = [l.rstrip("\n").split("\t") for l in fh]
            self.assertEqual(lines[0], ["gene_id", "gene_name", "A", "B"])
            self.assertEqual(lines[1], ["g1", "GENE1", "1", "5"])

    def test_gene_mismatch_fails(self):
        with tempfile.TemporaryDirectory() as d:
            a = write_table(d, "A", [("g1", "X", 1)])
            b = write_table(d, "B", [("g2", "Y", 1)])
            with self.assertRaises(SystemExit):
                mfc.main(["-o", os.path.join(d, "m.tsv"), a, b])


if __name__ == "__main__":
    unittest.main()
