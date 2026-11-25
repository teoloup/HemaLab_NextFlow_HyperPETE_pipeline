"""Unit tests for bin/mark_sv_artifacts.py.

Run from the repository root with:  python3 -m unittest discover -s tests -v
The tests use small hand-made VCFs shaped like Manta tumorSV output.
"""

import importlib.util
import io
import os
import shutil
import tempfile
import unittest
from contextlib import redirect_stdout

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "mark_sv_artifacts.py")
spec = importlib.util.spec_from_file_location("mark_sv_artifacts", SCRIPT)
msa = importlib.util.module_from_spec(spec)
spec.loader.exec_module(msa)

HEADER = (
    "##fileformat=VCFv4.1\n"
    '##INFO=<ID=IMPRECISE,Number=0,Type=Flag,Description="Imprecise structural variation">\n'
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">\n'
    '##INFO=<ID=SVLEN,Number=.,Type=Integer,Description="Difference in length between REF and ALT alleles">\n'
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant described in this record">\n'
    '##INFO=<ID=CIPOS,Number=2,Type=Integer,Description="Confidence interval around POS">\n'
    '##INFO=<ID=CIEND,Number=2,Type=Integer,Description="Confidence interval around END">\n'
    '##INFO=<ID=MATEID,Number=.,Type=String,Description="ID of mate breakend">\n'
    '##FORMAT=<ID=PR,Number=.,Type=Integer,Description="Spanning paired-read support">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\n"
)


def bnd_pair(name, pos1, pos2, cipos=None, ascending_alt=False):
    """Two breakend records joining chr1:pos1 and chr1:pos2."""
    ci = ";IMPRECISE;CIPOS=%d,%d" % cipos if cipos else ""
    if ascending_alt:
        alt1, alt2 = "[chr1:%d[G" % pos2, "[chr1:%d[C" % pos1
    else:
        alt1, alt2 = "G]chr1:%d]" % pos2, "C]chr1:%d]" % pos1
    return [
        "chr1\t%d\t%s:1\tG\t%s\t.\tPASS\tSVTYPE=BND;MATEID=%s:0%s\tPR\t10,5" % (pos1, name, alt1, name, ci),
        "chr1\t%d\t%s:0\tC\t%s\t.\tPASS\tSVTYPE=BND;MATEID=%s:1%s\tPR\t10,5" % (pos2, name, alt2, name, ci),
    ]


def deletion(name, start, end):
    return ["chr2\t%d\t%s\tA\t<DEL>\t.\tPASS\tEND=%d;SVTYPE=DEL;SVLEN=-%d\tPR\t10,5" % (start, name, end, end - start)]


def insertion(name, pos, length):
    return ["chr3\t%d\t%s\tA\t<INS>\t.\tPASS\tEND=%d;SVTYPE=INS;SVLEN=%d\tPR\t10,5" % (pos, name, pos, length)]


class MarkSvArtifactsTest(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write_batch(self, samples):
        paths = []
        for index, records in enumerate(samples):
            path = os.path.join(self.tmp, "S%d_Manta_tumorSV.vcf" % index)
            with open(path, "w") as handle:
                handle.write(HEADER + "".join(line + "\n" for line in records))
            paths.append(path)
        return paths

    def run_batch(self, samples, threshold=0.5, window=10):
        paths = self.write_batch(samples)
        outdir = os.path.join(self.tmp, "marked")
        with redirect_stdout(io.StringIO()):
            msa.mark_batch(paths, threshold, window, outdir, os.path.join(self.tmp, "counts.tsv"))
        results = []
        for path in paths:
            out_path = os.path.join(outdir, msa.output_name(path))
            with open(out_path) as handle:
                lines = handle.read().splitlines()
            records = [line.split("\t") for line in lines if not line.startswith("#")]
            results.append(([line for line in lines if line.startswith("#")],
                            [msa.parse_info(cols[7]) for cols in records]))
        return results

    def test_recurrent_breakends_are_marked(self):
        samples = [bnd_pair("A", 1000, 1100), bnd_pair("B", 1003, 1098), bnd_pair("C", 997, 1102), []]
        results = self.run_batch(samples)
        for header, infos in results[:3]:
            for info in infos:
                self.assertEqual(info["SVBatchCount"], "3")
                self.assertIs(info["MarkedArtifact"], True)
                self.assertEqual(info["ArtifactFreqInBatch"], "0.75")

    def test_breakend_orientation_must_match(self):
        samples = [bnd_pair("A", 1000, 1100), bnd_pair("B", 1000, 1100, ascending_alt=True)]
        for _, infos in self.run_batch(samples):
            for info in infos:
                self.assertEqual(info["SVBatchCount"], "1")
                self.assertNotIn("MarkedArtifact", info)

    def test_confidence_interval_widens_the_match(self):
        samples = [bnd_pair("A", 1000, 1100), bnd_pair("B", 1080, 1180, cipos=(-100, 100))]
        for _, infos in self.run_batch(samples):
            for info in infos:
                self.assertEqual(info["SVBatchCount"], "2")
                self.assertIs(info["MarkedArtifact"], True)

    def test_window_limits_precise_breakpoints(self):
        samples = [bnd_pair("A", 1000, 1100), bnd_pair("B", 1015, 1115)]
        self.assertEqual(self.run_batch(samples, window=10)[0][1][0]["SVBatchCount"], "1")
        self.assertEqual(self.run_batch(samples, window=20)[0][1][0]["SVBatchCount"], "2")

    def test_deletions_need_both_ends(self):
        samples = [deletion("D1", 5000, 6000), deletion("D2", 5004, 6003), deletion("D3", 5000, 6500)]
        results = self.run_batch(samples)
        self.assertEqual(results[0][1][0]["SVBatchCount"], "2")
        self.assertEqual(results[2][1][0]["SVBatchCount"], "1")

    def test_insertions_need_similar_length(self):
        samples = [insertion("I1", 7000, 30), insertion("I2", 7002, 33), insertion("I3", 7000, 90)]
        results = self.run_batch(samples)
        self.assertEqual(results[0][1][0]["SVBatchCount"], "2")
        self.assertEqual(results[2][1][0]["SVBatchCount"], "1")

    def test_single_sample_batch_marks_nothing(self):
        (header, infos), = self.run_batch([bnd_pair("A", 1000, 1100)])
        for info in infos:
            self.assertEqual(info["SVBatchCount"], "1")
            self.assertNotIn("MarkedArtifact", info)

    def test_header_and_records_are_kept(self):
        samples = [bnd_pair("A", 1000, 1100) + deletion("D1", 5000, 6000), bnd_pair("B", 1001, 1101)]
        header, infos = self.run_batch(samples)[0]
        self.assertEqual(len(infos), 3)
        self.assertEqual(infos[2]["SVTYPE"], "DEL")
        self.assertEqual(infos[2]["END"], "6000")
        self.assertTrue(header[-1].startswith("#CHROM"))
        for key in msa.OWN_INFO_KEYS:
            self.assertEqual(sum(1 for line in header if line.startswith("##INFO=<ID=%s," % key)), 1)
        self.assertTrue(any(line.startswith("##mark_sv_artifacts=<BatchSize=2,") for line in header))

    def test_threshold_rounding(self):
        self.assertEqual(msa.min_mark_count(10, 0.3), 3)
        self.assertEqual(msa.min_mark_count(4, 0.5), 2)
        self.assertEqual(msa.min_mark_count(1, 0.5), 2)

    def test_counts_table_lists_recurrent_records(self):
        samples = [bnd_pair("A", 1000, 1100), bnd_pair("B", 1002, 1101), deletion("D1", 5000, 6000)]
        self.run_batch(samples)
        with open(os.path.join(self.tmp, "counts.tsv")) as handle:
            rows = [line.split("\t") for line in handle.read().splitlines() if not line.startswith(("#", "vcf\t"))]
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(row[7] == "2" and row[9] == "yes" for row in rows))


if __name__ == "__main__":
    unittest.main()
