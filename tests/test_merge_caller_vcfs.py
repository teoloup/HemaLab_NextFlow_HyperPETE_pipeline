"""Unit tests for bin/merge_caller_vcfs.py.

Run from the repository root with:  python3 -m unittest discover -s tests -v
The tests use small hand-made VCFs shaped like Mutect2, VarDict and LoFreq output.
"""

import importlib.util
import os
import shutil
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "bin", "merge_caller_vcfs.py")
spec = importlib.util.spec_from_file_location("merge_caller_vcfs", SCRIPT)
mcv = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mcv)

CONTIGS = "##contig=<ID=chr1,length=248956422>\n##contig=<ID=chr2,length=242193529>\n"

MUTECT_HEADER = (
    "##fileformat=VCFv4.2\n"
    '##FILTER=<ID=PASS,Description="All filters passed">\n'
    '##FILTER=<ID=germline,Description="Evidence indicates this site is germline, not somatic">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele fractions of alternate alleles in the tumor">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">\n'
    '##FORMAT=<ID=F1R2,Number=R,Type=Integer,Description="Count of reads in F1R2 pair orientation">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Per-sample component statistics for strand bias">\n'
    '##INFO=<ID=AS_SB_TABLE,Number=1,Type=String,Description="Allele-specific forward/reverse read counts">\n'
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Approximate read depth">\n'
    '##INFO=<ID=MPOS,Number=A,Type=Integer,Description="median distance from end of read">\n'
    '##INFO=<ID=PON,Number=0,Type=Flag,Description="site found in panel of normals">\n'
    '##INFO=<ID=TLOD,Number=A,Type=Float,Description="Log 10 likelihood ratio score">\n'
    + CONTIGS +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)

VARDICT_HEADER = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n'
    '##INFO=<ID=PMEAN,Number=1,Type=Float,Description="Mean distance to the nearest read end">\n'
    '##INFO=<ID=SBF,Number=1,Type=Float,Description="Strand Bias Fisher p-value">\n'
    '##INFO=<ID=TYPE,Number=1,Type=String,Description="Variant Type">\n'
    '##FILTER=<ID=p8,Description="Mean Position in Reads Less than 8">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Total Depth">\n'
    '##FORMAT=<ID=VD,Number=1,Type=Integer,Description="Variant Depth">\n'
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FORMAT=<ID=AF,Number=A,Type=Float,Description="Allele Frequency">\n'
    '##FORMAT=<ID=RD,Number=2,Type=Integer,Description="Reference forward, reverse reads">\n'
    '##FORMAT=<ID=ALD,Number=2,Type=Integer,Description="Variant forward, reverse reads">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)

LOFREQ_HEADER = (
    "##fileformat=VCFv4.0\n"
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Raw Depth">\n'
    '##INFO=<ID=AF,Number=1,Type=Float,Description="Allele Frequency">\n'
    '##INFO=<ID=SB,Number=1,Type=Integer,Description="Phred-scaled strand bias at this position">\n'
    '##INFO=<ID=DP4,Number=4,Type=Integer,Description="Counts for ref-forward bases, ref-reverse, alt-forward and alt-reverse bases">\n'
    '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">\n'
    '##FILTER=<ID=min_dp_10,Description="Minimum Coverage 10">\n'
    + CONTIGS +
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def mutect(*rows):
    return MUTECT_HEADER + "".join("\t".join(r) + "\n" for r in rows)


def vardict(*rows):
    return VARDICT_HEADER + "".join("\t".join(r) + "\n" for r in rows)


def lofreq(*rows):
    return LOFREQ_HEADER + "".join("\t".join(r) + "\n" for r in rows)


MT_ROW = ["chr1", "100", ".", "C", "A", ".", "PASS",
          "AS_SB_TABLE=40,50|4,6;DP=100;MPOS=20;TLOD=20.5",
          "GT:AD:AF:DP:F1R2:SB", "0/1:90,10:0.098:100:40,5:40,50,4,6"]
VD_ROW = ["chr1", "100", ".", "C", "A", "95", "PASS",
          "DP=100;PMEAN=30;SBF=0.5;TYPE=SNV",
          "GT:DP:VD:AD:AF:RD:ALD", "0/1:100:20:80,20:0.2:40,40:10,10"]
LF_ROW = ["chr2", "500", ".", "G", "T", "60", "PASS",
          "DP=200;AF=0.05;SB=3;DP4=95,95,6,4"]


class MergeTest(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.mkdtemp()

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def write(self, name, text):
        path = os.path.join(self.tmp, name)
        with open(path, "w", newline="\n") as handle:
            handle.write(text)
        return path

    def run_merge(self, inputs, extra=None):
        out = os.path.join(self.tmp, "merged.vcf")
        argv = ["--sample", "S1", "--output", out]
        for spec in inputs:
            argv += ["--input", spec]
        mcv.main(argv + (extra or []))
        return self.parse(out)

    @staticmethod
    def parse(path):
        header = mcv.VcfHeader()
        header_lines, records = [], []
        with open(path) as handle:
            for line in handle:
                line = line.rstrip("\n")
                if line.startswith("##"):
                    header_lines.append(line)
                elif line.startswith("#CHROM"):
                    header.samples = line.split("\t")[9:]
                else:
                    cols = line.split("\t")
                    info = mcv.parse_info(cols[7])
                    fmt = mcv.parse_sample(cols[8], cols[9])
                    records.append({"cols": cols, "info": info, "fmt": fmt})
        header, _ = mcv.read_vcf(path)
        return header, header_lines, records

    def test_shared_call_keeps_both_callers_and_averages(self):
        header, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(VD_ROW)),
        ])
        self.assertEqual(len(recs), 1)
        rec = recs[0]
        self.assertEqual(rec["cols"][6], "PASS")
        self.assertEqual(rec["info"]["CALLERS"], "Mutect,VarDict")
        self.assertEqual(rec["info"]["NPASS"], "2")
        self.assertEqual(rec["info"]["CORE_MODE"], "umi2")
        fmt = rec["fmt"]
        self.assertEqual(list(fmt.keys())[:5], ["GT", "AD", "AF", "DP", "SB"])
        self.assertEqual(fmt["AD"], "85,15")          # mean of 90,10 and 80,20
        self.assertEqual(fmt["AF"], "0.15")           # mean of 0.1 and 0.2
        self.assertEqual(fmt["SB"], "40,45,7,8")      # mean of 40,50,4,6 and 40,40,10,10
        self.assertEqual(fmt["MT_U2_VAF"], "0.1")
        self.assertEqual(fmt["MT_U2_AF"], "0.098")    # Mutect's own model AF is kept
        self.assertEqual(fmt["VD_U2_VAF"], "0.2")
        self.assertEqual(fmt["VD_U2_RD"], "40,40")
        self.assertEqual(rec["info"]["MT_U2_TLOD"], "20.5")
        self.assertEqual(rec["info"]["VD_U2_SBF"], "0.5")
        self.assertEqual(rec["info"]["VD_U2_QUAL"], "95")
        # One top-level MPOS, the mean of Mutect2 MPOS and VarDict PMEAN, for add_dpaf's MPos column.
        self.assertEqual(rec["info"]["MPOS"], "25")
        self.assertRegex(rec["cols"][7], r"(?:^|;)MPOS=25(;|$)")
        # The comma-containing string survives and is declared Number=. so parsers keep it whole.
        self.assertEqual(rec["info"]["MT_U2_AS_SB_TABLE"], "40,50|4,6")
        self.assertEqual(header.info["MT_U2_AS_SB_TABLE"]["Number"], ".")

    def test_single_caller_uses_lofreq_counts(self):
        _, _, recs = self.run_merge(["LoFreq:strict:" + self.write("lf.vcf", lofreq(LF_ROW))])
        rec = recs[0]
        self.assertEqual(rec["cols"][6], "LowCallerSupport")
        self.assertEqual(rec["info"]["CALLERS"], "LoFreq")
        self.assertEqual(rec["info"]["CORE_MODE"], "strict")
        self.assertEqual(rec["fmt"]["GT"], "0/1")
        self.assertEqual(rec["fmt"]["AD"], "190,10")
        self.assertEqual(rec["fmt"]["AF"], "0.05")
        self.assertEqual(rec["fmt"]["SB"], "95,95,6,4")
        self.assertEqual(rec["info"]["LF_ST_SB"], "3")

    def test_failing_caller_filters_are_listed(self):
        vd_failed = list(VD_ROW)
        vd_failed[6] = "p8"
        header, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(vd_failed)),
        ])
        rec = recs[0]
        self.assertEqual(rec["cols"][6], "LowCallerSupport;p8")
        self.assertEqual(rec["info"]["VD_U2_FILTER"], "p8")
        self.assertIn("p8", header.filter)
        self.assertIn("VarDict", header.filter["p8"])

    def test_veto_filter_overrides_caller_majority(self):
        mt_germline = list(MT_ROW)
        mt_germline[6] = "germline"
        lf_same_site = ["chr1", "100", ".", "C", "A", "60", "PASS", "DP=100;AF=0.2;SB=0;DP4=40,40,10,10"]
        inputs = [
            "Mutect:umi2:" + self.write("mt.vcf", mutect(mt_germline)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(VD_ROW)),
            "LoFreq:umi2:" + self.write("lf.vcf", lofreq(lf_same_site)),
        ]
        _, _, plain = self.run_merge(inputs)
        self.assertEqual(plain[0]["cols"][6], "PASS")         # VarDict and LoFreq outvote Mutect2
        header, _, vetoed = self.run_merge(inputs, ["--veto-filters", "germline,panel_of_normals"])
        self.assertEqual(vetoed[0]["cols"][6], "germline")
        self.assertEqual(vetoed[0]["info"]["NPASS"], "2")
        self.assertIn("germline", header.filter)

    def test_min_pass_callers_option(self):
        _, _, recs = self.run_merge(["LoFreq:umi2:" + self.write("lf.vcf", lofreq(LF_ROW))],
                                    ["--min-pass-callers", "1"])
        self.assertEqual(recs[0]["cols"][6], "PASS")

    def test_mode_means_are_kept_apart(self):
        mt_strict = list(MT_ROW)
        mt_strict[9] = "0/1:10,10:0.5:20:5,5:5,5,5,5"
        _, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt_u2.vcf", mutect(MT_ROW)),
            "Mutect:strict:" + self.write("mt_st.vcf", mutect(mt_strict)),
        ])
        fmt = recs[0]["fmt"]
        self.assertEqual(fmt["U2_VAF"], "0.1")
        self.assertEqual(fmt["ST_VAF"], "0.5")
        self.assertEqual(fmt["AF"], "0.1")            # core comes from umi2
        self.assertEqual(recs[0]["info"]["CALLERS_UMI2"], "Mutect")
        self.assertEqual(recs[0]["info"]["CALLERS_STRICT"], "Mutect")

    def test_complex_representations_are_not_matched(self):
        vd_complex = list(VD_ROW)
        vd_complex[3], vd_complex[4] = "CAG", "ATT"
        _, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(vd_complex)),
        ])
        self.assertEqual(len(recs), 2)

    def test_multiallelic_records_are_split(self):
        multi = list(MT_ROW)
        multi[4] = "A,G"
        multi[7] = "AS_SB_TABLE=40,50|4,6|1,1;DP=100;TLOD=20.5,3.1"
        multi[9] = "0/1/2:90,10,5:0.098,0.05:105:40,5,2:40,50,5,7"
        _, _, recs = self.run_merge(["Mutect:umi2:" + self.write("mt.vcf", mutect(multi))])
        self.assertEqual([r["cols"][4] for r in recs], ["A", "G"])
        self.assertEqual(recs[1]["info"]["MT_U2_TLOD"], "3.1")
        self.assertEqual(recs[1]["fmt"]["MT_U2_AD"], "90,5")

    def test_every_written_key_is_declared(self):
        header, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(VD_ROW)),
            "LoFreq:strict:" + self.write("lf.vcf", lofreq(LF_ROW)),
        ])
        for rec in recs:
            for key in rec["info"]:
                self.assertIn(key, header.info, "INFO %s not declared" % key)
            for key in rec["fmt"]:
                self.assertIn(key, header.format, "FORMAT %s not declared" % key)
            for flt in rec["cols"][6].split(";"):
                self.assertIn(flt, header.filter, "FILTER %s not declared" % flt)
        self.assertEqual([r["cols"][0] for r in recs], ["chr1", "chr2"])

    def test_caller_flags_list_every_flag_with_caller_and_mode(self):
        mt_flagged = list(MT_ROW)
        mt_flagged[6] = "strand_bias;weak_evidence"
        vd_strict = list(VD_ROW)
        vd_strict[6] = "p8"
        lf_same_site = ["chr1", "100", ".", "C", "A", "60", "PASS", "DP=100;AF=0.2;SB=0;DP4=40,40,10,10"]
        _, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(mt_flagged)),
            "VarDict:umi2:" + self.write("vd.vcf", vardict(VD_ROW)),
            "LoFreq:umi2:" + self.write("lf.vcf", lofreq(lf_same_site)),
            "VarDict:strict:" + self.write("vd_st.vcf", vardict(vd_strict)),
        ])
        rec = recs[0]
        self.assertEqual(rec["cols"][6], "PASS")      # the vote is unchanged: VarDict and LoFreq pass
        self.assertEqual(rec["info"]["CALLER_FLAGS"], "MT_U2:strand_bias|weak_evidence,VD_ST:p8")
        _, _, clean = self.run_merge([
            "Mutect:umi2:" + self.write("mt2.vcf", mutect(MT_ROW)),
            "VarDict:umi2:" + self.write("vd2.vcf", vardict(VD_ROW)),
        ])
        self.assertNotIn("CALLER_FLAGS", clean[0]["info"])

    def test_required_mode_keeps_strict_only_calls_from_pass(self):
        vd_strict = list(VD_ROW)
        vd_strict[0], vd_strict[1], vd_strict[3], vd_strict[4] = "chr2", "500", "G", "T"
        inputs = [
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "VarDict:strict:" + self.write("vd_st.vcf", vardict(vd_strict)),
            "LoFreq:strict:" + self.write("lf_st.vcf", lofreq(LF_ROW)),
        ]
        _, _, plain = self.run_merge(inputs)
        self.assertEqual([r["cols"][6] for r in plain], ["LowCallerSupport", "PASS"])
        header, _, required = self.run_merge(inputs, ["--required-mode", "umi2"])
        self.assertEqual([r["cols"][6] for r in required], ["LowCallerSupport", "StrictOnly"])
        self.assertIn("StrictOnly", header.filter)
        self.assertIn("umi2", header.filter["StrictOnly"])
        self.assertIn("umi2 mode", header.filter["PASS"])

    def test_required_mode_accepts_a_filtered_call_in_that_mode(self):
        mt_umi2 = list(MT_ROW)
        mt_umi2[0], mt_umi2[1], mt_umi2[3], mt_umi2[4] = "chr2", "500", "G", "T"
        mt_umi2[6] = "strand_bias"
        vd_strict = list(VD_ROW)
        vd_strict[0], vd_strict[1], vd_strict[3], vd_strict[4] = "chr2", "500", "G", "T"
        _, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(mt_umi2)),
            "VarDict:strict:" + self.write("vd_st.vcf", vardict(vd_strict)),
            "LoFreq:strict:" + self.write("lf_st.vcf", lofreq(LF_ROW)),
        ], ["--required-mode", "umi2"])
        self.assertEqual(recs[0]["cols"][6], "PASS")   # strict evidence supports the flagged umi2 call
        self.assertEqual(recs[0]["info"]["CALLER_FLAGS"], "MT_U2:strand_bias")

    def test_required_mode_low_support_lists_both_reasons(self):
        lf_failed = list(LF_ROW)
        lf_failed[6] = "min_dp_10"
        _, _, recs = self.run_merge([
            "Mutect:umi2:" + self.write("mt.vcf", mutect(MT_ROW)),
            "LoFreq:strict:" + self.write("lf_st.vcf", lofreq(lf_failed)),
        ], ["--required-mode", "umi2"])
        self.assertEqual(recs[1]["cols"][6], "LowCallerSupport;StrictOnly;min_dp_10")

    def test_required_mode_must_be_an_input_mode(self):
        with self.assertRaises(SystemExit):
            self.run_merge(["LoFreq:strict:" + self.write("lf.vcf", lofreq(LF_ROW))],
                           ["--required-mode", "umi2"])

    def test_strand_odds_ratio_matches_gatk_formula(self):
        # Balanced strands give a small SOR; one-sided alt reads give a large one.
        self.assertLess(mcv.strand_odds_ratio([50, 50, 10, 10]), 0.8)
        self.assertGreater(mcv.strand_odds_ratio([50, 50, 20, 0]), 3.0)


if __name__ == "__main__":
    unittest.main()
