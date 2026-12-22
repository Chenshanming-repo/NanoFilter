"""Run from the NanoFilter root with python3 -B tests/test_step1.py -v."""
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import MultiStepConsistencyAnalysis as primary
import MultiStepConsistencyAnalysisHapDup as bundled


def counts(agree, total=10):
    return [[agree, total - agree], [0, 0]]


class Step1(unittest.TestCase):
    module = primary

    def setUp(self):
        work = tempfile.TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.root = Path(work.name)
        self.vcf = str(self.root / "in.vcf")
        self.write_vcf()

    def write_vcf(self, quality=30, target="AT"):
        with open(self.vcf, "w") as output:
            output.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\n")
            for i, alt in enumerate([target, "C", "G", "C", "G", "AT"], 1):
                q = quality if i == 1 else 30
                output.write(f"chr1\t{i}\t.\tA\t{alt}\t{q}\tPASS\t.\tGT:DP\t0/1:20\n")

    def check(self, pairs, expected, score, stage=1, cutoff=None, snps=False, reason="CONSISTENCY"):
        threshold = [None, .7, .8, .9][stage] if cutoff is None else cutoff
        data = {"chr1": {"chr1:1": {f"chr1:{i}": mat for i, mat in pairs.items()}}}
        fn = getattr(self.module, f"consistency_analysis_step_{stage}")
        more = [] if stage == 1 else [set()]
        removed, log = fn(data, 5 if stage == 1 else 10, 1 if stage == 1 else 5,
                          threshold, self.vcf, *more, filter_snp=snps)
        self.assertEqual(removed, {"chr1:1"} if expected == "FAIL" else set())
        self.assertEqual(log[0][4:6], (expected, reason))
        if score is None:
            self.assertEqual(log[0][2], "-")
        else:
            self.assertAlmostEqual(float(log[0][2]), score)

    def test_one_good_neighbor(self):
        self.check({2: counts(8), 3: counts(5)}, "PASS", .8)

    def test_p1_equality_fails(self):
        self.check({2: counts(7)}, "FAIL", .7)

    def test_p1_below_fails(self):
        self.check({2: counts(6), 3: counts(5)}, "FAIL", .6)

    def test_p1_uses_argument(self):
        self.check({2: counts(7)}, "PASS", .7, cutoff=.65)
        self.check({2: counts(8)}, "FAIL", .8, cutoff=.8)

    def test_indel_neighbor_unweighted(self):
        self.check({2: counts(5), 6: counts(9)}, "PASS", .9)

    def test_coverage_boundary(self):
        self.check({2: counts(4, 4), 3: counts(3, 5)}, "FAIL", .6)

    def test_only_indel(self):
        self.write_vcf(target="C")
        self.check({2: counts(6)}, "PASS", .6, reason="AUTO")
        self.check({2: counts(6)}, "FAIL", .6, snps=True)

    def test_low_support_defers_to_qual(self):
        self.write_vcf(quality=14)
        pairs = {2: counts(4, 4)}
        self.check(pairs, "PASS", None, reason="QUAL")
        self.check(pairs, "FAIL", None, stage=2, reason="QUAL")
        self.write_vcf(quality=15)
        self.check(pairs, "PASS", None, stage=2, reason="QUAL")

    def test_later_rounds_keep_weighted_mean(self):
        pairs = {i: counts(9) for i in range(2, 6)}
        pairs[6] = counts(5)
        score = (4 * .9 + .5 * .5) / 4.5
        self.check(pairs, "PASS", score, stage=2)
        self.check(pairs, "FAIL", score, stage=3)

    def test_fragment_to_final_vcf(self):
        # Ten synthetic fragments yield scores of 8/10 and 5/10 for chr1:1.
        fragment = self.root / "fragment"
        fragment.write_text("".join(f"1 r{i} 1 0{int(i>=8)}{int(i>=5)} III\n" for i in range(10)))
        out = str(self.root / "out.vcf")
        params = [[.7, .8, .9, 15]] if self.module is primary else []
        self.module.filter_main(self.vcf, str(fragment), out, str(self.root), *params, FILTER_SNP=False)
        for suffix in [".step1", ".step2", ""]:
            self.assertIn("chr1\t1\t", Path(out + suffix).read_text())
        log = (self.root / "consistency.info.step1").read_text().splitlines()
        self.assertEqual(log[0].split("\t")[2:6], ["0.8", "2", "PASS", "CONSISTENCY"])


class BundledStep1(Step1):
    module = bundled


if __name__ == "__main__":
    unittest.main()
