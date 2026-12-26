#!/usr/bin/env python3
import os
import random
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import MagicMock, patch

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import mask_consensus_deletions as mcd  # noqa: E402
import parse_metrics  # noqa: E402
import prepare_consensus_vcf as pcv  # noqa: E402


class TestSamtoolsAA(unittest.TestCase):
    @patch("subprocess.run")
    def test_calculate_coverage_synced_flags_and_intervals(self, mock_run):
        mock_view_result = MagicMock()
        mock_view_result.stdout = "12\n"

        mock_depth_result = MagicMock()
        mock_depth_result.stdout = "ref_contig\t1\t0\nref_contig\t2\t50\nref_contig\t3\t0\n"

        mock_run.side_effect = [mock_view_result, mock_depth_result]

        ref_lengths = {"ref_contig": 3}
        bam_path = "mock.bam"

        results, depths = parse_metrics.calculate_coverage(
            bam_path,
            ref_lengths,
            num_bins=5,
            min_cov=10,
            min_consensus_depth=10,
            min_map_qual=20,
            min_base_qual=20,
        )

        args_called = [call[0][0] for call in mock_run.call_args_list]
        self.assertIn(["samtools", "view", "-c", "-F", "2308", "-q", "20", bam_path, "ref_contig"], args_called)
        self.assertIn(
            ["samtools", "depth", "-aa", "-J", "-s", "-Q", "20", "-q", "20", "-G", "0xF04", bam_path],
            args_called,
        )

        self.assertEqual(depths["ref_contig"], [0, 50, 0])
        self.assertEqual(results["ref_contig"]["mean_depth"], 16.67)
        self.assertEqual(results["ref_contig"]["coverage_breadth_min_cov"], 33.33)
        self.assertEqual(results["ref_contig"]["mapped_reads"], 12)
        self.assertEqual(results["ref_contig"]["low_coverage_intervals"], [[1, 1], [3, 3]])

    @patch("subprocess.run")
    def test_calculate_coverage_fails_loudly_on_samtools_error(self, mock_run):
        mock_run.side_effect = subprocess.CalledProcessError(1, "samtools")
        with self.assertRaises(subprocess.CalledProcessError):
            parse_metrics.calculate_coverage("broken.bam", {"ref_contig": 10})

    def test_a1_overlapping_mate_depth_matches_mpileup_no_silent_ref(self):
        """Opus A1 regression: 6 overlapping read pairs at 100% ALT must match mpileup DP=6 via samtools depth -s
        and mask pos 200 as 'N' rather than emitting silent REF."""
        if not (shutil.which("samtools") and shutil.which("bcftools") and shutil.which("bgzip") and shutil.which("tabix")):
            self.skipTest("samtools/bcftools/bgzip/tabix required on PATH")

        rng = random.Random(1)
        ref = "".join(rng.choice("ACGT") for _ in range(500))
        snp = 200  # 1-based
        ref_base = ref[snp - 1]
        alt_base = {"A": "C", "C": "G", "G": "T", "T": "A"}[ref_base]

        with tempfile.TemporaryDirectory() as td:
            ref_fa = os.path.join(td, "ref.fa")
            sam_path = os.path.join(td, "ov.sam")
            bam_path = os.path.join(td, "ov.bam")
            with open(ref_fa, "w") as f:
                f.write(f">chr\n{ref}\n")

            lines = ["@HD\tVN:1.6\tSO:unsorted", "@SQ\tSN:chr\tLN:500"]
            for i in range(6):
                p1, p2 = 101, 151
                s1 = list(ref[p1 - 1 : p1 - 1 + 150])
                s1[snp - p1] = alt_base
                s2 = list(ref[p2 - 1 : p2 - 1 + 150])
                s2[snp - p2] = alt_base
                q = "I" * 150
                lines.append(f"r{i}\t99\tchr\t{p1}\t60\t150M\t=\t{p2}\t200\t{''.join(s1)}\t{q}")
                lines.append(f"r{i}\t147\tchr\t{p2}\t60\t150M\t=\t{p1}\t-200\t{''.join(s2)}\t{q}")
            with open(sam_path, "w") as f:
                f.write("\n".join(lines) + "\n")

            subprocess.run(["samtools", "faidx", ref_fa], check=True)
            subprocess.run(["samtools", "sort", "-o", bam_path, sam_path], check=True, stderr=subprocess.DEVNULL)
            subprocess.run(["samtools", "index", bam_path], check=True)

            # 1. parse_metrics.calculate_coverage with -s must report depth == 6 at pos 200 (matching mpileup DP=6)
            cov, full_depths = parse_metrics.calculate_coverage(
                bam_path, {"chr": 500}, min_cov=10, min_consensus_depth=10, min_map_qual=20, min_base_qual=20
            )
            self.assertEqual(full_depths["chr"][snp - 1], 6)

            # 2. Full VARIANT_CALL + CONSENSUS_GEN flow must mask pos 200 to 'N' (never silent REF!)
            raw_bcf = os.path.join(td, "raw.bcf")
            filt_vcf = os.path.join(td, "filt.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            cons_vcf = os.path.join(td, "cons.vcf")
            amb_bed = os.path.join(td, "amb.bed")
            low_bed = os.path.join(td, "low.bed")
            comb_bed = os.path.join(td, "comb.bed")
            cons_fa = os.path.join(td, "cons.fa")

            cmd = (
                f"bcftools mpileup -Ou -A -f {ref_fa} -X illumina -B -d 100000 -L 100000 -q 20 -Q 20 "
                f"--ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -a FORMAT/AD,FORMAT/DP {bam_path} 2>/dev/null | "
                f"bcftools call -mv --ploidy 2 -Ou 2>/dev/null | "
                f"bcftools norm -m -any -f {ref_fa} -Ob -o {raw_bcf} 2>/dev/null"
            )
            subprocess.run(cmd, shell=True, check=True)
            subprocess.run(
                [
                    "bcftools", "filter",
                    "-i", "QUAL>=20 && FORMAT/DP>=10 && FORMAT/DP>0 && (FORMAT/AD[0:1]/FORMAT/DP)>=0.2",
                    "-Ov", "-o", filt_vcf, raw_bcf,
                ],
                check=True,
            )

            pcv.prepare_vcfs(
                pcv.argparse.Namespace(
                    input=filt_vcf,
                    raw_vcf=raw_bcf,
                    reported_out=rep_vcf,
                    consensus_out=cons_vcf,
                    ambiguity_mask_out=amb_bed,
                    min_freq=0.2,
                    min_consensus_freq=0.5,
                    min_coverage=10,
                    min_variant_qual=20.0,
                    use_iupac=False,
                    min_iupac_freq=0.25,
                    max_iupac_freq=0.75,
                )
            )
            subprocess.run(
                f"samtools depth -aa -J -s -Q 20 -q 20 -G 0xF04 {bam_path} | "
                f"awk -v min_dp=10 '$3 < min_dp {{print $1 \"\\t\" $2-1 \"\\t\" $2}}' > {low_bed}",
                shell=True,
                check=True,
            )
            mcd.subtract_deletions_from_bed(low_bed, cons_vcf, low_bed)
            subprocess.run(f"cat {low_bed} {amb_bed} | sort -k1,1 -k2,2n > {comb_bed}", shell=True, check=True)
            subprocess.run(f"bgzip -c {cons_vcf} > {cons_vcf}.gz && tabix -p vcf {cons_vcf}.gz", shell=True, check=True)
            subprocess.run(
                f"bcftools consensus -H A -f {ref_fa} -m {comb_bed} {cons_vcf}.gz 2>/dev/null > {cons_fa}",
                shell=True,
                check=True,
            )
            with open(cons_fa) as f:
                cons_seq = "".join(l.strip() for l in f if not l.startswith(">"))
            self.assertEqual(cons_seq[snp - 1], "N", f"Expected 'N' at overlapping-mate DP=6 site, got {cons_seq[snp - 1]} (REF={ref_base})")


if __name__ == "__main__":
    unittest.main()
