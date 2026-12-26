#!/usr/bin/env python3
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

sys.path.append(os.path.dirname(os.path.abspath(__file__)))
import mask_consensus_deletions as mcd  # noqa: E402
import parse_metrics  # noqa: E402
import prepare_consensus_vcf as pcv  # noqa: E402


SAMPLE_VCF = """##fileformat=VCFv4.2
##contig=<ID=NC_045512.2,length=29870>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="HQ Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSample03
NC_045512.2\t5673\t.\tC\tCT\t205.3\tPASS\tINDEL;DP=380\tGT:DP:AD\t0/1:371:254,117
NC_045512.2\t11287\t.\tGTCTGGTTTT\tG\t228.4\tPASS\tINDEL;DP=1260\tGT:DP:AD\t1/1:1250:52,1198
NC_045512.2\t11750\t.\tC\tT\t221.4\tPASS\tDP=1050\tGT:DP:AD\t0/1:1035:746,289
NC_045512.2\t14408\t.\tC\tT\t228.4\tPASS\tDP=900\tGT:DP:AD\t1/1:890:10,880
NC_045512.2\t20000\t.\tA\tG\t150.0\tPASS\tDP=200\tGT:DP:AD\t0/1:180:162,18
NC_045512.2\t25000\t.\tG\tA\t90.0\tPASS\tDP=80\tGT:DP:AD\t0/1:80:48,32
NC_045512.2\t25000\t.\tG\tC\t95.0\tPASS\tDP=80\tGT:DP:AD\t0/1:80:40,40
"""


def read_records(vcf_path):
    rows = []
    with open(vcf_path) as f:
        for l in f:
            if not l.startswith("#") and l.strip():
                rows.append(l.strip().split("\t"))
    return rows


class TestPrepareConsensusVCF(unittest.TestCase):
    def test_haploid_excludes_subclonal_indel_and_snp(self):
        with tempfile.TemporaryDirectory() as td:
            in_vcf = os.path.join(td, "in.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            con_vcf = os.path.join(td, "con.vcf")
            with open(in_vcf, "w") as f:
                f.write(SAMPLE_VCF)

            args = pcv.argparse.Namespace(
                input=in_vcf,
                reported_out=rep_vcf,
                consensus_out=con_vcf,
                min_freq=0.20,
                min_consensus_freq=0.50,
                min_coverage=10,
                min_variant_qual=20.0,
                use_iupac=False,
                min_iupac_freq=0.25,
                max_iupac_freq=0.75,
            )
            pcv.prepare_vcfs(args)

            rep = read_records(rep_vcf)
            con = read_records(con_vcf)

            # pos 20000 has AF=18/180=0.10 < 0.20 -> excluded from both
            rep_positions = [(int(r[1]), r[4]) for r in rep]
            self.assertIn((5673, "CT"), rep_positions)
            self.assertIn((11750, "T"), rep_positions)
            self.assertNotIn((20000, "G"), rep_positions)

            # Consensus must NOT contain pos 5673 (AF=0.315) or pos 11750 (AF=0.279)
            con_positions = [(int(r[1]), r[4], r[9].split(":")[0]) for r in con]
            self.assertEqual(
                con_positions,
                [
                    (11287, "G", "1"),
                    (14408, "T", "1"),
                    (25000, "C", "1"),  # conflict resolved to highest VAF (0.50 vs 0.40)
                ],
            )

    def test_iupac_mode_gates_snps_vs_indels(self):
        with tempfile.TemporaryDirectory() as td:
            in_vcf = os.path.join(td, "in.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            con_vcf = os.path.join(td, "con.vcf")
            with open(in_vcf, "w") as f:
                f.write(SAMPLE_VCF)

            args = pcv.argparse.Namespace(
                input=in_vcf,
                reported_out=rep_vcf,
                consensus_out=con_vcf,
                min_freq=0.20,
                min_consensus_freq=0.50,
                min_coverage=10,
                min_variant_qual=20.0,
                use_iupac=True,
                min_iupac_freq=0.25,
                max_iupac_freq=0.75,
            )
            pcv.prepare_vcfs(args)

            con = read_records(con_vcf)
            con_map = {int(r[1]): (r[4], r[9].split(":")[0]) for r in con}

            # Subclonal indel 5673 (AF=0.315) STILL excluded in IUPAC mode!
            self.assertNotIn(5673, con_map)
            # Major deletion 11287 (AF=0.958) -> GT=1/1
            self.assertEqual(con_map[11287], ("G", "1/1"))
            # Mixed SNP 11750 (AF=0.279 in [0.25, 0.75)) -> GT=0/1 (IUPAC Y)
            self.assertEqual(con_map[11750], ("T", "0/1"))
            # Fixed SNP 14408 (AF=0.989 >= 0.75) -> GT=1/1 (NOT 0/1)
            self.assertEqual(con_map[14408], ("T", "1/1"))
            # Conflict at 25000 with two 0/1 SNPs (0.50 + 0.40, ref_ad=40/80=0.50 >= 0.25) -> best single 0/1
            self.assertEqual(con_map[25000], ("C", "0/1"))

    def test_split_allele_ambiguity_mask_prevents_reference_bias(self):
        """High-depth unresolved sites (REF < min_consensus_freq & no ALT >= min_consensus_freq) go into ambiguity_mask.bed."""
        split_vcf = """##fileformat=VCFv4.2
##contig=<ID=NC_045512.2,length=29870>
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="HQ Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleMix
NC_045512.2\t100\t.\tA\tG\t200\tPASS\tDP=100\tGT:DP:AD\t0/1:100:70,30
NC_045512.2\t200\t.\tC\tT\t200\tPASS\tDP=100\tGT:DP:AD\t0/1:100:35,65
NC_045512.2\t300\t.\tG\tA\t200\tPASS\tDP=100\tGT:DP:AD\t0/1:100:10,45
NC_045512.2\t300\t.\tG\tT\t200\tPASS\tDP=100\tGT:DP:AD\t0/1:100:10,45
"""
        with tempfile.TemporaryDirectory() as td:
            in_vcf = os.path.join(td, "in.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            con_vcf = os.path.join(td, "con.vcf")
            ambig_bed = os.path.join(td, "ambig.bed")
            li_out = os.path.join(td, "li.json")
            with open(in_vcf, "w") as f:
                f.write(split_vcf)

            # Case A: min_consensus_freq = 0.75 -> pos 200 (35% REF / 65% ALT) AND pos 300 (10/45/45) masked; pos 100 (70% REF < 0.75) also masked!
            args = pcv.argparse.Namespace(
                input=in_vcf,
                reported_out=rep_vcf,
                consensus_out=con_vcf,
                ambiguity_mask_out=ambig_bed,
                large_indels_json_out=li_out,
                min_freq=0.20,
                min_consensus_freq=0.75,
                min_coverage=10,
                min_variant_qual=20.0,
                use_iupac=False,
                min_iupac_freq=0.25,
                max_iupac_freq=0.75,
            )
            pcv.prepare_vcfs(args)
            with open(ambig_bed) as f:
                bed_lines = [l.strip() for l in f if l.strip()]
            self.assertEqual(
                bed_lines,
                [
                    "NC_045512.2\t99\t100",
                    "NC_045512.2\t199\t200",
                    "NC_045512.2\t299\t300",
                ],
            )

            # Case B: min_consensus_freq = 0.50 -> pos 100 (70% REF >= 0.50) NOT masked, pos 200 (65% ALT promoted) NOT masked,
            # pos 300 (10% REF / 45% A / 45% T) IS masked!
            args.min_consensus_freq = 0.50
            pcv.prepare_vcfs(args)
            with open(ambig_bed) as f:
                bed_lines_b = [l.strip() for l in f if l.strip()]
            self.assertEqual(bed_lines_b, ["NC_045512.2\t299\t300"])
            con_b = read_records(con_vcf)
            self.assertEqual([int(r[1]) for r in con_b], [200])

    def test_b1_equal_support_tie_order_independent_haploid_and_iupac(self):
        """Astra B1 + Opus IUPAC distance regression:
        - Haploid 50/50 equal-support tie masks to N order-independently, emits CONSENSUS on NEITHER allele,
          and excludes the site from compared_sites (0 false diffs vs a sample fixed for C).
        - IUPAC mode merges 50/50 SNP tie into GT=1/2 (C,G -> S) order-independently, flags IUPAC_MIXED,
          and excludes mixed (0/1 and 1/2) positions from pairwise compared_sites.
        """
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHR1,length=200>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleTie\n"
        )
        rec_c = "CHR1\t50\t.\tA\tC\t200.0\tPASS\tDP=100\tGT:DP:AD\t0/1:100:0,50\n"
        rec_g = "CHR1\t50\t.\tA\tG\t200.0\tPASS\tDP=100\tGT:DP:AD\t0/1:100:0,50\n"
        rec_mixed_01 = "CHR1\t80\t.\tC\tT\t200.0\tPASS\tDP=100\tGT:DP:AD\t0/1:100:70,30\n"
        ref_seq = "A" * 79 + "C" + "A" * 120  # len 200; pos 50='A', pos 80='C'
        ref_info = [{"name": "CHR1", "length": 200, "sequence": ref_seq}]

        def _run_case(records_str, use_iupac):
            with tempfile.TemporaryDirectory() as td:
                in_vcf = os.path.join(td, "in.vcf")
                rep_vcf = os.path.join(td, "rep.vcf")
                con_vcf = os.path.join(td, "con.vcf")
                amb_bed = os.path.join(td, "amb.bed")
                li_out = os.path.join(td, "li.json")
                with open(in_vcf, "w") as f:
                    f.write(header + records_str)

                args = pcv.argparse.Namespace(
                    input=in_vcf,
                    reported_out=rep_vcf,
                    consensus_out=con_vcf,
                    ambiguity_mask_out=amb_bed,
                    large_indels_json_out=li_out,
                    min_freq=0.20,
                    min_consensus_freq=0.50,
                    min_coverage=10,
                    min_variant_qual=20.0,
                    use_iupac=use_iupac,
                    min_iupac_freq=0.25,
                    max_iupac_freq=0.75,
                )
                pcv.prepare_vcfs(args)

                rep = read_records(rep_vcf)
                con = read_records(con_vcf)
                with open(amb_bed) as f:
                    bed = [l.strip() for l in f if l.strip()]
                with open(li_out) as f:
                    li_json = json.load(f)

                parsed_vars = parse_metrics.parse_vcf(rep_vcf, {}, ref_seqs={"CHR1": ref_seq}, min_freq=0.20)
                s_tie = {
                    "sample_id": "SampleTie",
                    "full_depths": {"CHR1": [100] * 200},
                    "variants": parsed_vars,
                    "ambiguous_mask_intervals": li_json["ambiguous_mask_intervals"],
                }
                s_fixed_c = {
                    "sample_id": "SampleC",
                    "full_depths": {"CHR1": [100] * 200},
                    "variants": [
                        {"reference": "CHR1", "position": 50, "ref": "A", "alt": "C", "frequency": 1.0, "is_consensus": True}
                    ],
                    "ambiguous_mask_intervals": [],
                }
                dist_m, _, _, snp_m, sites_m = parse_metrics.calculate_distance_matrices(
                    {"SampleTie": s_tie, "SampleC": s_fixed_c}, ref_info, min_cov=10
                )

                cons_base_50 = None
                cons_base_80 = None
                if shutil.which("bcftools") and shutil.which("bgzip") and shutil.which("tabix"):
                    ref_fa = os.path.join(td, "ref.fa")
                    with open(ref_fa, "w") as f:
                        f.write(f">CHR1\n{ref_seq}\n")
                    subprocess.run(f"bgzip -c {con_vcf} > {con_vcf}.gz && tabix -p vcf {con_vcf}.gz", shell=True, check=True)
                    hap_flag = "-H I" if use_iupac else "-H A"
                    out_fa = os.path.join(td, "cons.fa")
                    subprocess.run(
                        f"bcftools consensus {hap_flag} -f {ref_fa} -m {amb_bed} {con_vcf}.gz 2>/dev/null > {out_fa}",
                        shell=True,
                        check=True,
                    )
                    with open(out_fa) as fh:
                        seq = "".join(l.strip() for l in fh if not l.startswith(">"))
                    cons_base_50 = seq[49]
                    cons_base_80 = seq[79]

                return {
                    "rep": rep,
                    "con": con,
                    "bed": bed,
                    "parsed_vars": parsed_vars,
                    "snp_diff": snp_m["CHR1"][0][1],
                    "compared_sites": sites_m["CHR1"][0][1],
                    "cons_base_50": cons_base_50,
                    "cons_base_80": cons_base_80,
                }

        # 1. Haploid mode: forward vs reversed order must produce identical results
        hap_fwd = _run_case(rec_c + rec_g, use_iupac=False)
        hap_rev = _run_case(rec_g + rec_c, use_iupac=False)
        self.assertEqual(hap_fwd["con"], [])
        self.assertEqual(hap_rev["con"], [])
        self.assertEqual(hap_fwd["bed"], ["CHR1\t49\t50"])
        self.assertEqual(hap_rev["bed"], ["CHR1\t49\t50"])
        for res in (hap_fwd, hap_rev):
            for r in res["rep"]:
                self.assertNotIn("CONSENSUS", r[7].split(";"))
                self.assertIn("SUBCLONAL", r[7].split(";"))
            self.assertTrue(all(not v["is_consensus"] for v in res["parsed_vars"]))
            self.assertEqual(res["snp_diff"], 0)
            self.assertEqual(res["compared_sites"], 199)
            if res["cons_base_50"] is not None:
                self.assertEqual(res["cons_base_50"], "N")

        # 2. IUPAC mode: 50/50 tie merges deterministically into C,G (1/2 -> S) & 30% 0/1 SNP -> Y; BOTH excluded from compared_sites!
        iup_fwd = _run_case(rec_c + rec_g + rec_mixed_01, use_iupac=True)
        iup_rev = _run_case(rec_g + rec_c + rec_mixed_01, use_iupac=True)
        self.assertEqual(iup_fwd["con"], iup_rev["con"])
        self.assertEqual(iup_fwd["rep"], iup_rev["rep"])
        con_50 = [r for r in iup_fwd["con"] if int(r[1]) == 50][0]
        self.assertEqual(con_50[4], "C,G")
        self.assertEqual(con_50[9].split(":")[0], "1/2")
        for res in (iup_fwd, iup_rev):
            self.assertEqual(res["bed"], [])
            for v in res["parsed_vars"]:
                self.assertTrue(v["is_consensus"])
                self.assertTrue(v.get("iupac_mixed"))
            # Both pos 50 (1/2 S) and pos 80 (0/1 Y) MUST be excluded from unambiguous compared_sites -> 198 sites, 0 diffs!
            self.assertEqual(res["compared_sites"], 198)
            self.assertEqual(res["snp_diff"], 0)
            if res["cons_base_50"] is not None:
                self.assertEqual(res["cons_base_50"], "S")
                self.assertEqual(res["cons_base_80"], "Y")

    def test_b2_post_resolution_deletion_suppression_crossed_nested_adjacent_anchor(self):
        """Astra B2 regression: only surviving consensus deletions suppress interior variants;
        crossed/nested/adjacent-colliding equal-support conflicts remain visible & N-masked;
        order-independent under reversed input; boundary SNPs handled at inclusive [del_start, del_end]."""
        ref_seq = "A" * 200
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHR1,length=200>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleDel\n"
        )

        def _make_del(pos, del_len, ref_ad, alt_ad, qual=200.0):
            dp = ref_ad + alt_ad
            return f"CHR1\t{pos}\t.\t{'A' * (del_len + 1)}\tA\t{qual:.1f}\tPASS\tINDEL;DP={dp}\tGT:DP:AD\t1/1:{dp}:{ref_ad},{alt_ad}\n"

        def _make_snp(pos, alt, ref_ad, alt_ad, qual=200.0):
            dp = ref_ad + alt_ad
            return f"CHR1\t{pos}\t.\tA\t{alt}\t{qual:.1f}\tPASS\tDP={dp}\tGT:DP:AD\t1/1:{dp}:{ref_ad},{alt_ad}\n"

        def _run(body):
            with tempfile.TemporaryDirectory() as td:
                in_vcf = os.path.join(td, "in.vcf")
                rep_vcf = os.path.join(td, "rep.vcf")
                con_vcf = os.path.join(td, "con.vcf")
                amb_bed = os.path.join(td, "amb.bed")
                li_out = os.path.join(td, "li.json")
                with open(in_vcf, "w") as f:
                    f.write(header + body)
                pcv.prepare_vcfs(
                    pcv.argparse.Namespace(
                        input=in_vcf,
                        reported_out=rep_vcf,
                        consensus_out=con_vcf,
                        ambiguity_mask_out=amb_bed,
                        large_indels_json_out=li_out,
                        min_freq=0.20,
                        min_consensus_freq=0.50,
                        min_coverage=10,
                        min_variant_qual=20.0,
                        use_iupac=False,
                        min_iupac_freq=0.25,
                        max_iupac_freq=0.75,
                        min_large_indel_len=35,
                        max_large_indel_len=500,
                        min_large_indel_consensus_freq=0.60,
                        min_large_indel_reads=10,
                    )
                )
                with open(amb_bed) as f:
                    bed = [l.strip() for l in f if l.strip()]
                with open(li_out) as f:
                    li = json.load(f)
                return read_records(rep_vcf), read_records(con_vcf), bed, li

        # Case 1: Crossed equal-AF deletions DEL 11-50 (pos 10, len 40) & DEL 31-110 (pos 30, len 80), both AF 0.70
        d1 = _make_del(10, 40, 30, 70)
        d2 = _make_del(30, 80, 30, 70)
        rep_f, con_f, bed_f, li_f = _run(d1 + d2)
        rep_r, con_r, bed_r, li_r = _run(d2 + d1)
        self.assertEqual((rep_f, con_f, bed_f), (rep_r, con_r, bed_r))
        self.assertEqual(con_f, [])
        self.assertEqual(li_f["consensus_large_indels"], [])
        self.assertEqual(len(rep_f), 2)
        for r in rep_f:
            self.assertEqual(r[6], "PASS")  # NOT INTERIOR_TO_CONSENSUS_DEL!
            self.assertIn("SUBCLONAL", r[7].split(";"))
            self.assertIn("AMBIGUOUS_OVERLAPPING_DEL", r[7].split(";"))
        # Conflicted deleted span [11..110] -> 0-based [10, 110) masked as N!
        self.assertEqual(bed_f, ["CHR1\t10\t110"])

        # Case 2: Anchor SNP at 10 (AF 0.80) beats DEL 11-50 (pos 10, AF 0.60) -> interior SNP at 12 (AF 0.90) MUST survive!
        d_anchor = _make_del(10, 40, 40, 60)
        snp_10 = _make_snp(10, "G", 20, 80)
        snp_12 = _make_snp(12, "C", 10, 90)
        rep_2f, con_2f, bed_2f, li_2f = _run(d_anchor + snp_10 + snp_12)
        rep_2r, con_2r, bed_2r, li_2r = _run(snp_12 + snp_10 + d_anchor)
        self.assertEqual((rep_2f, con_2f, bed_2f), (rep_2r, con_2r, bed_2r))
        self.assertEqual([(int(r[1]), r[4]) for r in con_2f], [(10, "G"), (12, "C")])
        self.assertEqual(li_2f["consensus_large_indels"], [])
        snp12_rep = [r for r in rep_2f if int(r[1]) == 12][0]
        self.assertEqual(snp12_rep[6], "PASS")
        self.assertIn("CONSENSUS", snp12_rep[7].split(";"))
        del_rep = [r for r in rep_2f if len(r[3]) > 1][0]
        self.assertIn("SUBCLONAL", del_rep[7].split(";"))

        # Case 3: Nested equal-AF deletions DEL 11-100 & DEL 31-50 (both AF 0.70, reversed order identical)
        dn1 = _make_del(10, 90, 30, 70)
        dn2 = _make_del(30, 20, 30, 70)
        rep_nf, con_nf, bed_nf, _ = _run(dn1 + dn2)
        rep_nr, con_nr, bed_nr, _ = _run(dn2 + dn1)
        self.assertEqual((rep_nf, con_nf, bed_nf), (rep_nr, con_nr, bed_nr))
        self.assertEqual(con_nf, [])
        self.assertEqual(bed_nf, ["CHR1\t10\t100"])

        # Case 4: Adjacent disjoint deletions (DEL 11-50 at pos 10 + DEL 52-91 at pos 51) BOTH survive;
        #         Adjacent anchor-colliding (DEL 11-50 at pos 10 + DEL 51-90 at pos 50, equal AF) conflict & mask!
        da1 = _make_del(10, 40, 10, 90)
        da2_disjoint = _make_del(51, 40, 10, 90)
        _, con_adj_ok, bed_adj_ok, _ = _run(da1 + da2_disjoint)
        self.assertEqual([int(r[1]) for r in con_adj_ok], [10, 51])
        self.assertEqual(bed_adj_ok, [])

        da2_collide = _make_del(50, 40, 10, 90)
        rep_ac, con_ac, bed_ac, _ = _run(da1 + da2_collide)
        self.assertEqual(con_ac, [])
        self.assertEqual(bed_ac, ["CHR1\t10\t90"])

        # Case 5: Undisputed consensus deletion DEL 11-50 (AF 0.95) suppresses SNPs at inclusive boundaries 11 & 50,
        #         while preserving SNP at 51 (del_end + 1)
        d_clean = _make_del(10, 40, 5, 95)
        s_11 = _make_snp(11, "C", 5, 95)
        s_50 = _make_snp(50, "G", 5, 95)
        s_51 = _make_snp(51, "T", 5, 95)
        rep_b, con_b, bed_b, li_b = _run(d_clean + s_11 + s_50 + s_51)
        self.assertEqual([(int(r[1]), len(r[3]) - len(r[4])) for r in con_b], [(10, 40), (51, 0)])
        self.assertEqual(bed_b, [])
        self.assertEqual(len(li_b["consensus_large_indels"]), 1)
        rep_by_pos = {int(r[1]): r for r in rep_b}
        self.assertEqual(rep_by_pos[11][6], "INTERIOR_TO_CONSENSUS_DEL")
        self.assertEqual(rep_by_pos[50][6], "INTERIOR_TO_CONSENSUS_DEL")
        self.assertEqual(rep_by_pos[51][6], "PASS")
        self.assertIn("CONSENSUS", rep_by_pos[51][7].split(";"))

    def test_b3_ont_prefilter_raw_vcf_split_allele_ambiguity_mask(self):
        """Astra B3 + Opus A1 defense-in-depth regression:
        With actual ONT defaults (min_coverage=50, min_freq=0.50, min_consensus_freq=0.50), a high-depth
        split-allele site (20% REF / 45% ALT1 / 35% ALT2) filtered out of input VCF MUST still be N-masked
        via --raw-vcf while keeping the public reported VCF strictly at min_freq=0.50."""
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=ONT_CHR,length=100>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tOntSample\n"
        )
        # Filtered VCF has nothing at pos 40 (below 0.50) or pos 60 (DP=6 < 50), only a clean clonal SNP at pos 20
        filt_body = "ONT_CHR\t20\t.\tA\tG\t220.0\tPASS\tDP=100\tGT:DP:AD\t1/1:100:2,98\n"
        raw_body = (
            filt_body
            + "ONT_CHR\t40\t.\tA\tC\t195.0\t.\tDP=100\tGT:DP:AD\t0/1:100:20,45\n"
            + "ONT_CHR\t40\t.\tA\tG\t195.0\t.\tDP=100\tGT:DP:AD\t0/1:100:20,35\n"
            + "ONT_CHR\t60\t.\tA\tT\t220.0\t.\tDP=6\tGT:DP:AD\t1/1:6:0,6\n"
            + "ONT_CHR\t70\t.\tA\tC\t150.0\t.\tDP=100\tGT:DP:AD\t0/1:100:65,35\n"  # REF=65% >= 50% -> NOT masked
        )
        ref_seq = "A" * 100
        ref_info = [{"name": "ONT_CHR", "length": 100, "sequence": ref_seq}]

        with tempfile.TemporaryDirectory() as td:
            filt_vcf = os.path.join(td, "filt.vcf")
            raw_vcf = os.path.join(td, "raw.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            con_vcf = os.path.join(td, "con.vcf")
            amb_bed = os.path.join(td, "amb.bed")
            li_out = os.path.join(td, "li.json")
            with open(filt_vcf, "w") as f:
                f.write(header + filt_body)
            with open(raw_vcf, "w") as f:
                f.write(header + raw_body)

            pcv.prepare_vcfs(
                pcv.argparse.Namespace(
                    input=filt_vcf,
                    raw_vcf=raw_vcf,
                    reported_out=rep_vcf,
                    consensus_out=con_vcf,
                    ambiguity_mask_out=amb_bed,
                    large_indels_json_out=li_out,
                    min_freq=0.50,
                    min_consensus_freq=0.50,
                    min_coverage=50,
                    min_variant_qual=20.0,
                    use_iupac=False,
                    min_iupac_freq=0.25,
                    max_iupac_freq=0.75,
                )
            )

            # Public reported VCF stays strictly at min_freq=0.50 (only pos 20)
            rep = read_records(rep_vcf)
            self.assertEqual([int(r[1]) for r in rep], [20])
            con = read_records(con_vcf)
            self.assertEqual([int(r[1]) for r in con], [20])

            # Ambiguity BED masks pos 40 (well-covered split allele) AND pos 60 (DP-filtered 100% ALT), NOT pos 70 (65% REF)
            with open(amb_bed) as f:
                bed = [l.strip() for l in f if l.strip()]
            self.assertEqual(bed, ["ONT_CHR\t39\t40", "ONT_CHR\t59\t60"])

            # Cross-check with parse_metrics: depth at pos 40 is 100 (>=50) while depth at pos 60 is 6 (<50)
            with open(li_out) as f:
                li = json.load(f)
            depths = [100] * 100
            depths[59] = 6  # pos 60 is a real low-coverage position
            s_ont = {
                "sample_id": "OntSample",
                "full_depths": {"ONT_CHR": depths},
                "coverage": {
                    "ONT_CHR": {
                        "mean_depth": 99.06,
                        "coverage_breadth_10x": 99.0,
                        "coverage_breadth_30x": 99.0,
                        "coverage_breadth_min_cov": 99.0,
                        "mapped_reads": 500,
                        "coverage_profile": [],
                        "low_coverage_intervals": [[60, 60]],
                    }
                },
                "consensus": {"ONT_CHR": {"length": 100, "gc_content": 1.0, "n_content": 2.0, "sequence": "A" * 19 + "G" + "A" * 19 + "N" + "A" * 19 + "N" + "A" * 40}},
                "variants": parse_metrics.parse_vcf(rep_vcf, {}, ref_seqs={"ONT_CHR": ref_seq}, min_freq=0.50),
                "ambiguous_mask_intervals": li["ambiguous_mask_intervals"],
            }
            s_ref = {
                "sample_id": "RefSample",
                "full_depths": {"ONT_CHR": [100] * 100},
                "variants": [],
                "ambiguous_mask_intervals": [],
            }
            qc_t = {"pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0, "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0}
            parse_metrics.annotate_callable_targets_and_qc(s_ont, ref_info, [], [], 50, 50, qc_t)
            # Only high-depth pos 40 counts as ambiguous_n_count (pos 60 is low-depth dropout)
            self.assertEqual(s_ont["consensus"]["ONT_CHR"]["ambiguous_n_count"], 1)
            self.assertEqual(s_ont["ambiguous_mask_intervals"], [{"reference": "ONT_CHR", "start": 40, "end": 40}])
            self.assertEqual(s_ont["coverage"]["ONT_CHR"]["low_coverage_intervals"], [[60, 60]])
            _, _, _, snp_m, sites_m = parse_metrics.calculate_distance_matrices({"OntSample": s_ont, "RefSample": s_ref}, ref_info, min_cov=50)
            # 100 sites - 1 low-cov (pos 60) - 1 ambiguous (pos 40) = 98 compared sites, 1 SNP diff (pos 20)
            self.assertEqual(sites_m["ONT_CHR"][0][1], 98)
            self.assertEqual(snp_m["ONT_CHR"][0][1], 1)

            if shutil.which("bcftools") and shutil.which("bgzip") and shutil.which("tabix"):
                ref_fa = os.path.join(td, "ref.fa")
                with open(ref_fa, "w") as f:
                    f.write(f">ONT_CHR\n{ref_seq}\n")
                subprocess.run(f"bgzip -c {con_vcf} > {con_vcf}.gz && tabix -p vcf {con_vcf}.gz", shell=True, check=True)
                out_fa = os.path.join(td, "cons.fa")
                subprocess.run(
                    f"bcftools consensus -H A -f {ref_fa} -m {amb_bed} {con_vcf}.gz 2>/dev/null > {out_fa}",
                    shell=True,
                    check=True,
                )
                with open(out_fa) as fh:
                    seq = "".join(l.strip() for l in fh if not l.startswith(">"))
                self.assertEqual(seq[19], "G")
                self.assertEqual(seq[39], "N")  # split allele masked!
                self.assertEqual(seq[59], "N")  # DP-filtered majority ALT masked!
                self.assertEqual(seq[69], "A")  # 65% REF preserved!

    def test_b4_consensus_indel_ceiling_when_discovery_disabled(self):
        """Astra B4 regression: 499/500/501/8000/8001 bp deletions & 499/500/501 bp insertions
        enforce --max-large-indel-len=500 regardless of whether large-indel discovery is enabled or disabled."""
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHR1,length=30000>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleCeil\n"
        )
        rows = [
            # Deletions at 499, 500, 501, 8000, 8001 bp (AF=0.90, DP=100)
            f"CHR1\t100\t.\t{'A' * 500}\tA\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",     # 499 bp -> CONSENSUS
            f"CHR1\t1000\t.\t{'A' * 501}\tA\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",    # 500 bp -> CONSENSUS
            f"CHR1\t2000\t.\t{'A' * 502}\tA\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",    # 501 bp -> DI_JUNCTION
            f"CHR1\t4000\t.\t{'A' * 8001}\tA\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",   # 8000 bp -> DI_JUNCTION
            f"CHR1\t15000\t.\t{'A' * 8002}\tA\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",  # 8001 bp -> dropped
            # Insertions at 499, 500, 501 bp (AF=0.90, DP=100)
            f"CHR1\t25000\t.\tA\t{'A' + 'C' * 499}\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",  # 499 bp -> CONSENSUS
            f"CHR1\t26000\t.\tA\t{'A' + 'C' * 500}\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",  # 500 bp -> CONSENSUS
            f"CHR1\t27000\t.\tA\t{'A' + 'C' * 501}\t220.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:10,90\n",  # 501 bp -> SUBCLONAL only
        ]

        # Test both Illumina (min_freq=0.20, min_cov=10) and ONT (min_freq=0.50, min_cov=50) with discovery OFF and ON
        for platform_min_freq, platform_min_cov in ((0.20, 10), (0.50, 50)):
            for discovery_enabled in (False, True):
                with tempfile.TemporaryDirectory() as td:
                    in_vcf = os.path.join(td, "in.vcf")
                    rep_vcf = os.path.join(td, "rep.vcf")
                    con_vcf = os.path.join(td, "con.vcf")
                    amb_bed = os.path.join(td, "amb.bed")
                    li_in_json = os.path.join(td, "li_in.json")
                    li_out_json = os.path.join(td, "li_out.json")
                    li_in_vcf = os.path.join(td, "li_in.vcf") if discovery_enabled else None

                    with open(in_vcf, "w") as f:
                        f.write(header + "".join(rows))
                    with open(li_in_json, "w") as f:
                        json.dump({
                            "sample_id": "SampleCeil",
                            "consensus_large_indels": [],
                            "di_junctions": [],
                            "ambiguous_indel_regions": [],
                            "orphan_clip_warnings": [],
                            "tandem_duplications": [],
                        }, f)
                    if li_in_vcf:
                        with open(li_in_vcf, "w") as f:
                            f.write(header)

                    pcv.prepare_vcfs(
                        pcv.argparse.Namespace(
                            input=in_vcf,
                            reported_out=rep_vcf,
                            consensus_out=con_vcf,
                            ambiguity_mask_out=amb_bed,
                            large_indels_vcf=li_in_vcf,
                            large_indels_json=li_in_json,
                            large_indels_json_out=li_out_json,
                            min_freq=platform_min_freq,
                            min_consensus_freq=0.50,
                            min_coverage=platform_min_cov,
                            min_variant_qual=20.0,
                            use_iupac=False,
                            min_iupac_freq=0.25,
                            max_iupac_freq=0.75,
                            min_large_indel_len=35,
                            min_large_ins_len=15,
                            max_large_indel_len=500,
                            max_di_junction_len=8000,
                            min_large_indel_consensus_freq=0.60,
                            min_large_indel_reads=10,
                        )
                    )
                    con = {int(r[1]): r for r in read_records(con_vcf)}
                    rep = {int(r[1]): r for r in read_records(rep_vcf)}
                    with open(li_out_json) as f:
                        summary = json.load(f)

                    # Consensus MUST contain ONLY 499 & 500 bp DEL (100, 1000) and 499 & 500 bp INS (25000, 26000)
                    self.assertEqual(sorted(con.keys()), [100, 1000, 25000, 26000])
                    # 501 & 8000 bp DEL logged as DI_JUNCTION in reported VCF & di_junctions summary; 8001 dropped
                    self.assertEqual(rep[2000][6], "DI_JUNCTION")
                    self.assertEqual(rep[4000][6], "DI_JUNCTION")
                    self.assertNotIn(15000, rep)
                    self.assertEqual(sorted(d["length"] for d in summary["di_junctions"]), [501, 8000])
                    # 501 bp INS reported PASS/SUBCLONAL (not in consensus, not N-masked)
                    self.assertEqual(rep[27000][6], "PASS")
                    self.assertIn("SUBCLONAL", rep[27000][7].split(";"))
                    self.assertNotIn("CONSENSUS", rep[27000][7].split(";"))

    def test_r3_reconcile_consensus_against_final_ambiguity_mask(self):
        """R3 regression: Two conflicting deletions generating ambiguity interval [10, 110) alongside an
        eligible SNP at pos 42 must strip pos 42 from consensus.vcf, remove CONSENSUS (tagging SUBCLONAL
        & AMBIGUOUS_MASKED) in reported.vcf, mask pos 42 to 'N' in bcftools consensus FASTA, and exclude
        pos 42 from compared_sites while preserving an unmasked SNP at pos 150."""
        ref_seq = "A" * 200
        ref_info = [{"name": "CHR1", "length": 200, "sequence": ref_seq}]
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHR1,length=200>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleR3\n"
        )
        d1 = f"CHR1\t10\t.\t{'A' * 41}\tA\t200.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:30,70\n"
        d2 = f"CHR1\t30\t.\t{'A' * 81}\tA\t200.0\tPASS\tINDEL;DP=100\tGT:DP:AD\t1/1:100:30,70\n"
        snp42 = "CHR1\t42\t.\tA\tG\t220.0\tPASS\tDP=100\tGT:DP:AD\t1/1:100:10,90\n"
        snp150 = "CHR1\t150\t.\tA\tT\t220.0\tPASS\tDP=100\tGT:DP:AD\t1/1:100:5,95\n"

        for label, body in (("forward", d1 + d2 + snp42 + snp150), ("reversed", snp150 + snp42 + d2 + d1)):
            with tempfile.TemporaryDirectory() as td:
                in_vcf = os.path.join(td, "in.vcf")
                rep_vcf = os.path.join(td, "rep.vcf")
                con_vcf = os.path.join(td, "con.vcf")
                amb_bed = os.path.join(td, "amb.bed")
                li_out = os.path.join(td, "li.json")
                with open(in_vcf, "w") as f:
                    f.write(header + body)

                pcv.prepare_vcfs(
                    pcv.argparse.Namespace(
                        input=in_vcf,
                        reported_out=rep_vcf,
                        consensus_out=con_vcf,
                        ambiguity_mask_out=amb_bed,
                        large_indels_json_out=li_out,
                        min_freq=0.20,
                        min_consensus_freq=0.50,
                        min_coverage=10,
                        min_variant_qual=20.0,
                        use_iupac=False,
                        min_iupac_freq=0.25,
                        max_iupac_freq=0.75,
                        min_large_indel_len=35,
                        max_large_indel_len=500,
                        min_large_indel_consensus_freq=0.60,
                        min_large_indel_reads=10,
                    )
                )

                with open(amb_bed) as f:
                    bed_lines = [l.strip() for l in f if l.strip()]
                self.assertEqual(bed_lines, ["CHR1\t10\t110"], f"[{label}] unexpected ambiguity BED")

                con = read_records(con_vcf)
                self.assertEqual([(int(r[1]), r[4]) for r in con], [(150, "T")], f"[{label}] pos 42 leaked into consensus.vcf")

                rep = {int(r[1]): r for r in read_records(rep_vcf)}
                self.assertEqual(rep[42][6], "PASS")
                self.assertNotIn("CONSENSUS", rep[42][7].split(";"))
                self.assertIn("SUBCLONAL", rep[42][7].split(";"))
                self.assertIn("AMBIGUOUS_MASKED", rep[42][7].split(";"))
                self.assertEqual(rep[42][9].split(":")[0], "0/1")
                self.assertIn("CONSENSUS", rep[150][7].split(";"))

                # Verify actual bcftools consensus FASTA has 'N' at pos 42 and 'T' at pos 150
                if shutil.which("bcftools") and shutil.which("bgzip") and shutil.which("tabix"):
                    ref_fa = os.path.join(td, "ref.fa")
                    out_fa = os.path.join(td, "cons.fa")
                    with open(ref_fa, "w") as f:
                        f.write(f">CHR1\n{ref_seq}\n")
                    subprocess.run(f"bgzip -c {con_vcf} > {con_vcf}.gz && tabix -p vcf {con_vcf}.gz", shell=True, check=True)
                    subprocess.run(
                        f"bcftools consensus -H A -f {ref_fa} -m {amb_bed} {con_vcf}.gz 2>/dev/null > {out_fa}",
                        shell=True,
                        check=True,
                    )
                    with open(out_fa) as fh:
                        cons_seq = "".join(l.strip() for l in fh if not l.startswith(">"))
                    self.assertEqual(cons_seq[41], "N")
                    self.assertEqual(cons_seq[149], "T")

                # Verify parse_metrics reports pos 42 as is_consensus=False and excludes [11..110] from compared_sites
                with open(li_out) as f:
                    li = json.load(f)
                parsed_vars = parse_metrics.parse_vcf(rep_vcf, {}, ref_seqs={"CHR1": ref_seq}, min_freq=0.20)
                v42 = next(v for v in parsed_vars if v["position"] == 42)
                v150 = next(v for v in parsed_vars if v["position"] == 150)
                self.assertFalse(v42["is_consensus"])
                self.assertTrue(v150["is_consensus"])

                s_r3 = {
                    "sample_id": "SampleR3",
                    "full_depths": {"CHR1": [100] * 200},
                    "coverage": {"CHR1": {"mean_depth": 100.0, "coverage_breadth_10x": 100.0, "coverage_breadth_30x": 100.0, "coverage_breadth_min_cov": 100.0, "mapped_reads": 500, "coverage_profile": [], "low_coverage_intervals": []}},
                    "consensus": {"CHR1": {"length": 200, "gc_content": 0.0, "n_content": 50.0, "sequence": "A" * 10 + "N" * 100 + "A" * 39 + "T" + "A" * 50}},
                    "variants": parsed_vars,
                    "ambiguous_mask_intervals": li["ambiguous_mask_intervals"],
                }
                s_ref = {
                    "sample_id": "RefSample",
                    "full_depths": {"CHR1": [100] * 200},
                    "variants": [],
                    "ambiguous_mask_intervals": [],
                }
                qc_t = {"pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0, "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0}
                parse_metrics.annotate_callable_targets_and_qc(s_r3, ref_info, [], [], 10, 10, qc_t)
                self.assertEqual(s_r3["coverage"]["CHR1"]["callable_breadth_min_cov"], 50.0)
                self.assertEqual(s_r3["consensus"]["CHR1"]["ambiguous_n_count"], 100)

                _, _, _, snp_m, sites_m = parse_metrics.calculate_distance_matrices(
                    {"SampleR3": s_r3, "RefSample": s_ref}, ref_info, min_cov=10
                )
                self.assertEqual(sites_m["CHR1"][0][1], 100)
                self.assertEqual(snp_m["CHR1"][0][1], 1)  # only pos 150!

    def test_min_consensus_depth_above_min_coverage_gates_consensus_and_ambiguity(self):
        """When --min_consensus_depth > --min_coverage (e.g. 20 vs 10), a 15x 100%-ALT variant
        (SNP or large indel) stays in reported VCF without CONSENSUS, is absent from consensus.vcf,
        and does NOT enter ambiguity_mask.bed (already masked by CONSENSUS_GEN low_coverage_mask.bed),
        while a 25x 100%-ALT variant enters consensus.vcf as CONSENSUS and a 25x split-allele site
        still enters ambiguity_mask.bed."""
        header = (
            "##fileformat=VCFv4.2\n"
            "##contig=<ID=CHR1,length=300>\n"
            "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"HQ Depth\">\n"
            "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">\n"
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSampleDepth\n"
        )
        # 15x 100%-ALT SNP at pos 20, 25x 100%-ALT SNP at pos 40, 25x split-allele site at pos 60
        filt_body = (
            "CHR1\t20\t.\tA\tG\t180.0\tPASS\tDP=15\tGT:DP:AD\t1/1:15:0,15\n"
            "CHR1\t40\t.\tA\tT\t220.0\tPASS\tDP=25\tGT:DP:AD\t1/1:25:0,25\n"
            "CHR1\t60\t.\tA\tC\t160.0\tPASS\tDP=25\tGT:DP:AD\t0/1:25:5,11\n"
            "CHR1\t60\t.\tA\tG\t155.0\tPASS\tDP=25\tGT:DP:AD\t0/1:25:5,9\n"
        )
        # Also verify large-indel VCF records respect min_consensus_depth (15x DEL blocked, 25x DEL promoted)
        li_body = (
            f"CHR1\t100\t.\t{'A' * 41}\tA\t190.0\tPASS\tSVTYPE=DEL;SVLEN=-40;CONSENSUS;DP=15\tGT:DP:AD\t1/1:15:0,15\n"
            f"CHR1\t200\t.\t{'A' * 41}\tA\t220.0\tPASS\tSVTYPE=DEL;SVLEN=-40;CONSENSUS;DP=25\tGT:DP:AD\t1/1:25:0,25\n"
        )

        with tempfile.TemporaryDirectory() as td:
            filt_vcf = os.path.join(td, "filt.vcf")
            raw_vcf = os.path.join(td, "raw.vcf")
            li_vcf = os.path.join(td, "li.vcf")
            rep_vcf = os.path.join(td, "rep.vcf")
            con_vcf = os.path.join(td, "con.vcf")
            amb_bed = os.path.join(td, "amb.bed")
            with open(filt_vcf, "w") as f:
                f.write(header + filt_body)
            with open(raw_vcf, "w") as f:
                f.write(header + filt_body)
            with open(li_vcf, "w") as f:
                f.write(header + li_body)

            pcv.prepare_vcfs(
                pcv.argparse.Namespace(
                    input=filt_vcf,
                    raw_vcf=raw_vcf,
                    large_indels_vcf=li_vcf,
                    reported_out=rep_vcf,
                    consensus_out=con_vcf,
                    ambiguity_mask_out=amb_bed,
                    min_freq=0.20,
                    min_consensus_freq=0.50,
                    min_coverage=10,
                    min_consensus_depth=20,
                    min_variant_qual=20.0,
                    use_iupac=False,
                    min_iupac_freq=0.25,
                    max_iupac_freq=0.75,
                    min_large_indel_len=35,
                    max_large_indel_len=500,
                    min_large_indel_consensus_freq=0.60,
                    min_large_indel_reads=10,
                )
            )

            rep = {}
            for r in read_records(rep_vcf):
                rep.setdefault(int(r[1]), []).append(r)
            con = {int(r[1]): r for r in read_records(con_vcf)}
            with open(amb_bed) as f:
                bed_lines = [l.strip() for l in f if l.strip()]

            # 15x SNP (pos 20) & 15x DEL (pos 100): kept in reported VCF without CONSENSUS, absent from consensus.vcf
            self.assertIn(20, rep)
            self.assertNotIn("CONSENSUS", rep[20][0][7].split(";"))
            self.assertIn("SUBCLONAL", rep[20][0][7].split(";"))
            self.assertNotIn(20, con)

            self.assertIn(100, rep)
            self.assertNotIn("CONSENSUS", rep[100][0][7].split(";"))
            self.assertIn("SUBCLONAL", rep[100][0][7].split(";"))
            self.assertNotIn(100, con)

            # 25x SNP (pos 40) & 25x DEL (pos 200): promoted to consensus.vcf as CONSENSUS
            self.assertIn(40, con)
            self.assertIn("CONSENSUS", rep[40][0][7].split(";"))
            self.assertIn(200, con)
            self.assertIn("CONSENSUS", rep[200][0][7].split(";"))

            # ambiguity_mask.bed masks ONLY the 25x split-allele site (pos 60), NOT the 15x low-depth sites
            self.assertEqual(bed_lines, ["CHR1\t59\t60"])


if __name__ == "__main__":
    unittest.main()
