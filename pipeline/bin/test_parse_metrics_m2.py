#!/usr/bin/env python3
"""
Milestone 2 unit test suite covering:
- parse_fastp (Illumina fastp + ONT fastplong, null duplication_rate, fail-loudly)
- parse_vcf (FORMAT/AD+DP priority, FILTER enforcement, missing QUAL/DP/AF non-fabrication)
- Two-pass primer pairing (ARTIC _LEFT_1/-alt1, pre-direction RSV_S1_01_LEFT+RSV_S1_RIGHT, Pan-CoV-F/R)
- Callable-target QC tiers & and-gated amplicon pass rule
- Exact contig lookup in scripts/retrieve_hits.py
- JSON Schema validation against schema/viromics_run_report.schema.json
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

BIN_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(BIN_DIR, "..", ".."))
sys.path.insert(0, BIN_DIR)
sys.path.insert(0, os.path.join(REPO_ROOT, "scripts"))

import clean_consensus_fasta as ccf  # noqa: E402
import parse_metrics  # noqa: E402
import retrieve_hits  # noqa: E402


class TestMilestone2Engine(unittest.TestCase):
    def test_parse_fastp_illumina_and_fastplong_ont(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            illumina_json = os.path.join(tmpdir, "s1_fastp.json")
            with open(illumina_json, "w") as f:
                json.dump({
                    "summary": {
                        "before_filtering": {"total_reads": 1000, "total_bases": 150000, "q30_rate": 0.91, "read1_mean_length": 150},
                        "after_filtering": {"total_reads": 950, "total_bases": 141000, "q30_rate": 0.94, "read1_mean_length": 148},
                    },
                    "duplication": {"rate": 0.045},
                }, f)

            qc_ill = parse_metrics.parse_fastp(illumina_json)
            self.assertEqual(qc_ill["raw_reads"], 1000)
            self.assertEqual(qc_ill["duplication_rate"], 0.045)
            self.assertEqual(qc_ill["q30_rate_trimmed"], 0.94)
            self.assertEqual(qc_ill["mean_read_length_raw"], 150.0)

            ont_json = os.path.join(tmpdir, "b1_fastp.json")
            with open(ont_json, "w") as f:
                json.dump({
                    "summary": {
                        "before_filtering": {"total_reads": 5000, "total_bases": 2100000, "q30_rate": 0.55, "read_mean_length": 420},
                        "after_filtering": {"total_reads": 4500, "total_bases": 1900000, "q30_rate": 0.61, "read_mean_length": 422},
                    }
                }, f)

            qc_ont = parse_metrics.parse_fastp(ont_json)
            self.assertIsNone(qc_ont["duplication_rate"])
            self.assertEqual(qc_ont["q30_rate_raw"], 0.55)
            self.assertEqual(qc_ont["mean_read_length_trimmed"], 422.0)

            with self.assertRaises(FileNotFoundError):
                parse_metrics.parse_fastp(os.path.join(tmpdir, "missing.json"))

    def test_parse_vcf_format_ad_dp_filter_and_no_fabricated_defaults(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            vcf_path = os.path.join(tmpdir, "test.vcf")
            with open(vcf_path, "w") as f:
                f.writelines([
                    "##fileformat=VCFv4.2\n",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
                    # Soft-filtered record must be excluded
                    "ref1\t10\t.\tA\tG\t50\tLowQual\tDP=200\tGT:DP:AD\t0/1:200:50,150\n",
                    # Missing QUAL ('.') stays None; FORMAT/AD=80,20 DP=100 -> AF=0.20 (even if INFO/DP4 differed)
                    "ref1\t20\t.\tC\tT\t.\tPASS\tDP=999;DP4=0,0,0,0;SUBCLONAL\tGT:DP:AD\t0/1:100:80,20\n",
                    # Missing DP/AF in INFO and no FORMAT -> dp=0, filtered out instead of fabricating dp=100, af=1.0
                    "ref1\t30\t.\tG\tA\t60\tPASS\t.\n",
                ])

            variants = parse_metrics.parse_vcf(vcf_path, {}, ref_seqs={"ref1": "A" * 100}, min_freq=0.2)
            self.assertEqual(len(variants), 1)
            v = variants[0]
            self.assertEqual(v["position"], 20)
            self.assertIsNone(v["quality"])
            self.assertEqual(v["depth"], 100)
            self.assertEqual(v["frequency"], 0.2)
            self.assertFalse(v["is_consensus"])

    def test_primer_pairing_variants_and_and_gated_amplicons(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            bed_path = os.path.join(tmpdir, "primers.bed")
            with open(bed_path, "w") as f:
                f.writelines([
                    # ARTIC alt index after direction
                    "SARS2\t30\t54\tnCoV-2019_1_LEFT_1\t1\t+\n",
                    "SARS2\t35\t58\tnCoV-2019_1_LEFT_alt1\t1\t+\n",
                    "SARS2\t400\t424\tnCoV-2019_1_RIGHT\t1\t-\n",
                    # Pre-direction alt index (real RSV-Eden style)
                    "RSV\t10\t32\tRSV_S1_01_LEFT\t1\t+\n",
                    "RSV\t500\t522\tRSV_S1_RIGHT\t1\t-\n",
                    # Pan-CoV F/R style
                    "FIPV\t0\t21\tPan-CoV-F\t1\t+\n",
                    "FIPV\t414\t434\tPan-CoV-R\t1\t-\n",
                ])

            amps = {a["chrom"]: a for a in parse_metrics.parse_primer_amplicons(bed_path)}
            # SARS2 insert uses max left end (58) to min right start (400)
            self.assertEqual((amps["SARS2"]["start"], amps["SARS2"]["end"]), (58, 400))
            self.assertEqual((amps["RSV"]["start"], amps["RSV"]["end"]), (32, 500))
            self.assertEqual((amps["FIPV"]["start"], amps["FIPV"]["end"]), (21, 414))

            # Amplicon with 50% complete dropout (0x) and 50% at 1000x has mean_depth=500 >= 50,
            # pct_above=50.0 < 90.0 -> MUST FAIL under and-gated rule!
            depths = {"FIPV": [0] * 21 + [0] * 197 + [1000] * 196 + [0] * 20}
            amp_stats = parse_metrics.calculate_amplicon_coverage([amps["FIPV"]], depths, min_cov=50)
            self.assertEqual(len(amp_stats), 1)
            self.assertEqual(amp_stats[0]["status"], "fail")

    def test_callable_target_qc_tiers_pancov(self):
        # 434-bp FIPV amplicon: terminal 21 + 20 = 41 bp N-masked after primer clip, 393 bp insert at 200x -> PASS
        ref_info = [{"name": "FIPV_NC_002306", "length": 434, "sequence": "A" * 434}]
        primer_amps = [{"chrom": "FIPV_NC_002306", "start": 21, "end": 414, "name": "Pan-CoV"}]
        qc_thresholds = {
            "pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0,
            "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0,
        }
        depths_pass = [0] * 21 + [200] * 393 + [0] * 20
        s_pass = {
            "sample_id": "barcode01",
            "full_depths": {"FIPV_NC_002306": depths_pass},
            "coverage": {
                "FIPV_NC_002306": {
                    "mean_depth": round(sum(depths_pass) / 434, 2),
                    "coverage_breadth_10x": 90.55,
                    "coverage_breadth_30x": 90.55,
                    "coverage_breadth_min_cov": 90.55,
                    "mapped_reads": 500,
                    "coverage_profile": [],
                    "low_coverage_intervals": [[1, 21], [415, 434]],
                }
            },
            "consensus": {"FIPV_NC_002306": {"length": 434, "gc_content": 45.0, "n_content": 9.45, "sequence": "N" * 21 + "A" * 393 + "N" * 20}},
        }
        parse_metrics.annotate_callable_targets_and_qc(
            s_pass, ref_info, primer_amps, [], min_cov=50, mask_depth=50, qc_thresholds=qc_thresholds
        )
        self.assertEqual(s_pass["qc_status"], "PASS")
        self.assertEqual(s_pass["coverage"]["FIPV_NC_002306"]["callable_target_length"], 393)
        self.assertEqual(s_pass["coverage"]["FIPV_NC_002306"]["callable_breadth_min_cov"], 100.0)
        self.assertEqual(s_pass["consensus"]["FIPV_NC_002306"]["internal_n_content"], 0.0)
        self.assertEqual(s_pass["consensus"]["FIPV_NC_002306"]["terminal_n_count"], 41)

    def test_retrieve_hits_exact_contig_matching(self):
        records = {"S1_CoV_10": "GGGG", "S1_CoV_1": "AAAA"}
        self.assertEqual(retrieve_hits.find_contig_sequence(records, "S1", "CoV_1"), "AAAA")
        # If CoV_1 is absent, must return None rather than matching CoV_10 by substring!
        self.assertIsNone(retrieve_hits.find_contig_sequence({"S1_CoV_10": "GGGG"}, "S1", "CoV_1"))

    def test_mock_report_matches_json_schema_file(self):
        mock_path = os.path.join(REPO_ROOT, "dashboard", "public", "mock_run_report.json")
        schema_path = os.path.join(REPO_ROOT, "schema", "viromics_run_report.schema.json")
        with open(mock_path, "r") as f:
            report = json.load(f)
        with open(schema_path, "r") as f:
            schema = json.load(f)

        parse_metrics.validate_report_schema(report)
        try:
            import jsonschema
            jsonschema.validate(instance=report, schema=schema)
        except ImportError:
            self.skipTest("jsonschema package not installed in this Python interpreter")

    def test_symmetrical_ntc_clean_vs_contaminated_and_ambiguity_exclusion(self):
        """Tier 1.1 & 2.6: Clean NTC -> PASS (CLEAN); contaminated NTC -> FAIL (CONTAMINATION_ALERT);
        ambiguous high-depth sites stay separate from low_coverage_intervals and excluded from compared_sites."""
        ref_info = [{"name": "VIRUS_A", "length": 100, "sequence": "A" * 100}]
        qc_t = {
            "pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0,
            "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0,
        }
        ntc_t = {"max_breadth": 5.0, "max_depth": 5.0, "max_mapped_reads": 500}

        # 1. Clean NTC (0 reads, empty consensus)
        s_clean_ntc = {
            "sample_id": "NTC_01",
            "metadata": {"host": "Control"},
            "full_depths": {"VIRUS_A": [0] * 100},
            "coverage": {"VIRUS_A": {"mean_depth": 0.0, "coverage_breadth_10x": 0.0, "coverage_breadth_30x": 0.0, "coverage_breadth_min_cov": 0.0, "mapped_reads": 0, "coverage_profile": [], "low_coverage_intervals": [[1, 100]]}},
            "consensus": {},
            "variants": [],
        }
        parse_metrics.annotate_callable_targets_and_qc(s_clean_ntc, ref_info, [], [], 10, 10, qc_t, ntc_thresholds=ntc_t)
        self.assertTrue(s_clean_ntc["is_control"])
        self.assertEqual(s_clean_ntc["control_status"], "CLEAN")
        self.assertEqual(s_clean_ntc["qc_status"], "PASS")
        self.assertEqual(s_clean_ntc["qc_reasons"], ["clean_negative_control"])
        self.assertTrue(s_clean_ntc["consensus"]["VIRUS_A"]["omitted_unmapped"])
        self.assertEqual(s_clean_ntc["consensus"]["VIRUS_A"]["sequence"], "")

        # 2. Contaminated Blank (metadata type=control, 1200 mapped reads, 40% breadth)
        s_bad_ntc = {
            "sample_id": "Sample_Water",
            "metadata": {"type": "control"},
            "full_depths": {"VIRUS_A": [50] * 40 + [0] * 60},
            "coverage": {"VIRUS_A": {"mean_depth": 20.0, "coverage_breadth_10x": 40.0, "coverage_breadth_30x": 40.0, "coverage_breadth_min_cov": 40.0, "mapped_reads": 1200, "coverage_profile": [], "low_coverage_intervals": [[41, 100]]}},
            "consensus": {"VIRUS_A": {"length": 40, "gc_content": 0.0, "n_content": 0.0, "sequence": "A" * 40}},
            "variants": [],
        }
        parse_metrics.annotate_callable_targets_and_qc(s_bad_ntc, ref_info, [], [], 10, 10, qc_t, ntc_thresholds=ntc_t)
        self.assertTrue(s_bad_ntc["is_control"])
        self.assertEqual(s_bad_ntc["control_status"], "CONTAMINATION_ALERT")
        self.assertEqual(s_bad_ntc["qc_status"], "FAIL")
        self.assertIn("CONTAMINATION_ALERT", s_bad_ntc["qc_reasons"])

        # 3. Positive control must NOT be treated as a negative control
        self.assertFalse(parse_metrics.is_negative_control("PosCtrl_1", {"type": "positive_control"}))
        self.assertTrue(parse_metrics.is_negative_control("SynthNTC", {}))
        self.assertTrue(parse_metrics.is_negative_control("BLANK_2", {}))

        # 4. High-depth ambiguous mask sites excluded from compared_sites and kept distinct from low_coverage_intervals
        s_a = {
            "sample_id": "ClinA",
            "full_depths": {"VIRUS_A": [200] * 100},
            "coverage": {"VIRUS_A": {"mean_depth": 200.0, "coverage_breadth_10x": 100.0, "coverage_breadth_30x": 100.0, "coverage_breadth_min_cov": 100.0, "mapped_reads": 500, "coverage_profile": [], "low_coverage_intervals": []}},
            "consensus": {"VIRUS_A": {"length": 100, "gc_content": 0.0, "n_content": 3.0, "sequence": "A" * 49 + "NNN" + "A" * 48}},
            "ambiguous_mask_intervals": [{"reference": "VIRUS_A", "start": 50, "end": 52}],
            "variants": [],
        }
        s_b = {
            "sample_id": "ClinB",
            "full_depths": {"VIRUS_A": [200] * 100},
            "coverage": {"VIRUS_A": {"mean_depth": 200.0, "coverage_breadth_10x": 100.0, "coverage_breadth_30x": 100.0, "coverage_breadth_min_cov": 100.0, "mapped_reads": 500, "coverage_profile": [], "low_coverage_intervals": []}},
            "consensus": {"VIRUS_A": {"length": 100, "gc_content": 0.0, "n_content": 0.0, "sequence": "A" * 100}},
            "ambiguous_mask_intervals": [],
            "variants": [],
        }
        ambig_a = parse_metrics.collect_ambiguous_mask_positions(s_a, {"VIRUS_A": 100})
        parse_metrics.annotate_callable_targets_and_qc(s_a, ref_info, [], [], 10, 10, qc_t, ambig_pos_by_ref=ambig_a)
        parse_metrics.annotate_callable_targets_and_qc(s_b, ref_info, [], [], 10, 10, qc_t)
        self.assertEqual(s_a["coverage"]["VIRUS_A"]["low_coverage_intervals"], [])
        self.assertEqual(s_a["consensus"]["VIRUS_A"]["ambiguous_n_count"], 3)
        self.assertEqual(s_a["consensus"]["VIRUS_A"]["internal_n_count"], 3)

        _, _, _, _, sites_mat = parse_metrics.calculate_distance_matrices({"ClinA": s_a, "ClinB": s_b}, ref_info, min_cov=10)
        self.assertEqual(sites_mat["VIRUS_A"][0][1], 97)

    def test_cohort_flat_deliverables_single_and_multi_ref(self):
        """Tier 1.4: write_cohort_deliverables emits TSV summaries and per-ref/combined FASTAs excluding controls from PASS."""
        with tempfile.TemporaryDirectory() as td:
            report = {
                "references": [
                    {"name": "RSV_A", "length": 20, "sequence": "A" * 20},
                    {"name": "RSV_B", "length": 20, "sequence": "C" * 20},
                ],
                "samples": [
                    {
                        "sample_id": "S1",
                        "is_control": False,
                        "control_status": None,
                        "qc_status": "PASS",
                        "qc_reasons": ["meets_all_pass_thresholds"],
                        "primary_reference": "RSV_A",
                        "qc": {"raw_reads": 100, "trimmed_reads": 95},
                        "coverage": {
                            "RSV_A": {"mapped_reads": 90, "callable_mean_depth": 200.0, "callable_breadth_min_cov": 100.0, "mean_depth": 200.0, "coverage_breadth_min_cov": 100.0, "qc_status": "PASS"},
                            "RSV_B": {"mapped_reads": 0, "callable_mean_depth": 0.0, "callable_breadth_min_cov": 0.0, "mean_depth": 0.0, "coverage_breadth_min_cov": 0.0, "qc_status": "FAIL"},
                        },
                        "consensus": {
                            "RSV_A": {"length": 20, "internal_n_count": 0, "internal_n_content": 0.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": "ACGT" * 5},
                            "RSV_B": {"length": 0, "internal_n_count": 20, "internal_n_content": 100.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": "", "omitted_unmapped": True},
                        },
                        "variants": [{
                            "reference": "RSV_A", "position": 5, "ref": "A", "alt": "G", "depth": 200, "frequency": 0.99,
                            "quality": 220.0, "is_consensus": True, "gene": "G", "type": "Coding", "aa_change": "K2R",
                            "consequences": [{"gene": "G", "effect": "missense"}],
                        }],
                        "consensus_large_indels": [],
                        "di_junctions": [],
                    },
                    {
                        "sample_id": "NTC",
                        "is_control": True,
                        "control_status": "CLEAN",
                        "qc_status": "PASS",
                        "qc_reasons": ["clean_negative_control"],
                        "primary_reference": "RSV_A",
                        "qc": {"raw_reads": 0, "trimmed_reads": 0},
                        "coverage": {
                            "RSV_A": {"mapped_reads": 0, "callable_mean_depth": 0.0, "callable_breadth_min_cov": 0.0, "mean_depth": 0.0, "coverage_breadth_min_cov": 0.0, "qc_status": "PASS"},
                            "RSV_B": {"mapped_reads": 0, "callable_mean_depth": 0.0, "callable_breadth_min_cov": 0.0, "mean_depth": 0.0, "coverage_breadth_min_cov": 0.0, "qc_status": "PASS"},
                        },
                        "consensus": {
                            "RSV_A": {"length": 0, "internal_n_count": 20, "internal_n_content": 100.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": "", "omitted_unmapped": True},
                            "RSV_B": {"length": 0, "internal_n_count": 20, "internal_n_content": 100.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": "", "omitted_unmapped": True},
                        },
                        "variants": [],
                        "consensus_large_indels": [],
                        "di_junctions": [],
                    },
                ],
            }
            parse_metrics.write_cohort_deliverables(td, report)
            with open(os.path.join(td, "viromics_qc_summary.tsv")) as f:
                qc_lines = f.read().splitlines()
            self.assertEqual(len(qc_lines), 3)
            self.assertIn("NTC\ttrue\tCLEAN\tPASS", qc_lines[1])
            self.assertIn("S1\tfalse\t\tPASS", qc_lines[2])

            with open(os.path.join(td, "viromics_variants.tsv")) as f:
                var_lines = f.read().splitlines()
            self.assertEqual(len(var_lines), 2)
            self.assertIn("S1\tRSV_A\t5\tA\tG", var_lines[1])

            with open(os.path.join(td, "viromics_consensus_pass.fasta")) as f:
                pass_combined = f.read()
            self.assertIn(">S1_RSV_A\n", pass_combined)
            self.assertNotIn("RSV_B", pass_combined)
            self.assertNotIn("NTC", pass_combined)

            # Per-reference multi-FASTA uses clean >{sample_id} reference={ref_name} header
            with open(os.path.join(td, "viromics_consensus_pass_RSV_A.fasta")) as f:
                pass_a = f.read()
            self.assertIn(">S1 reference=RSV_A\n", pass_a)
            self.assertEqual(os.path.getsize(os.path.join(td, "viromics_consensus_pass_RSV_B.fasta")), 0)

    def test_b5_three_way_control_classification_and_triggering_reference(self):
        """Astra B5 + C6 regression: 3-way control role precedence (positive overrides generic control,
        NTCfoo matches NTC* wildcard, SynthPos stays clinical), NTC ceilings applied only to negative controls,
        triggering reference reported in alerts, and both control types excluded from PASS FASTA."""
        # Precedence matrix
        self.assertEqual(parse_metrics.classify_sample_control_role("POS_1", {"type": "control", "control_type": "positive"}), "positive_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("POS_1", {"type": "positive_control"}), "positive_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("PosCtrl_1", {}), "positive_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("SynthNTC", {}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("NTCfoo", {}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("BLANKfoo", {}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("NEGfoo", {}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("Sample_Water", {"type": "control"}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("SynthPos", {}), "clinical")
        self.assertEqual(parse_metrics.classify_sample_control_role("Clin_01", {"type": "clinical"}), "clinical")

        ref_info = [
            {"name": "RefA", "length": 100, "sequence": "A" * 100},
            {"name": "RefB", "length": 100, "sequence": "C" * 100},
        ]
        qc_t = {"pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0, "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0}
        ntc_t = {"max_breadth": 5.0, "max_depth": 5.0, "max_mapped_reads": 500}

        # 1. Positive control with conflicting generic type=control + control_type=positive passing clinical QC
        s_pos = {
            "sample_id": "POS_1",
            "metadata": {"type": "control", "control_type": "positive"},
            "full_depths": {"RefA": [200] * 100, "RefB": [0] * 100},
            "coverage": {
                "RefA": {"mean_depth": 200.0, "coverage_breadth_10x": 100.0, "coverage_breadth_30x": 100.0, "coverage_breadth_min_cov": 100.0, "mapped_reads": 2000, "coverage_profile": [], "low_coverage_intervals": []},
                "RefB": {"mean_depth": 0.0, "coverage_breadth_10x": 0.0, "coverage_breadth_30x": 0.0, "coverage_breadth_min_cov": 0.0, "mapped_reads": 0, "coverage_profile": [], "low_coverage_intervals": [[1, 100]]},
            },
            "consensus": {"RefA": {"length": 100, "gc_content": 0.0, "n_content": 0.0, "sequence": "A" * 100}},
            "variants": [],
        }
        parse_metrics.annotate_callable_targets_and_qc(s_pos, ref_info, [], [], 10, 10, qc_t, ntc_thresholds=ntc_t)
        self.assertTrue(s_pos["is_control"])
        self.assertEqual(s_pos["control_type"], "positive_control")
        self.assertIsNone(s_pos["control_status"])
        self.assertEqual(s_pos["qc_status"], "PASS")
        self.assertNotIn("CONTAMINATION_ALERT", s_pos["qc_reasons"])

        # 2. Boundary checks at exact NTC ceilings (5.0% breadth, 5.0x depth, 500 reads -> CLEAN; just above -> CONTAMINATION_ALERT)
        s_ntc_edge_clean = {
            "sample_id": "NTCfoo",
            "metadata": {},
            "full_depths": {"RefA": [100] * 5 + [0] * 95, "RefB": [0] * 100},  # breadth=5.0%, depth=5.0x
            "coverage": {
                "RefA": {"mean_depth": 5.0, "coverage_breadth_10x": 5.0, "coverage_breadth_30x": 5.0, "coverage_breadth_min_cov": 5.0, "mapped_reads": 500, "coverage_profile": [], "low_coverage_intervals": [[6, 100]]},
                "RefB": {"mean_depth": 0.0, "coverage_breadth_10x": 0.0, "coverage_breadth_30x": 0.0, "coverage_breadth_min_cov": 0.0, "mapped_reads": 0, "coverage_profile": [], "low_coverage_intervals": [[1, 100]]},
            },
            "consensus": {},
            "variants": [],
        }
        parse_metrics.annotate_callable_targets_and_qc(s_ntc_edge_clean, ref_info, [], [], 10, 10, qc_t, ntc_thresholds=ntc_t)
        self.assertEqual(s_ntc_edge_clean["control_type"], "negative_control")
        self.assertEqual(s_ntc_edge_clean["control_status"], "CLEAN")
        self.assertEqual(s_ntc_edge_clean["qc_status"], "PASS")

        # 3. C6: Multi-ref NTC where RefA has higher breadth (4%) but RefB triggers depth ceiling (12x > 5x)
        s_ntc_contam = {
            "sample_id": "NTC_Multi",
            "metadata": {},
            "full_depths": {"RefA": [50] * 4 + [0] * 96, "RefB": [400] * 3 + [0] * 97},  # RefA: 4%/2.0x; RefB: 3%/12.0x
            "coverage": {
                "RefA": {"mean_depth": 2.0, "coverage_breadth_10x": 4.0, "coverage_breadth_30x": 4.0, "coverage_breadth_min_cov": 4.0, "mapped_reads": 100, "coverage_profile": [], "low_coverage_intervals": [[5, 100]]},
                "RefB": {"mean_depth": 12.0, "coverage_breadth_10x": 3.0, "coverage_breadth_30x": 3.0, "coverage_breadth_min_cov": 3.0, "mapped_reads": 200, "coverage_profile": [], "low_coverage_intervals": [[4, 100]]},
            },
            "consensus": {},
            "variants": [],
        }
        parse_metrics.annotate_callable_targets_and_qc(s_ntc_contam, ref_info, [], [], 10, 10, qc_t, ntc_thresholds=ntc_t)
        self.assertEqual(s_ntc_contam["control_status"], "CONTAMINATION_ALERT")
        self.assertEqual(s_ntc_contam["qc_status"], "FAIL")
        self.assertEqual(s_ntc_contam["_triggering_references"], ["RefB"])
        self.assertEqual(s_ntc_contam["primary_reference"], "RefB")
        self.assertEqual(s_ntc_contam["coverage"]["RefB"]["qc_status"], "FAIL")
        self.assertEqual(s_ntc_contam["coverage"]["RefA"]["qc_status"], "PASS")

        # 4. Positive control excluded from viromics_consensus_pass.fasta, present in viromics_consensus_all.fasta
        with tempfile.TemporaryDirectory() as td:
            s_clin = {
                "sample_id": "Clin_01",
                "is_control": False,
                "control_type": None,
                "control_status": None,
                "qc_status": "PASS",
                "qc_reasons": ["meets_all_pass_thresholds"],
                "primary_reference": "RefA",
                "qc": {"raw_reads": 1000, "trimmed_reads": 950},
                "coverage": {
                    "RefA": {"mapped_reads": 900, "callable_mean_depth": 200.0, "callable_breadth_min_cov": 100.0, "mean_depth": 200.0, "coverage_breadth_min_cov": 100.0, "qc_status": "PASS"},
                    "RefB": {"mapped_reads": 0, "callable_mean_depth": 0.0, "callable_breadth_min_cov": 0.0, "mean_depth": 0.0, "coverage_breadth_min_cov": 0.0, "qc_status": "FAIL"},
                },
                "consensus": {
                    "RefA": {"length": 100, "internal_n_count": 0, "internal_n_content": 0.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": "ACGT" * 25},
                    "RefB": {"length": 0, "internal_n_count": 100, "internal_n_content": 100.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": ""},
                },
                "variants": [],
                "consensus_large_indels": [],
                "di_junctions": [],
            }
            s_pos["qc"] = {"raw_reads": 2000, "trimmed_reads": 1950}
            s_pos["consensus_large_indels"] = []
            s_pos["di_junctions"] = []
            parse_metrics.write_cohort_deliverables(td, {"references": ref_info, "samples": [s_clin, s_pos]})
            with open(os.path.join(td, "viromics_consensus_pass.fasta")) as f:
                pass_fa = f.read()
            with open(os.path.join(td, "viromics_consensus_all.fasta")) as f:
                all_fa = f.read()
            self.assertIn(">Clin_01_RefA\n", pass_fa)
            self.assertNotIn("POS_1", pass_fa)
            self.assertIn(">POS_1_RefA\n", all_fa)

    def test_b6_collision_proof_multiref_headers_and_filenames(self):
        """Astra B6 regression:
        1. Sample S with references ['A', 'S_A'] round-trips through clean_consensus_fasta -> parse_consensus without reassignment.
        2. Combined cohort FASTA disambiguates S_A + B vs S + A_B into unique first tokens.
        3. Per-reference cohort filenames disambiguate A|B vs A:B without overwriting."""
        with tempfile.TemporaryDirectory() as td:
            # 1. Per-sample clean -> parse round-trip (Sample S with refs A and S_A)
            raw_fa = os.path.join(td, "raw_S.fa")
            clean_fa = os.path.join(td, "S_consensus.fasta")
            with open(raw_fa, "w") as f:
                f.write(">A\nNNNNACGTACGTNNNN\n>S_A\nGGGGTTTTCCCCAAAA\n")
            emitted = ccf.clean_consensus_fasta(raw_fa, clean_fa, "S", trim_terminal_ns=True, total_refs=2)
            self.assertEqual(emitted, ["A", "S_A"])

            parsed = parse_metrics.parse_consensus(clean_fa, sample_id="S", ref_names=["A", "S_A"])
            self.assertEqual(parsed["A"]["sequence"], "ACGTACGT")
            self.assertEqual(parsed["S_A"]["sequence"], "GGGGTTTTCCCCAAAA")

            # Also verify retrieve_hits exact resolution on the same multi-ref file
            rh_records = retrieve_hits.parse_fasta_file(clean_fa)
            self.assertEqual(retrieve_hits.find_contig_sequence(rh_records, "S", "A"), "ACGTACGT")
            self.assertEqual(retrieve_hits.find_contig_sequence(rh_records, "S", "S_A"), "GGGGTTTTCCCCAAAA")

            # 2. Combined token collision (S_A + B vs S + A_B) AND filename collision (A|B vs A:B)
            refs = [
                {"name": "B", "length": 16, "sequence": "A" * 16},
                {"name": "A_B", "length": 16, "sequence": "C" * 16},
                {"name": "A|B", "length": 16, "sequence": "G" * 16},
                {"name": "A:B", "length": 16, "sequence": "T" * 16},
            ]

            def _mk_sample(sid, seq_map):
                cov = {}
                cons = {}
                for r in refs:
                    rn = r["name"]
                    if rn in seq_map:
                        cov[rn] = {"mapped_reads": 100, "callable_mean_depth": 200.0, "callable_breadth_min_cov": 100.0, "mean_depth": 200.0, "coverage_breadth_min_cov": 100.0, "qc_status": "PASS"}
                        cons[rn] = {"length": len(seq_map[rn]), "internal_n_count": 0, "internal_n_content": 0.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": seq_map[rn]}
                    else:
                        cov[rn] = {"mapped_reads": 0, "callable_mean_depth": 0.0, "callable_breadth_min_cov": 0.0, "mean_depth": 0.0, "coverage_breadth_min_cov": 0.0, "qc_status": "FAIL"}
                        cons[rn] = {"length": 0, "internal_n_count": 16, "internal_n_content": 100.0, "ambiguous_n_count": 0, "terminal_n_count": 0, "sequence": ""}
                return {
                    "sample_id": sid,
                    "is_control": False,
                    "control_type": None,
                    "control_status": None,
                    "qc_status": "PASS",
                    "qc_reasons": ["meets_all_pass_thresholds"],
                    "primary_reference": next(iter(seq_map.keys())),
                    "qc": {"raw_reads": 100, "trimmed_reads": 100},
                    "coverage": cov,
                    "consensus": cons,
                    "variants": [],
                    "consensus_large_indels": [],
                    "di_junctions": [],
                }

            cohort_dir = os.path.join(td, "cohort")
            report = {
                "references": refs,
                "samples": [
                    _mk_sample("S_A", {"B": "AAAAAAAAAAAAAAAA", "A|B": "GGGGGGGGGGGGGGGG"}),
                    _mk_sample("S", {"A_B": "CCCCCCCCCCCCCCCC", "A:B": "TTTTTTTTTTTTTTTT"}),
                ],
            }
            parse_metrics.write_cohort_deliverables(cohort_dir, report)

            with open(os.path.join(cohort_dir, "viromics_consensus_pass.fasta")) as f:
                comb_lines = f.read().splitlines()
            comb_headers = [l[1:].split()[0] for l in comb_lines if l.startswith(">")]
            # Must have 4 strictly unique first tokens (S_A+B and S+A_B did NOT collide!)
            self.assertEqual(len(comb_headers), 4)
            self.assertEqual(len(set(comb_headers)), 4)

            # Must have 4 distinct per-reference PASS FASTAs (A_B, A|B, and A:B all sanitize to A_B and get disambiguated!)
            per_ref_pass = sorted(fn for fn in os.listdir(cohort_dir) if fn.startswith("viromics_consensus_pass_"))
            self.assertEqual(len(per_ref_pass), 4)
            ab_files = [fn for fn in per_ref_pass if fn.startswith("viromics_consensus_pass_A_B__")]
            self.assertEqual(len(ab_files), 3)
            ab_contents = []
            for fn in ab_files:
                with open(os.path.join(cohort_dir, fn)) as f:
                    ab_contents.append(f.read())
            self.assertTrue(any(">S reference=A_B\nCCCCCCCCCCCCCCCC\n" == c for c in ab_contents))
            self.assertTrue(any(">S_A reference=A|B\nGGGGGGGGGGGGGGGG\n" == c for c in ab_contents))
            self.assertTrue(any(">S reference=A:B\nTTTTTTTTTTTTTTTT\n" == c for c in ab_contents))

    def test_hygiene_bom_metadata_no_nan_di_fallback_and_pipefail_config(self):
        """Regression for hygiene items & Opus A2:
        - UTF-8 BOM metadata CSV loads cleanly.
        - NaN/Inf QUAL & TLEN_SHIFT are rejected before JSON dump.
        - DI fallback never emits length=0 and reads SV_ADF/SV_ADR.
        - nextflow.config sets pipefail, align_reads.nf passes -K 100000000, variant_call.nf never passes --max-large-indel-len 0.
        """
        with tempfile.TemporaryDirectory() as td:
            # 1. UTF-8 BOM metadata CSV
            meta_csv = os.path.join(td, "metadata_bom.csv")
            with open(meta_csv, "w", encoding="utf-8-sig") as f:
                f.write("sample_id,host,type\nS1,Human,clinical\n")
            meta = parse_metrics.parse_metadata(meta_csv, ["S1"])
            self.assertEqual(meta["S1"]["host"], "Human")

            # 2. NaN/Inf guard & DI fallback length >= 1 & SV_ADF/SV_ADR
            vcf_path = os.path.join(td, "edge.vcf")
            with open(vcf_path, "w") as f:
                f.writelines([
                    "##fileformat=VCFv4.2\n",
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
                    "ref1\t10\t.\tA\tG\tnan\tPASS\tDP=100;TLEN_SHIFT=inf;CONSENSUS\tGT:DP:AD\t1:100:0,100\n",
                    "ref1\t20\t.\tA\tG\t100\tDI_JUNCTION\tDP=100;DI_JUNCTION\tGT:DP:AD\t0/1:100:20,80\n",
                    f"ref1\t30\t.\t{'A' * 601}\tA\t200\tDI_JUNCTION\tDP=100;SV_ADF=40;SV_ADR=40;TLEN_SHIFT=nan;DI_JUNCTION\tGT:DP:AD\t0/1:100:20,80\n",
                ])
            variants = parse_metrics.parse_vcf(vcf_path, {}, ref_seqs={"ref1": "A" * 1000}, min_freq=0.2)
            self.assertEqual(len(variants), 1)
            self.assertIsNone(variants[0]["quality"])
            self.assertNotIn("tlen_shift", variants[0])
            json.dumps(variants, allow_nan=False)

            dis = parse_metrics.parse_vcf_di_junctions(vcf_path)
            self.assertEqual(len(dis), 1)
            self.assertEqual(dis[0]["length"], 600)
            self.assertEqual(dis[0]["adf"], 40)
            self.assertEqual(dis[0]["adr"], 40)
            self.assertIsNone(dis[0]["tlen_shift"])
            json.dumps(dis, allow_nan=False)

        # 3. Opus A2 pipefail config & live bash smoke test + align_reads -K + variant_call ceiling
        with open(os.path.join(REPO_ROOT, "pipeline", "nextflow.config")) as f:
            nf_cfg = f.read()
        self.assertIn("pipefail", nf_cfg)

        with open(os.path.join(REPO_ROOT, "pipeline", "modules", "align_reads.nf")) as f:
            align_nf = f.read()
        self.assertIn("bwa mem -K 100000000", align_nf)

        with open(os.path.join(REPO_ROOT, "pipeline", "modules", "variant_call.nf")) as f:
            vc_nf = f.read()
        self.assertNotIn("--max-large-indel-len 0", vc_nf)
        self.assertIn("--raw-vcf", vc_nf)

        # Live bash -euo pipefail smoke test: upstream pipe failure MUST exit non-zero, while awk NR==1 exits 0
        fail_pipe = subprocess.run(["/bin/bash", "-euo", "pipefail", "-c", "false | awk '{print}'"], capture_output=True)
        self.assertNotEqual(fail_pipe.returncode, 0)
        ok_ver = subprocess.run(
            ["/bin/bash", "-euo", "pipefail", "-c", "printf 'samtools 1.25\\nline2\\nline3\\n' | awk 'NR==1 {sub(/^samtools /, \"samtools: \"); print}'"],
            capture_output=True,
            text=True,
        )
        self.assertEqual(ok_ver.returncode, 0)
        self.assertEqual(ok_ver.stdout.strip(), "samtools: 1.25")

    def test_r1_consensus_low_coverage_mask_locks_qc_amplicons_and_distances(self):
        """R1 regression: When pileup.bam downsampling masks a region (pos 51..70) in low_coverage_mask.bed
        while trimmed.bam observed depth stays >= min_coverage (25x), FASTA, internal_n_count,
        low_coverage_intervals, callable_breadth_min_cov, amplicon pass rate, and pairwise compared_sites all agree."""
        ref_info = [{"name": "CHR1", "length": 100, "sequence": "A" * 100}]
        qc_t = {"pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0, "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0}

        with tempfile.TemporaryDirectory() as td:
            mask_bed = os.path.join(td, "DownSampled_low_coverage_mask.bed")
            with open(mask_bed, "w") as f:
                f.write("CHR1\t50\t70\n")  # 0-based [50, 70) -> 1-based 51..70 masked to N in consensus

            low_cov_mask_by_ref = parse_metrics.parse_bed_0b_positions(mask_bed, {"CHR1": 100})
            self.assertEqual(len(low_cov_mask_by_ref["CHR1"]), 20)

            s_ds = {
                "sample_id": "DownSampled",
                "full_depths": {"CHR1": [25] * 100},  # trimmed.bam observed depth >= min_coverage=10 everywhere!
                "low_coverage_mask_positions": low_cov_mask_by_ref,
                "coverage": {
                    "CHR1": {
                        "mean_depth": 25.0,
                        "coverage_breadth_10x": 100.0,
                        "coverage_breadth_30x": 0.0,
                        "coverage_breadth_min_cov": 100.0,
                        "mapped_reads": 500,
                        "coverage_profile": [],
                        "low_coverage_intervals": [],
                    }
                },
                "consensus": {"CHR1": {"length": 100, "gc_content": 0.0, "n_content": 20.0, "sequence": "A" * 50 + "N" * 20 + "A" * 30}},
                "variants": [],
                "ambiguous_mask_intervals": [],
            }
            s_ref = {
                "sample_id": "FullCov",
                "full_depths": {"CHR1": [200] * 100},
                "variants": [{"reference": "CHR1", "position": 60, "ref": "A", "alt": "G", "frequency": 1.0, "is_consensus": True}],
                "ambiguous_mask_intervals": [],
            }

            amps = [{"chrom": "CHR1", "start": 0, "end": 100, "name": "Amp1"}]
            amp_stats = parse_metrics.calculate_amplicon_coverage(
                amps, s_ds["full_depths"], min_cov=10, low_cov_mask_by_ref=low_cov_mask_by_ref
            )
            self.assertEqual(amp_stats[0]["mean_depth"], 25.0)  # observed trimmed depth preserved
            self.assertEqual(amp_stats[0]["percent_bases_above_threshold"], 80.0)
            self.assertEqual(amp_stats[0]["status"], "fail")

            parse_metrics.annotate_callable_targets_and_qc(
                s_ds, ref_info, [], [], min_cov=10, mask_depth=10, qc_thresholds=qc_t, low_cov_mask_by_ref=low_cov_mask_by_ref
            )
            self.assertEqual(s_ds["coverage"]["CHR1"]["callable_mean_depth"], 25.0)
            self.assertEqual(s_ds["coverage"]["CHR1"]["callable_breadth_min_cov"], 80.0)
            self.assertEqual(s_ds["coverage"]["CHR1"]["coverage_breadth_min_cov"], 80.0)
            self.assertEqual(s_ds["coverage"]["CHR1"]["low_coverage_intervals"], [[51, 70]])
            self.assertEqual(s_ds["consensus"]["CHR1"]["internal_n_count"], 20)
            self.assertEqual(s_ds["consensus"]["CHR1"]["internal_n_content"], 20.0)
            self.assertEqual(s_ds["consensus"]["CHR1"]["ambiguous_n_count"], 0)
            self.assertEqual(s_ds["qc_status"], "FAIL")

            _, _, _, snp_m, sites_m = parse_metrics.calculate_distance_matrices(
                {"DownSampled": s_ds, "FullCov": s_ref}, ref_info, min_cov=10
            )
            self.assertEqual(sites_m["CHR1"][0][0], 80)
            self.assertEqual(sites_m["CHR1"][0][1], 80)
            self.assertEqual(snp_m["CHR1"][0][1], 0)  # SNP at pos 60 falls inside masked [51..70] -> 0 diffs!

    def test_r2_clinical_diagnostic_substrings_never_trigger_controls(self):
        """R2 regression: Bare 'positive'/'negative' substrings in clinical metadata (e.g. PCR positive,
        PCR negative, RSV-positive, antigen negative) must classify as 'clinical', never as a control."""
        clinical_cases = [
            ("Clin_1", {"type": "clinical", "sample_type": "PCR positive"}),
            ("Clin_2", {"type": "clinical", "sample_type": "PCR negative"}),
            ("Clin_3", {"type": "clinical", "notes": "RSV-positive"}),
            ("Clin_4", {"sample_type": "PCR positive"}),
            ("Clin_5", {"sample_type": "PCR negative"}),
            ("Clin_6", {"sample_type": "RSV-positive"}),
            ("Clin_7", {"sample_type": "antigen negative"}),
            ("Clin_8", {"host": "wastewater", "notes": "SARS-CoV-2 positive"}),
            ("SynthPos", {}),
        ]
        for sid, meta in clinical_cases:
            self.assertEqual(
                parse_metrics.classify_sample_control_role(sid, meta),
                "clinical",
                f"Expected clinical for ({sid}, {meta})",
            )

        # Explicit control metadata and documented IDs still work cleanly
        self.assertEqual(parse_metrics.classify_sample_control_role("POS_1", {"type": "control", "control_type": "positive"}), "positive_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("POS_1", {"type": "positive_control"}), "positive_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("Ctrl_1", {"type": "water_control"}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("NTCfoo", {}), "negative_control")
        self.assertEqual(parse_metrics.classify_sample_control_role("SynthNTC", {}), "negative_control")


if __name__ == "__main__":
    unittest.main()
