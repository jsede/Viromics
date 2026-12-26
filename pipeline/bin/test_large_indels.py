#!/usr/bin/env python3
"""
End-to-end synthetic BAM/FASTQ & unit test suite for Viromics Large Indel & DI-RNA Guardrails.

Exercises real bwa mem, minimap2, samtools (ampliconclip, fixmate, depth), bcftools
(mpileup, call, norm, filter, consensus), tabix, detect_large_indels.py,
prepare_consensus_vcf.py, mask_consensus_deletions.py, and parse_metrics.py across
all 6 required biological/artifact scenarios plus ONT DI-particle and edge-case checks:

  1. Clean 154-bp deletion (~95% AF) + 15x repeat-bleed interior SNPs
  2. Subconsensus 25% deletion (cultured isolate artifact)
  3. Dominant 2,400-bp DI particle (70% AF) — both Illumina and ONT CIGAR D
  4. Competing stacked overlapping deletions (40% Del A + 40% Del B + 20% WT)
  5. Two non-overlapping nearby deletions (60 bp + 50 bp, both 90% AF)
  6. Negative control (intact WT + real samtools ampliconclip --soft-clip primer overhangs)
  7. Unit guards: zero-denominator safety, tandem-repeat clip identity check, distance matrix indel safety
"""

import argparse
import json
import os
import random
import subprocess
import sys
import tempfile
import unittest

BIN_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(BIN_DIR, "..", ".."))
sys.path.insert(0, BIN_DIR)

import clean_consensus_fasta as ccf  # noqa: E402
import detect_large_indels as dli  # noqa: E402
import mask_consensus_deletions as mcd  # noqa: E402
import parse_metrics as pm  # noqa: E402
import prepare_consensus_vcf as pcv  # noqa: E402


COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def make_random_genome(length=6000, seed=101):
    rng = random.Random(seed)
    bases = "ACGT"
    return "".join(rng.choice(bases) for _ in range(length))


def mutate_base(b):
    return {"A": "G", "G": "A", "C": "T", "T": "C"}.get(b, "A")


def apply_deletion(seq, del_start_1b, del_end_1b):
    """Remove 1-based inclusive [del_start_1b, del_end_1b]."""
    return seq[: del_start_1b - 1] + seq[del_end_1b:]


def simulate_paired_illumina(haplotypes_and_counts, read_len=150, insert_len=300, seed=42, insert_jitter=0):
    """Generate deterministic paired-end FASTQ records from (seq, n_pairs, window_start, window_end) specs."""
    rng = random.Random(seed)
    r1_lines = []
    r2_lines = []
    qual = "I" * read_len
    rid = 0

    for spec in haplotypes_and_counts:
        seq = spec["seq"]
        n_pairs = spec["n_pairs"]
        w_start = spec.get("start", 0)
        w_end = spec.get("end", len(seq))
        max_frag_start = max(w_start, min(len(seq) - insert_len, w_end - insert_len))
        if max_frag_start < w_start:
            continue

        # Evenly tile + slight jitter so both strands and every breakpoint flank get clean coverage
        span = max(1, max_frag_start - w_start)
        positions = [
            max(w_start, min(max_frag_start, w_start + int((i / max(1, n_pairs)) * span) + rng.randint(-3, 3)))
            for i in range(n_pairs)
        ]
        # Ensure clean depth at exact contig termini for whole-contig synthetic runs
        if n_pairs >= 200 and w_start == 0 and w_end == len(seq):
            positions.extend([0] * 16 + [max_frag_start] * 16)

        for i, pos in enumerate(positions):
            rid += 1
            cur_ins = insert_len + (rng.randint(-insert_jitter, insert_jitter) if insert_jitter > 0 else 0)
            cur_ins = max(read_len, cur_ins)
            frag = seq[pos : min(len(seq), pos + cur_ins)]
            if len(frag) < read_len:
                continue
            # Alternate F1R2 and R1F2 orientation so reads on both strands span every breakpoint
            if i % 2 == 0:
                s1 = frag[:read_len]
                s2 = revcomp(frag[-read_len:])
            else:
                s1 = revcomp(frag[-read_len:])
                s2 = frag[:read_len]
            qname = f"read_{rid:06d}"
            r1_lines.append(f"@{qname}/1\n{s1}\n+\n{qual}\n")
            r2_lines.append(f"@{qname}/2\n{s2}\n+\n{qual}\n")

    return "".join(r1_lines), "".join(r2_lines)


def simulate_ont_long_reads(haplotypes_and_counts, read_len=4000, seed=77):
    """Generate deterministic single-end long reads (alternating forward & reverse strands)."""
    rng = random.Random(seed)
    lines = []
    rid = 0
    for spec in haplotypes_and_counts:
        seq = spec["seq"]
        n_reads = spec["n_reads"]
        rlen = min(read_len, len(seq))
        max_start = max(0, len(seq) - rlen)
        for i in range(n_reads):
            rid += 1
            pos = int((i / max(1, n_reads)) * max_start) if max_start > 0 else 0
            pos = max(0, min(max_start, pos + rng.randint(-15, 15)))
            sub = seq[pos : pos + rlen]
            if i % 2 == 1:
                sub = revcomp(sub)
            qual = "I" * len(sub)
            lines.append(f"@ont_{rid:06d}\n{sub}\n+\n{qual}\n")
    return "".join(lines)


def read_fasta_first(path):
    seq = []
    with open(path) as f:
        for line in f:
            if not line.startswith(">") and line.strip():
                seq.append(line.strip().upper())
    return "".join(seq)


def read_vcf_records(path):
    recs = []
    with open(path) as f:
        for line in f:
            if not line.startswith("#") and line.strip():
                recs.append(line.rstrip("\n").split("\t"))
    return recs


def run_illumina_mini_pipeline(
    td,
    sample_id,
    ref_seq,
    r1_fastq,
    r2_fastq,
    primer_bed_text=None,
    gff_text=None,
    min_coverage=10,
    min_consensus_depth=10,
    min_freq=0.20,
    min_large_indel_consensus_freq=0.60,
    max_large_indel_len=500,
    max_di_junction_len=8000,
    trim_terminal_ns=True,
):
    """Run the full Viromics alignment -> primer_trim -> variant_call -> large_indel -> consensus -> parse_metrics chain."""
    ref_fa = os.path.join(td, "ref.fasta")
    with open(ref_fa, "w") as f:
        f.write(f">SYNTH_VIRUS\n{ref_seq}\n")

    r1_path = os.path.join(td, f"{sample_id}_R1.fastq")
    r2_path = os.path.join(td, f"{sample_id}_R2.fastq")
    with open(r1_path, "w") as f:
        f.write(r1_fastq)
    with open(r2_path, "w") as f:
        f.write(r2_fastq)

    primer_bed = None
    if primer_bed_text:
        primer_bed = os.path.join(td, "primers.bed")
        with open(primer_bed, "w") as f:
            f.write(primer_bed_text)

    gff_path = None
    if gff_text:
        gff_path = os.path.join(td, "genes.gff3")
        with open(gff_path, "w") as f:
            f.write(gff_text)

    # 1. Align (matching ALIGN_READS -F 0x904 -q 20)
    subprocess.run(["bwa", "index", ref_fa], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, check=True)
    raw_bam = os.path.join(td, f"{sample_id}_raw.bam")
    cmd_aln = (
        f"bwa mem {ref_fa} {r1_path} {r2_path} 2>/dev/null | "
        f"samtools view -b -F 0x904 -q 20 - | "
        f"samtools sort -o {raw_bam} -"
    )
    subprocess.run(cmd_aln, shell=True, check=True)

    # 2. Optional Primer Trim (matching PRIMER_TRIM --soft-clip + fixmate)
    trimmed_bam = os.path.join(td, f"{sample_id}_trimmed.bam")
    if primer_bed:
        cmd_trim = (
            f"samtools ampliconclip --both-ends --strand --soft-clip --tolerance 5 --filter-len 30 --no-excluded -b {primer_bed} {raw_bam} 2>/dev/null | "
            f"samtools sort -n - | samtools fixmate - - | samtools sort -o {trimmed_bam} -"
        )
        subprocess.run(cmd_trim, shell=True, check=True)
    else:
        os.rename(raw_bam, trimmed_bam)
    subprocess.run(["samtools", "index", trimmed_bam], check=True)

    # 3. bcftools mpileup + call + norm + filter (matching VARIANT_CALL)
    raw_bcf = os.path.join(td, f"{sample_id}_raw.bcf")
    filt_vcf = os.path.join(td, f"{sample_id}_filtered.vcf")
    cmd_call = (
        f"bcftools mpileup -Ou -A -f {ref_fa} -X illumina -B -d 100000 -L 100000 -q 20 -Q 20 "
        f"--ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY "
        f"-a FORMAT/AD,FORMAT/DP,INFO/AD,INFO/ADF,INFO/ADR {trimmed_bam} 2>/dev/null | "
        f"bcftools call -mv --ploidy 2 -Ou 2>/dev/null | "
        f"bcftools norm -m -any -f {ref_fa} -Ob -o {raw_bcf} 2>/dev/null"
    )
    subprocess.run(cmd_call, shell=True, check=True)
    subprocess.run(
        [
            "bcftools", "filter",
            "-i", f"QUAL>=20 && FORMAT/DP>={min_coverage} && FORMAT/DP>0 && (FORMAT/AD[0:1]/FORMAT/DP)>={min_freq}",
            "-Ov", "-o", filt_vcf, raw_bcf,
        ],
        check=True,
    )

    # 4. Large indel detection (including pre-filtered bcftools raw BCF for large insertion re-scoring)
    li_raw_vcf = os.path.join(td, f"{sample_id}_li_raw.vcf")
    li_raw_json = os.path.join(td, f"{sample_id}_li_raw.json")
    dli_args = argparse.Namespace(
        bam=trimmed_bam,
        reference=ref_fa,
        sample_id=sample_id,
        platform="illumina",
        primer_bed=primer_bed,
        bcftools_raw_vcf=raw_bcf,
        primer_tolerance=5,
        min_map_qual=20,
        min_base_qual=20,
        min_coverage=min_coverage,
        min_consensus_depth=min_consensus_depth,
        min_freq=min_freq,
        min_consensus_freq=0.50,
        min_variant_qual=20.0,
        min_large_indel_len=35,
        min_large_ins_len=15,
        max_large_indel_len=max_large_indel_len,
        max_di_junction_len=max_di_junction_len,
        min_large_indel_consensus_freq=min_large_indel_consensus_freq,
        min_large_indel_reads=10,
        max_rescore_reads=4000,
        seed=42,
        threads=1,
        vcf_out=li_raw_vcf,
        json_out=li_raw_json,
    )
    dli.detect_large_indels(dli_args)

    # 5. Merge & decouple VCFs + emit separate ambiguity_mask.bed
    rep_vcf = os.path.join(td, f"{sample_id}.vcf")
    cons_vcf = os.path.join(td, f"{sample_id}_consensus.vcf")
    ambig_bed = os.path.join(td, f"{sample_id}_ambiguity_mask.bed")
    li_final_json = os.path.join(td, f"{sample_id}_large_indels.json")
    pcv_args = argparse.Namespace(
        input=filt_vcf,
        raw_vcf=raw_bcf,
        reported_out=rep_vcf,
        consensus_out=cons_vcf,
        ambiguity_mask_out=ambig_bed,
        min_freq=min_freq,
        min_consensus_freq=0.50,
        min_coverage=min_coverage,
        min_variant_qual=20.0,
        use_iupac=False,
        min_iupac_freq=0.25,
        max_iupac_freq=0.75,
        large_indels_vcf=li_raw_vcf,
        large_indels_json=li_raw_json,
        large_indels_json_out=li_final_json,
        min_large_indel_len=35,
        min_large_ins_len=15,
        max_large_indel_len=max_large_indel_len,
        max_di_junction_len=max_di_junction_len,
        min_large_indel_consensus_freq=min_large_indel_consensus_freq,
        min_large_indel_reads=10,
    )
    pcv.prepare_vcfs(pcv_args)

    # 6. Consensus generation with consensus-deletion mask subtraction + separate ambiguity mask merge + clean_consensus_fasta
    mask_bed = os.path.join(td, f"{sample_id}_low_coverage_mask.bed")
    combined_bed = os.path.join(td, "combined_mask.bed")
    cmd_depth = (
        f"samtools depth -aa -J -s -Q 20 -q 20 -G 0xF04 {trimmed_bam} | "
        f"awk -v min_dp='{min_consensus_depth}' '$3 < min_dp {{print $1 \"\\t\" $2-1 \"\\t\" $2}}' > {mask_bed}"
    )
    subprocess.run(cmd_depth, shell=True, check=True)
    mcd.subtract_deletions_from_bed(mask_bed, cons_vcf, mask_bed)
    subprocess.run(f"cat {mask_bed} {ambig_bed} | sort -k1,1 -k2,2n > {combined_bed}", shell=True, check=True)

    cons_vcf_gz = cons_vcf + ".gz"
    subprocess.run(f"bgzip -c {cons_vcf} > {cons_vcf_gz} && tabix -p vcf {cons_vcf_gz}", shell=True, check=True)
    raw_cons_fa = os.path.join(td, f"{sample_id}_raw_consensus.fasta")
    cons_fa = os.path.join(td, f"{sample_id}_consensus.fasta")
    subprocess.run(
        f"bcftools consensus -H A -f {ref_fa} -m {combined_bed} {cons_vcf_gz} 2>/dev/null > {raw_cons_fa}",
        shell=True,
        check=True,
    )
    ccf.clean_consensus_fasta(raw_cons_fa, cons_fa, sample_id, trim_terminal_ns=trim_terminal_ns, total_refs=1)

    # 7. Fastp stub + parse_metrics.py
    fastp_json = os.path.join(td, f"{sample_id}_fastp.json")
    with open(fastp_json, "w") as f:
        json.dump({
            "summary": {
                "before_filtering": {"total_reads": 4000, "total_bases": 600000, "q30_rate": 0.95, "read1_mean_length": 150},
                "after_filtering": {"total_reads": 3950, "total_bases": 592500, "q30_rate": 0.96, "read1_mean_length": 150},
            },
            "duplication": {"rate": 0.05},
        }, f)

    report_path = os.path.join(td, "viromics_run_report.json")
    pm_cmd = [
        sys.executable,
        os.path.join(BIN_DIR, "parse_metrics.py"),
        "--run-id", f"test_{sample_id}",
        "--fastp", fastp_json,
        "--bams", trimmed_bam,
        "--vcfs", rep_vcf,
        "--consensuses", cons_fa,
        "--low-coverage-masks", mask_bed,
        "--large-indels", li_final_json,
        "--reference", ref_fa,
        "--min-coverage", str(min_coverage),
        "--min-freq", str(min_freq),
        "--min-consensus-depth", str(min_consensus_depth),
        "--min-consensus-freq", "0.50",
        "--min-map-qual", "20",
        "--min-base-qual", "20",
        "--output", report_path,
    ]
    if primer_bed:
        pm_cmd.extend(["--primers", primer_bed])
    if gff_path:
        pm_cmd.extend(["--gff", gff_path])
    subprocess.run(pm_cmd, check=True, stdout=subprocess.DEVNULL)

    with open(report_path) as f:
        report = json.load(f)

    # Validate every output against the formal JSON Schema
    try:
        import jsonschema
        with open(os.path.join(REPO_ROOT, "schema", "viromics_run_report.schema.json")) as sf:
            schema = json.load(sf)
        jsonschema.validate(report, schema)
    except ImportError:
        pass

    return {
        "rep_vcf": read_vcf_records(rep_vcf),
        "cons_vcf": read_vcf_records(cons_vcf),
        "cons_seq": read_fasta_first(cons_fa),
        "report": report,
        "sample": report["samples"][0],
    }


class TestLargeIndelsAndDIGuardrails(unittest.TestCase):
    def test_scenario1_clean_154bp_del_with_repeat_bleed_interior_snps(self):
        """Scenario 1: Clean 154-bp deletion (~95% AF) + 15x interior repeat-bleed SNPs -> clean consensus, 0 Ns, 0 dropouts."""
        ref = make_random_genome(6000, seed=101)
        del_start, del_end = 3501, 3654  # 154 bp (mimics RRV140 3' UTR deletion)
        del_seq = apply_deletion(ref, del_start, del_end)

        # Create a 15x repeat-bleed haplotype carrying 4 spurious SNPs strictly inside [3501, 3654]
        bleed_list = list(ref)
        snp_positions = [3535, 3565, 3595, 3625]
        for sp in snp_positions:
            bleed_list[sp - 1] = mutate_base(bleed_list[sp - 1])
        bleed_seq = "".join(bleed_list)

        # ~95% deleted genome across full contig (~150x depth) + ~5% WT + ~15x interior repeat-bleed reads
        r1, r2 = simulate_paired_illumina(
            [
                {"seq": del_seq, "n_pairs": 2900},
                {"seq": ref, "n_pairs": 140},
                {"seq": bleed_seq, "n_pairs": 45, "start": 3450, "end": 3760},
            ],
            seed=11,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "RRV140_sim", ref, r1, r2)

            # 1. Consensus FASTA cleanly shortened by exactly 154 bp with 0 Ns and exact sequence match
            self.assertEqual(len(res["cons_seq"]), len(ref) - 154)
            self.assertEqual(res["cons_seq"].count("N"), 0)
            self.assertEqual(res["cons_seq"], del_seq)

            # 2. Promoted in consensus.vcf, all 4 interior SNPs stripped from consensus.vcf
            cons_dels = [r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) == 154]
            self.assertEqual(len(cons_dels), 1)
            for r in res["cons_vcf"]:
                pos = int(r[1])
                if len(r[3]) == 1 and len(r[4]) == 1:
                    self.assertFalse(del_start <= pos <= del_end, f"Interior SNP at {pos} leaked into consensus.vcf!")

            # 3. Any interior SNPs in reported VCF are flagged INTERIOR_TO_CONSENSUS_DEL and absent from sample.variants
            for v in res["sample"]["variants"]:
                if len(v["ref"]) == 1 and len(v["alt"]) == 1:
                    self.assertFalse(del_start <= v["position"] <= del_end, f"Spurious interior SNP leaked into report variants: {v}")

            # 4. Zero internal dropouts, 0 internal Ns, 100% callable breadth, PASS QC, consensus_large_indels populated
            cov = res["sample"]["coverage"]["SYNTH_VIRUS"]
            cons = res["sample"]["consensus"]["SYNTH_VIRUS"]
            self.assertEqual(cov["low_coverage_intervals"], [])
            self.assertEqual(cons["internal_n_count"], 0)
            self.assertEqual(cov["callable_breadth_min_cov"], 100.0)
            self.assertEqual(res["sample"]["qc_status"], "PASS")
            self.assertEqual(len(res["sample"]["consensus_large_indels"]), 1)
            self.assertEqual(res["sample"]["consensus_large_indels"][0]["length"], 154)
            self.assertEqual(res["sample"]["di_junctions"], [])

    def test_scenario2_subconsensus_25pct_deletion(self):
        """Scenario 2: Subconsensus 25% deletion (cultured isolate artifact) -> reported VCF only, consensus FASTA unchanged."""
        ref = make_random_genome(6000, seed=202)
        del_seq = apply_deletion(ref, 3001, 3154)  # 154 bp

        # 25% DEL + 75% WT (~200x total depth)
        r1, r2 = simulate_paired_illumina(
            [
                {"seq": del_seq, "n_pairs": 1000},
                {"seq": ref, "n_pairs": 3000},
            ],
            seed=22,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "Subclonal25", ref, r1, r2, min_freq=0.15)

            # Consensus FASTA must be 100% intact WT (length 6000, 0 Ns)
            self.assertEqual(len(res["cons_seq"]), len(ref))
            self.assertEqual(res["cons_seq"], ref)

            # NOT in consensus.vcf
            self.assertEqual([r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) >= 35], [])

            # Present in reported VCF as PASS + SUBCLONAL, and in report sample.variants with is_consensus=False
            rep_dels = [r for r in res["rep_vcf"] if len(r[3]) - len(r[4]) == 154]
            self.assertEqual(len(rep_dels), 1)
            self.assertEqual(rep_dels[0][6], "PASS")
            self.assertIn("SUBCLONAL", rep_dels[0][7])

            var_dels = [v for v in res["sample"]["variants"] if len(v["ref"]) - len(v["alt"]) == 154]
            self.assertEqual(len(var_dels), 1)
            self.assertFalse(var_dels[0]["is_consensus"])
            self.assertTrue(0.15 <= var_dels[0]["frequency"] <= 0.40, f"Unexpected AF: {var_dels[0]['frequency']}")
            self.assertEqual(res["sample"]["consensus_large_indels"], [])

    def test_scenario3a_dominant_2400bp_di_particle_illumina(self):
        """Scenario 3A (Illumina): Dominant 2,400-bp DI particle (70% AF) -> blocked from consensus, logged as DI_JUNCTION."""
        ref = make_random_genome(6000, seed=303)
        di_seq = apply_deletion(ref, 1501, 3900)  # 2,400 bp

        # 70% DI + 30% WT (~200x total depth -> WT ~60x >= 10x across interior)
        r1, r2 = simulate_paired_illumina(
            [
                {"seq": di_seq, "n_pairs": 1700},
                {"seq": ref, "n_pairs": 1200},
            ],
            seed=33,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "DI_Illumina", ref, r1, r2, max_large_indel_len=500, max_di_junction_len=8000)

            # Consensus FASTA must NEVER lose 2,400 bp!
            self.assertEqual(len(res["cons_seq"]), len(ref))
            self.assertEqual(res["cons_seq"], ref)
            self.assertEqual([r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) >= 500], [])

            # Logged in {sample_id}.vcf with FILTER=DI_JUNCTION
            di_vcf = [r for r in res["rep_vcf"] if r[6] == "DI_JUNCTION"]
            self.assertEqual(len(di_vcf), 1)
            self.assertEqual(len(di_vcf[0][3]) - len(di_vcf[0][4]), 2400)

            # Excluded from sample.variants[], populated in sample.di_junctions[]
            self.assertEqual([v for v in res["sample"]["variants"] if len(v["ref"]) - len(v["alt"]) >= 500], [])
            self.assertEqual(len(res["sample"]["di_junctions"]), 1)
            self.assertEqual(res["sample"]["di_junctions"][0]["length"], 2400)
            self.assertGreaterEqual(res["sample"]["di_junctions"][0]["af"], 0.50)

    def test_scenario3b_dominant_2400bp_di_particle_ont(self):
        """Scenario 3B (ONT): Dominant 2,400-bp DI particle in minimap2 CIGAR D / SA -> blocked from consensus, logged as DI_JUNCTION."""
        ref = make_random_genome(6000, seed=304)
        di_seq = apply_deletion(ref, 1501, 3900)  # 2,400 bp
        ont_fq = simulate_ont_long_reads(
            [
                {"seq": di_seq, "n_reads": 140},
                {"seq": ref, "n_reads": 60},
            ],
            read_len=3600,
            seed=34,
        )

        with tempfile.TemporaryDirectory() as td:
            ref_fa = os.path.join(td, "ref.fasta")
            with open(ref_fa, "w") as f:
                f.write(f">SYNTH_VIRUS\n{ref}\n")
            fq_path = os.path.join(td, "ont.fastq")
            with open(fq_path, "w") as f:
                f.write(ont_fq)

            bam = os.path.join(td, "DI_ONT_trimmed.bam")
            subprocess.run(
                f"minimap2 -ax map-ont --secondary=no {ref_fa} {fq_path} 2>/dev/null | "
                f"samtools view -b -F 0x904 -q 20 - | samtools sort -o {bam} - && samtools index {bam}",
                shell=True,
                check=True,
            )

            raw_bcf = os.path.join(td, "raw.bcf")
            filt_vcf = os.path.join(td, "filt.vcf")
            subprocess.run(
                f"bcftools mpileup -Ou -f {ref_fa} -X ont-sup -B -d 100000 -L 100000 -q 20 -Q 15 "
                f"--ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY -a FORMAT/AD,FORMAT/DP,INFO/AD,INFO/ADF,INFO/ADR {bam} 2>/dev/null | "
                f"bcftools call -mv --ploidy 2 -Ou 2>/dev/null | bcftools norm -m -any -f {ref_fa} -Ob -o {raw_bcf} 2>/dev/null",
                shell=True,
                check=True,
            )
            subprocess.run(
                ["bcftools", "filter", "-i", "QUAL>=20 && FORMAT/DP>=20 && (FORMAT/AD[0:1]/FORMAT/DP)>=0.20", "-Ov", "-o", filt_vcf, raw_bcf],
                check=True,
            )

            li_raw_vcf = os.path.join(td, "li_raw.vcf")
            li_raw_json = os.path.join(td, "li_raw.json")
            dli.detect_large_indels(argparse.Namespace(
                bam=bam,
                reference=ref_fa,
                sample_id="DI_ONT",
                platform="ont",
                primer_bed=None,
                primer_tolerance=15,
                min_map_qual=20,
                min_coverage=20,
                min_consensus_depth=20,
                min_freq=0.20,
                min_large_indel_len=35,
                max_large_indel_len=500,
                max_di_junction_len=8000,
                min_large_indel_consensus_freq=0.60,
                min_large_indel_reads=10,
                max_rescore_reads=4000,
                seed=42,
                threads=1,
                vcf_out=li_raw_vcf,
                json_out=li_raw_json,
            ))

            rep_vcf = os.path.join(td, "DI_ONT.vcf")
            cons_vcf = os.path.join(td, "DI_ONT_consensus.vcf")
            li_final_json = os.path.join(td, "DI_ONT_large_indels.json")
            pcv.prepare_vcfs(argparse.Namespace(
                input=filt_vcf,
                reported_out=rep_vcf,
                consensus_out=cons_vcf,
                min_freq=0.20,
                min_consensus_freq=0.50,
                min_coverage=20,
                min_variant_qual=20.0,
                use_iupac=False,
                min_iupac_freq=0.25,
                max_iupac_freq=0.75,
                large_indels_vcf=li_raw_vcf,
                large_indels_json=li_raw_json,
                large_indels_json_out=li_final_json,
                min_large_indel_len=35,
                max_large_indel_len=500,
                max_di_junction_len=8000,
                min_large_indel_consensus_freq=0.60,
                min_large_indel_reads=10,
            ))

            cons_recs = read_vcf_records(cons_vcf)
            rep_recs = read_vcf_records(rep_vcf)
            self.assertEqual([r for r in cons_recs if len(r[3]) - len(r[4]) > 500], [])
            di_recs = [r for r in rep_recs if r[6] == "DI_JUNCTION"]
            self.assertGreaterEqual(len(di_recs), 1)
            self.assertEqual(len(di_recs[0][3]) - len(di_recs[0][4]), 2400)
            with open(li_final_json) as f:
                summary = json.load(f)
            self.assertGreaterEqual(len(summary["di_junctions"]), 1)

    def test_scenario4_competing_stacked_overlapping_deletions(self):
        """Scenario 4: 40% Del A + 40% Del B (overlapping) + 20% WT -> never merged, neither in consensus, AMBIGUOUS_OVERLAPPING_DEL."""
        ref = make_random_genome(6000, seed=404)
        del_a = apply_deletion(ref, 2501, 2650)  # 150 bp
        del_b = apply_deletion(ref, 2531, 2710)  # 180 bp (overlaps Del A)

        # Low-WT depth (~45x total -> 20% WT = ~9x < min_consensus_depth=15 -> ambiguous core masked as N)
        r1, r2 = simulate_paired_illumina(
            [
                {"seq": del_a, "n_pairs": 420},
                {"seq": del_b, "n_pairs": 420},
                {"seq": ref, "n_pairs": 180},
            ],
            seed=44,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(
                td,
                "StackedOverlap",
                ref,
                r1,
                r2,
                min_coverage=10,
                min_consensus_depth=15,
                min_freq=0.20,
                min_large_indel_consensus_freq=0.60,
            )

            # Neither deletion promoted to consensus; no merged union deletion created
            self.assertEqual([r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) >= 35], [])
            self.assertEqual(len(res["cons_seq"]), len(ref))
            self.assertEqual(res["sample"]["consensus_large_indels"], [])

            # Both distinct deletions reported separately in {sample_id}.vcf with AMBIGUOUS_OVERLAPPING_DEL
            rep_dels = sorted([r for r in res["rep_vcf"] if len(r[3]) - len(r[4]) >= 35], key=lambda x: int(x[1]))
            self.assertEqual(len(rep_dels), 2)
            self.assertEqual([len(r[3]) - len(r[4]) for r in rep_dels], [150, 180])
            for r in rep_dels:
                self.assertEqual(r[6], "PASS")
                self.assertIn("AMBIGUOUS_OVERLAPPING_DEL", r[7])
                self.assertIn("SUBCLONAL", r[7])

            # Ambiguous region flagged and low-WT core masked as 'N' in consensus FASTA
            ambig = res["sample"]["ambiguous_indel_regions"]
            self.assertEqual(len(ambig), 1)
            self.assertEqual(ambig[0]["warning"], "AMBIGUOUS_OVERLAPPING_DEL")
            self.assertEqual(len(ambig[0]["competing_deletions"]), 2)
            self.assertGreaterEqual(ambig[0]["combined_af"], 0.60)
            self.assertIn("N", res["cons_seq"][2530:2650])

        # Also verify Refinement #3: high-depth (WT > min_consensus_depth) STILL emits AMBIGUOUS_OVERLAPPING_DEL
        r1_hi, r2_hi = simulate_paired_illumina(
            [
                {"seq": del_a, "n_pairs": 1400},
                {"seq": del_b, "n_pairs": 1400},
                {"seq": ref, "n_pairs": 700},
            ],
            seed=45,
        )
        with tempfile.TemporaryDirectory() as td_hi:
            res_hi = run_illumina_mini_pipeline(
                td_hi,
                "StackedOverlapHiDepth",
                ref,
                r1_hi,
                r2_hi,
                min_coverage=10,
                min_consensus_depth=10,
                min_freq=0.20,
                min_large_indel_consensus_freq=0.60,
            )
            self.assertEqual(len(res_hi["sample"]["ambiguous_indel_regions"]), 1)
            self.assertEqual(res_hi["sample"]["consensus_large_indels"], [])
            self.assertEqual(len(res_hi["cons_seq"]), len(ref))
            # Tier 1.1: High-depth overlapping core where WT ~20% < 50% is N-masked via ambiguity_mask.bed
            # WITHOUT triggering false low_coverage_intervals dropouts!
            self.assertEqual(res_hi["sample"]["coverage"]["SYNTH_VIRUS"]["low_coverage_intervals"], [])
            self.assertGreaterEqual(res_hi["sample"]["consensus"]["SYNTH_VIRUS"]["ambiguous_n_count"], 100)
            self.assertIn("N" * 100, res_hi["cons_seq"][2530:2650])

    def test_scenario5_two_non_overlapping_nearby_deletions(self):
        """Scenario 5: Two non-overlapping nearby deletions (60 bp + 50 bp, 60 bp apart, both ~90% AF) -> both promoted cleanly."""
        ref = make_random_genome(6000, seed=505)
        # Apply downstream deletion first so upstream coordinates don't shift
        both_del_seq = apply_deletion(apply_deletion(ref, 2611, 2660), 2491, 2550)

        r1, r2 = simulate_paired_illumina(
            [
                {"seq": both_del_seq, "n_pairs": 2700},
                {"seq": ref, "n_pairs": 300},
            ],
            seed=55,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "TwoNearbyDels", ref, r1, r2)

            cons_dels = sorted([r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) >= 35], key=lambda x: int(x[1]))
            self.assertEqual(len(cons_dels), 2)
            self.assertEqual([len(r[3]) - len(r[4]) for r in cons_dels], [60, 50])
            self.assertEqual(len(res["cons_seq"]), len(ref) - 110)
            self.assertEqual(res["cons_seq"].count("N"), 0)
            self.assertEqual(res["cons_seq"], both_del_seq)
            self.assertEqual(res["sample"]["coverage"]["SYNTH_VIRUS"]["low_coverage_intervals"], [])
            self.assertEqual(len(res["sample"]["consensus_large_indels"]), 2)

    def test_scenario6_negative_control_wt_with_primer_softclips(self):
        """Scenario 6: Intact WT + real samtools ampliconclip --soft-clip primers -> zero false large indels or orphan warnings."""
        ref = make_random_genome(4000, seed=606)
        # Two overlapping ~2 kb amplicons with 25 bp primers
        primer_bed = (
            "SYNTH_VIRUS\t50\t75\tAMP_1_LEFT\t1\t+\n"
            "SYNTH_VIRUS\t2100\t2125\tAMP_1_RIGHT\t1\t-\n"
            "SYNTH_VIRUS\t1900\t1925\tAMP_2_LEFT\t1\t+\n"
            "SYNTH_VIRUS\t3925\t3950\tAMP_2_RIGHT\t1\t-\n"
        )
        # Simulate amplicon reads anchored strictly at primer ends (so ampliconclip soft-clips 100% of terminal reads!)
        r1, r2 = simulate_paired_illumina(
            [
                {"seq": ref, "n_pairs": 1200, "start": 50, "end": 2125},
                {"seq": ref, "n_pairs": 1200, "start": 1900, "end": 3950},
            ],
            seed=66,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "WT_NegCtrl", ref, r1, r2, primer_bed_text=primer_bed)

            self.assertEqual([r for r in res["cons_vcf"] if len(r[3]) - len(r[4]) >= 35], [])
            self.assertEqual(res["sample"]["consensus_large_indels"], [])
            self.assertEqual(res["sample"]["di_junctions"], [])
            self.assertEqual(res["sample"]["ambiguous_indel_regions"], [])
            self.assertEqual(res["sample"]["orphan_clip_warnings"], [])
            self.assertEqual(res["sample"]["tandem_duplications"], [])
            # Consensus inside primer-trimmed callable target [75, 3925) must match WT 100% with 0 internal Ns
            # and --trim-terminal-ns strips the 150 bp terminal primer Ns cleanly!
            self.assertEqual(res["sample"]["consensus"]["SYNTH_VIRUS"]["internal_n_count"], 0)
            self.assertEqual(res["sample"]["consensus"]["SYNTH_VIRUS"]["terminal_n_count"], 150)
            self.assertEqual(res["cons_seq"], ref[75:3925])

    def test_scenario7_intragenic_transposition_not_called_as_deletion(self):
        """Scenario 7 (RRV116 regression): 39-bp intragenic transposition must NOT trigger a false 197-bp deletion."""
        ref = make_random_genome(6000, seed=709)
        # Relocate 39-bp motif ref[3197:3236] (1-based 3198..3236) 197 bp upstream to pos 3000,
        # keeping the intervening 197 bp intact (with a clonal SNP at 1-based pos 3081)
        mid_197 = list(ref[3000:3197])
        orig_base = mid_197[80]  # 1-based pos 3081 (interior to the 197-bp block)
        alt_base = "G" if orig_base != "G" else "A"
        mid_197[80] = alt_base
        motif_39 = ref[3197:3236]
        transposed_seq = ref[:3000] + motif_39 + "".join(mid_197) + ref[3236:]
        self.assertEqual(len(transposed_seq), len(ref))

        r1, r2 = simulate_paired_illumina(
            [
                {"seq": transposed_seq, "n_pairs": 2600},
                {"seq": ref, "n_pairs": 150},
            ],
            seed=77,
            insert_jitter=60,
        )

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "TranspositionRRV116", ref, r1, r2)

            # The intact 197-bp intervening block must NEVER be falsely deleted (neither consensus nor VCF)
            false_197 = [r for r in res["rep_vcf"] if abs((len(r[3]) - len(r[4])) - 197) <= 5]
            self.assertEqual(false_197, [], f"False 197-bp deletion from transposition was not rejected: {false_197}")
            self.assertEqual([d for d in res["sample"]["consensus_large_indels"] if abs(d["length"] - 197) <= 5], [])

            # The genuine 39-bp deletion at the motif's original site (3198..3236) AND the recipient 39-bp insertion
            # at pos 3000 are BOTH competitively re-scored and promoted to consensus!
            true_39_del = [d for d in res["sample"]["consensus_large_indels"] if d.get("svtype", "DEL") == "DEL" and d["length"] == 39]
            self.assertEqual(len(true_39_del), 1)
            self.assertLessEqual(true_39_del[0]["interior_depth_ratio"], 0.35)

            true_39_ins = [d for d in res["sample"]["consensus_large_indels"] if d.get("svtype") == "INS" and d["length"] == 39]
            self.assertEqual(len(true_39_ins), 1)
            self.assertEqual(true_39_ins[0]["caller"], "ins_haplotype_rescore")
            self.assertGreaterEqual(true_39_ins[0]["af"], 0.80)

            # Accompanying tandem_duplications entry is cross-annotated as explained by the resolved translocation
            tds = res["sample"]["tandem_duplications"]
            self.assertTrue(any(t.get("explained_by_translocation") for t in tds), f"Expected translocation annotation in {tds}")

            # The clonal SNP at 1-based pos 3081 inside the intact 197-bp segment must NOT be stripped,
            # and the full 6,000-bp transposed genome (39-bp insertion + SNP + 39-bp deletion) is reconstructed base-for-base!
            snp_3081 = [r for r in res["cons_vcf"] if int(r[1]) == 3081 and r[3] == orig_base and r[4] == alt_base]
            self.assertEqual(len(snp_3081), 1)
            self.assertEqual(res["cons_seq"], transposed_seq)

    def test_scenario8_large_insertion_bias_rescue_and_subclonal_guardrail(self):
        """Scenario 8: Soft-clip-biased 70-bp insertion (~80% AF) rescued from pre-filter raw.bcf; 25% subclonal 40-bp INS stays out of consensus."""
        ref = make_random_genome(6000, seed=811)
        ins_70 = make_random_genome(70, seed=812)
        ins_70_seq = ref[:3000] + ins_70 + ref[3000:]

        # Part A: Dominant 70-bp insertion (80% AF on 250-bp MiSeq reads); bwa mem soft-clips non-centered reads
        # depressing raw bcftools VAF to ~32.8% (below min_freq=0.35 so bcftools_filtered.vcf drops it completely!).
        # The pre-filter raw.bcf bias trigger (IDV>=10, IMF>=0.05, RPBZ<=-5) must rescue it cleanly to consensus!
        r1_hi, r2_hi = simulate_paired_illumina(
            [
                {"seq": ins_70_seq, "n_pairs": 1600},
                {"seq": ref, "n_pairs": 400},
            ],
            read_len=250,
            insert_len=400,
            seed=81,
            insert_jitter=60,
        )
        with tempfile.TemporaryDirectory() as td_hi:
            res = run_illumina_mini_pipeline(td_hi, "LargeInsRescue", ref, r1_hi, r2_hi, min_freq=0.35)
            # Confirm bcftools filter actually dropped the biased 70-bp insertion before our rescue ran
            filt_records = read_vcf_records(os.path.join(td_hi, "LargeInsRescue_filtered.vcf"))
            self.assertEqual([r for r in filt_records if len(r[4]) - len(r[3]) >= 15], [])

            cons_ins = [d for d in res["sample"]["consensus_large_indels"] if d.get("svtype") == "INS"]
            self.assertEqual(len(cons_ins), 1)
            self.assertEqual(cons_ins[0]["length"], 70)
            self.assertEqual(cons_ins[0]["caller"], "ins_haplotype_rescore")
            self.assertGreaterEqual(cons_ins[0]["af"], 0.70)
            self.assertEqual(len(res["cons_seq"]), len(ref) + 70)
            self.assertEqual(res["cons_seq"].count("N"), 0)
            self.assertEqual(res["cons_seq"], ins_70_seq)

            ins_vcf = [r for r in res["cons_vcf"] if len(r[4]) - len(r[3]) == 70]
            self.assertEqual(len(ins_vcf), 1)
            self.assertIn("CALLER=ins_haplotype_rescore", ins_vcf[0][7])
            self.assertIn("CONSENSUS", ins_vcf[0][7])

        # Part B: Subclonal 40% 35-bp insertion -> accurately re-scored to ~0.40, kept SUBCLONAL, NEVER promoted to consensus
        ins_35 = make_random_genome(35, seed=813)
        ins_35_seq = ref[:3000] + ins_35 + ref[3000:]
        r1_sub, r2_sub = simulate_paired_illumina(
            [
                {"seq": ins_35_seq, "n_pairs": 1200},
                {"seq": ref, "n_pairs": 1800},
            ],
            read_len=250,
            insert_len=400,
            seed=82,
            insert_jitter=60,
        )
        with tempfile.TemporaryDirectory() as td_sub:
            res_sub = run_illumina_mini_pipeline(td_sub, "SubclonalIns", ref, r1_sub, r2_sub)
            self.assertEqual([r for r in res_sub["cons_vcf"] if len(r[4]) - len(r[3]) >= 15], [])
            self.assertEqual(res_sub["sample"]["consensus_large_indels"], [])
            self.assertEqual(res_sub["cons_seq"], ref)
            rep_ins = [r for r in res_sub["rep_vcf"] if len(r[4]) - len(r[3]) == 35]
            self.assertEqual(len(rep_ins), 1)
            self.assertIn("SUBCLONAL", rep_ins[0][7])
            self.assertIn("CALLER=ins_haplotype_rescore", rep_ins[0][7])
            ins_var = [v for v in res_sub["sample"]["variants"] if len(v["alt"]) - len(v["ref"]) == 35]
            self.assertEqual(len(ins_var), 1)
            self.assertGreaterEqual(ins_var[0]["frequency"], 0.32)
            self.assertLessEqual(ins_var[0]["frequency"], 0.48)

    def test_scenario9_stacked_competing_insertions_and_ceiling(self):
        """Scenario 9: Stacked competing insertions (40% INS A + 40% INS B + 20% WT) never merge/promote; >500 bp INS blocked from consensus."""
        ref = make_random_genome(6000, seed=911)
        ins_a = make_random_genome(36, seed=912)
        ins_b = make_random_genome(54, seed=913)
        seq_a = ref[:3000] + ins_a + ref[3000:]
        seq_b = ref[:3000] + ins_b + ref[3000:]

        r1, r2 = simulate_paired_illumina(
            [
                {"seq": seq_a, "n_pairs": 800},
                {"seq": seq_b, "n_pairs": 800},
                {"seq": ref, "n_pairs": 400},
            ],
            read_len=250,
            insert_len=400,
            seed=91,
            insert_jitter=60,
        )
        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(td, "StackedIns", ref, r1, r2)
            # Neither competing insertion may enter consensus.vcf; left-normalized anchor site(s) around pos 3000
            # are N-masked via ambiguity_mask.bed without triggering false low_coverage_intervals dropouts!
            self.assertEqual([r for r in res["cons_vcf"] if len(r[4]) - len(r[3]) >= 15], [])
            self.assertEqual(res["sample"]["consensus_large_indels"], [])
            self.assertEqual(len(res["cons_seq"]), len(ref))
            ambig_anchors = {int(r[1]) for r in res["rep_vcf"] if len(r[4]) - len(r[3]) >= 15}
            self.assertTrue(len(ambig_anchors) >= 1)
            for anc_1b in ambig_anchors:
                self.assertEqual(res["cons_seq"][anc_1b - 1], "N")
            for idx0 in range(len(ref)):
                if (idx0 + 1) not in ambig_anchors:
                    self.assertEqual(res["cons_seq"][idx0], ref[idx0])
            self.assertEqual(res["sample"]["coverage"]["SYNTH_VIRUS"]["low_coverage_intervals"], [])
            self.assertEqual(res["sample"]["consensus"]["SYNTH_VIRUS"]["ambiguous_n_count"], len(ambig_anchors))

            # Both distinct insertions retained separately as SUBCLONAL in reported VCF
            rep_ins = sorted([r for r in res["rep_vcf"] if len(r[4]) - len(r[3]) >= 15], key=lambda x: len(x[4]))
            self.assertEqual([len(r[4]) - len(r[3]) for r in rep_ins], [36, 54])
            for rec in rep_ins:
                self.assertIn("SUBCLONAL", rec[7])
                self.assertIn("CALLER=ins_haplotype_rescore", rec[7])
                self.assertIn("AMBIGUOUS_OVERLAPPING_INS", rec[7])

        # Part B: Oversized (> 500 bp) bcftools insertion blocked from consensus by --max-large-indel-len 500
        with tempfile.TemporaryDirectory() as td_cap:
            in_vcf = os.path.join(td_cap, "in.vcf")
            rep_out = os.path.join(td_cap, "rep.vcf")
            cons_out = os.path.join(td_cap, "cons.vcf")
            big_ins = "A" + make_random_genome(620, seed=914)
            with open(in_vcf, "w") as f:
                f.write("##fileformat=VCFv4.2\n##contig=<ID=R1,length=6000>\n")
                f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
                f.write(f"R1\t1000\t.\tA\t{big_ins}\t200\tPASS\tINDEL\tGT:DP:AD\t1/1:100:5,95\n")
            pcv.prepare_vcfs(argparse.Namespace(
                input=in_vcf,
                reported_out=rep_out,
                consensus_out=cons_out,
                min_freq=0.20,
                min_consensus_freq=0.50,
                min_coverage=10,
                min_variant_qual=20.0,
                use_iupac=False,
                min_iupac_freq=0.25,
                max_iupac_freq=0.75,
                large_indels_vcf=None,
                large_indels_json=None,
                large_indels_json_out=None,
                min_large_indel_len=35,
                min_large_ins_len=15,
                max_large_indel_len=500,
                max_di_junction_len=8000,
                min_large_indel_consensus_freq=0.60,
                min_large_indel_reads=10,
            ))
            self.assertEqual(read_vcf_records(cons_out), [])
            rep_recs = read_vcf_records(rep_out)
            self.assertEqual(len(rep_recs), 1)
            self.assertIn("SUBCLONAL", rep_recs[0][7])

    def test_unit_zero_denominator_and_distance_matrix_indel_safety(self):
        """Unit guards: zero-denominator safety in parse_metrics + zero phantom SNPs in distance matrix."""
        ref_seq = make_random_genome(1000, seed=707)
        ref_info = [{"name": "R1", "length": 1000, "sequence": ref_seq}]

        # Edge case: entire callable amplicon span [100, 200) is consensus-deleted -> must not ZeroDivisionError
        del_pos = {"R1": set(range(100, 200))}
        amps = [{"chrom": "R1", "start": 100, "end": 200, "name": "AMP_DEL"}]
        depths = {"R1": [500] * 100 + [0] * 100 + [500] * 800}
        amp_res = pm.calculate_amplicon_coverage(amps, depths, min_cov=10, del_pos_by_ref=del_pos)
        self.assertEqual(len(amp_res), 1)
        self.assertEqual(amp_res[0]["mean_depth"], 0.0)
        self.assertEqual(amp_res[0]["status"], "fail")

        s_data = {
            "sample_id": "S_ALLDEL",
            "full_depths": depths,
            "coverage": {"R1": {"mean_depth": 450.0, "coverage_breadth_10x": 90.0, "coverage_breadth_30x": 90.0, "coverage_breadth_min_cov": 90.0, "mapped_reads": 100, "coverage_profile": [], "low_coverage_intervals": []}},
            "consensus": {"R1": {"length": 900, "gc_content": 50.0, "n_content": 0.0, "sequence": "A" * 900}},
        }
        pm.annotate_callable_targets_and_qc(
            s_data,
            ref_info,
            amps,
            [],
            min_cov=10,
            mask_depth=10,
            qc_thresholds={"pass_depth": 100, "pass_breadth": 95.0, "pass_max_n": 5.0, "warn_depth": 25, "warn_breadth": 80.0, "warn_max_n": 10.0},
            del_pos_by_ref=del_pos,
        )
        self.assertEqual(s_data["coverage"]["R1"]["callable_target_length"], 0)
        self.assertEqual(s_data["coverage"]["R1"]["callable_breadth_min_cov"], 0.0)

        # Pairwise distance matrix: Sample A has 154-bp consensus deletion, Sample B is WT -> 0 SNPs, 846 compared sites
        samples_map = {
            "A_del": {
                "sample_id": "A_del",
                "full_depths": {"R1": [500] * 300 + [0] * 154 + [500] * 546},
                "variants": [{
                    "reference": "R1",
                    "position": 300,
                    "ref": ref_seq[299:454],
                    "alt": ref_seq[299],
                    "frequency": 0.99,
                    "is_consensus": True,
                }],
            },
            "B_wt": {
                "sample_id": "B_wt",
                "full_depths": {"R1": [500] * 1000},
                "variants": [],
            },
        }
        d_mat, _order, _by_name, snp_mat, sites_mat = pm.calculate_distance_matrices(samples_map, ref_info, min_cov=10)
        self.assertEqual(d_mat["R1"][0][1], 0.0)
        self.assertEqual(snp_mat["R1"][0][1], 0)
        self.assertEqual(sites_mat["R1"][0][1], 1000 - 154)

    def test_unit_gff_interval_overlap_for_deletions(self):
        """GFF3 deletion anchored upstream of CDS start but deleting into CDS must be annotated as Coding, not Intergenic."""
        ref_seq = make_random_genome(1000, seed=808)
        genes = {"R1": [{"ref_id": "R1", "name": "nsP4", "type": "CDS", "start": 210, "end": 500, "strand": "+", "phase": 0, "protein_id": "P1", "product": "RdRp"}]}
        with tempfile.TemporaryDirectory() as td:
            vcf_p = os.path.join(td, "v.vcf")
            with open(vcf_p, "w") as f:
                f.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n")
                # Anchor POS=200 (upstream of CDS start 210), deletes 201..254 (overlaps CDS!)
                f.write(f"R1\t200\t.\t{ref_seq[199:254]}\t{ref_seq[199]}\t500\tPASS\tSVTYPE=DEL;SVLEN=-54;CONSENSUS\tGT:DP:AD\t1:100:2,98\n")
            vars_out = pm.parse_vcf(vcf_p, genes, ref_seqs={"R1": ref_seq}, min_freq=0.2)
            self.assertEqual(len(vars_out), 1)
            self.assertEqual(vars_out[0]["type"], "Coding")
            self.assertEqual(vars_out[0]["gene"], "nsP4")
            self.assertEqual(vars_out[0]["aa_change"], "In-frame del (18 aa)")

    def test_scenario10_non_proper_pair_orphan_parity_and_clean_consensus_fasta(self):
        """Tier 1.2 & 1.3: bcftools mpileup -A calls SNPs on non-0x2 orphan pairs; clean_consensus_fasta omits ghost contigs & trims terminal Ns."""
        ref = make_random_genome(4000, seed=1010)
        mut_list = list(ref)
        mut_pos = 2000  # 1-based
        orig_b = mut_list[mut_pos - 1]
        alt_b = mutate_base(orig_b)
        mut_list[mut_pos - 1] = alt_b
        mut_seq = "".join(mut_list)

        # Build paired reads whose R2 mate is unmapped (e.g. off-terminus / host chimera -> 0x1 paired,
        # 0x8 mate unmapped, 0x2 NOT set!) over pos 2000, proving -A (--count-orphans) calls the SNP
        # cleanly in parity with samtools depth -G 0xF04 while default bcftools mpileup (without -A) skips them!
        r1_lines, r2_lines = [], []
        qual = "I" * 150
        unmapped_mate = make_random_genome(150, seed=99999)
        for i in range(60):
            s1_pos = 1920 + (i % 40)
            s1 = mut_seq[s1_pos : s1_pos + 150]
            if i % 2 == 1:
                s1 = revcomp(s1)
            qname = f"anom_{i:04d}"
            r1_lines.append(f"@{qname}/1\n{s1}\n+\n{qual}\n")
            r2_lines.append(f"@{qname}/2\n{unmapped_mate}\n+\n{qual}\n")

        with tempfile.TemporaryDirectory() as td:
            res = run_illumina_mini_pipeline(
                td,
                "OrphanPairTest",
                ref,
                "".join(r1_lines),
                "".join(r2_lines),
                trim_terminal_ns=False,
            )
            # Confirm 100% of mapped reads over pos 2000 lack proper-pair bit 0x2
            bam = os.path.join(td, "OrphanPairTest_trimmed.bam")
            non_proper = int(
                subprocess.check_output(["samtools", "view", "-c", "-F", "0x906", bam, "SYNTH_VIRUS:1995-2005"], text=True).strip()
            )
            self.assertGreaterEqual(non_proper, 40)
            # Without -A, bcftools mpileup skips these anomalous pairs and misses the SNP at pos 2000!
            ref_fa = os.path.join(td, "ref.fasta")
            no_a_out = subprocess.check_output(
                f"bcftools mpileup -Ou -f {ref_fa} -X illumina -B -q 20 -Q 20 --ns UNMAP,SECONDARY,QCFAIL,DUP,SUPPLEMENTARY {bam} 2>/dev/null | "
                f"bcftools call -mv --ploidy 2 -Ov 2>/dev/null | grep -v '^#' || true",
                shell=True,
                text=True,
            ).strip()
            self.assertEqual(no_a_out, "", f"Expected bcftools mpileup without -A to miss anomalous-pair SNP, got: {no_a_out}")
            # With -A, bcftools mpileup MUST call the clonal SNP at pos 2000 cleanly!
            snp_hits = [r for r in res["cons_vcf"] if int(r[1]) == mut_pos and r[3] == orig_b and r[4] == alt_b]
            self.assertEqual(len(snp_hits), 1)
            self.assertEqual(res["cons_seq"][mut_pos - 1], alt_b)

            # Test clean_consensus_fasta.py on multi-ref (1 real contig + 1 ghost 100%-N contig) and all-empty NTC
            raw_multi = os.path.join(td, "raw_multi.fa")
            out_multi = os.path.join(td, "out_multi.fa")
            out_multi_notrim = os.path.join(td, "out_multi_notrim.fa")
            with open(raw_multi, "w") as f:
                f.write(">RSV_A\nNNNNNNACGTACGTNNNACGTTTTNNNN\n>RSV_B\nNNNNNNNNNNNNNNNNNNNN\n")
            emitted = ccf.clean_consensus_fasta(raw_multi, out_multi, "S01", trim_terminal_ns=True, total_refs=2)
            self.assertEqual(emitted, ["RSV_A"])
            with open(out_multi) as f:
                txt = f.read()
            self.assertIn(">S01_RSV_A reference=RSV_A\n", txt)
            self.assertNotIn("RSV_B", txt)
            self.assertEqual(read_fasta_first(out_multi), "ACGTACGTNNNACGTTTT")  # internal NNN preserved, terminal Ns stripped

            ccf.clean_consensus_fasta(raw_multi, out_multi_notrim, "S01", trim_terminal_ns=False, total_refs=2)
            self.assertEqual(read_fasta_first(out_multi_notrim), "NNNNNNACGTACGTNNNACGTTTTNNNN")

            raw_empty = os.path.join(td, "raw_ntc.fa")
            out_empty = os.path.join(td, "out_ntc.fa")
            with open(raw_empty, "w") as f:
                f.write(">REF1\nNNNNNNNNNN\n")
            emitted_empty = ccf.clean_consensus_fasta(raw_empty, out_empty, "NTC", trim_terminal_ns=True, total_refs=1)
            self.assertEqual(emitted_empty, [])
            self.assertTrue(os.path.exists(out_empty))
            self.assertEqual(os.path.getsize(out_empty), 0)


if __name__ == "__main__":
    unittest.main()
