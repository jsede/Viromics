#!/usr/bin/env python3
"""
Viromics metric aggregator, variant consequence annotator, callable-target QC
classifier, pairwise SNP distance engine, and schema validator.
"""

import argparse
import csv
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import urllib.parse
from collections import defaultdict

SCHEMA_VERSION = "2.1.0"

CURATED_CDS_MODELS_CACHE = None
CURATED_CDS_MODELS_PATH = None


def load_curated_models_cached(cds_models_path=None):
    """Load curated CDS frameshift models.

    Explicitly staged paths fail loudly if missing or invalid JSON.
    When invoked without an explicit path (e.g. unit tests), falls back to
    the bundled repository models and respects CURATED_CDS_MODELS_CACHE.
    """
    global CURATED_CDS_MODELS_CACHE

    if cds_models_path is None and CURATED_CDS_MODELS_PATH is None:
        if CURATED_CDS_MODELS_CACHE is not None:
            return CURATED_CDS_MODELS_CACHE

    explicit_path = cds_models_path if cds_models_path is not None else CURATED_CDS_MODELS_PATH
    if explicit_path:
        if not os.path.exists(explicit_path):
            raise FileNotFoundError(f"Curated CDS models file not found: {explicit_path}")
        try:
            with open(explicit_path, "r") as f:
                models = json.load(f)
        except Exception as exc:
            raise ValueError(f"Failed to parse curated CDS models JSON '{explicit_path}': {exc}") from exc
        if not isinstance(models, list):
            raise ValueError(f"Curated CDS models JSON '{explicit_path}' must contain a JSON array.")
        if cds_models_path is None or cds_models_path == CURATED_CDS_MODELS_PATH:
            CURATED_CDS_MODELS_CACHE = models
        return models

    script_dir = os.path.dirname(os.path.abspath(__file__))
    paths = [
        os.path.join(script_dir, "resources", "annotation_models", "cds_models.json"),
        os.path.join(script_dir, "..", "..", "resources", "annotation_models", "cds_models.json"),
        "resources/annotation_models/cds_models.json",
    ]
    for p in paths:
        if os.path.exists(p):
            try:
                with open(p, "r") as f:
                    models = json.load(f)
            except Exception as exc:
                raise ValueError(f"Failed to parse bundled curated CDS models '{p}': {exc}") from exc
            if not isinstance(models, list):
                raise ValueError(f"Bundled curated CDS models '{p}' must contain a JSON array.")
            CURATED_CDS_MODELS_CACHE = models
            return CURATED_CDS_MODELS_CACHE

    CURATED_CDS_MODELS_CACHE = []
    return CURATED_CDS_MODELS_CACHE


def parse_args():
    parser = argparse.ArgumentParser(description="Aggregate NGS run metrics for Viromics Dashboard")
    parser.add_argument("--run-id", required=True, help="Unique identifier for the run")
    parser.add_argument("--fastp", required=True, help="Comma-separated list of fastp/fastplong JSON files")
    parser.add_argument("--bams", required=True, help="Comma-separated list of BAM files")
    parser.add_argument("--vcfs", required=True, help="Comma-separated list of VCF files")
    parser.add_argument("--consensuses", required=True, help="Comma-separated list of consensus FASTA files")
    parser.add_argument("--low-coverage-masks", default=None, help="Optional comma-separated list of *_low_coverage_mask.bed files from CONSENSUS_GEN")
    parser.add_argument("--large-indels", help="Optional comma-separated list of *_large_indels.json files")
    parser.add_argument("--reference", required=True, help="Reference FASTA file")
    parser.add_argument("--gff", help="Optional GFF3 annotation file")
    parser.add_argument("--primers", help="Optional path to primer scheme BED file")
    parser.add_argument("--amplicons-bed", help="Optional path to explicit amplicon coordinates BED file")
    parser.add_argument("--metadata", help="Optional path to sample metadata CSV file")
    parser.add_argument("--cds-models", help="Optional explicit path to curated CDS frameshift JSON models")
    parser.add_argument("--versions", help="Comma-separated list of tool versions YAML files")
    parser.add_argument("--run-config", help="Optional path to resolved Nextflow run_config JSON file")
    parser.add_argument("--min-coverage", type=int, default=10, help="Minimum HQ depth for variant calling & coverage breadth")
    parser.add_argument("--min-freq", type=float, default=0.2, help="Minimum alternative allele frequency for variants")
    parser.add_argument("--min-consensus-depth", type=int, default=None, help="Minimum HQ depth for consensus masking (defaults to --min-coverage)")
    parser.add_argument("--min-consensus-freq", type=float, default=0.50, help="Minimum AF for major/consensus alleles")
    parser.add_argument("--min-map-qual", type=int, default=20, help="Minimum mapping quality (MAPQ) synced with consensus & variant calling")
    parser.add_argument("--min-base-qual", type=int, default=20, help="Minimum base quality (BaseQ) synced with consensus & variant calling")
    parser.add_argument("--qc-pass-depth", type=int, default=100, help="Minimum callable mean depth for QC PASS")
    parser.add_argument("--qc-pass-breadth", type=float, default=95.0, help="Minimum callable breadth (percent) at min_coverage for QC PASS")
    parser.add_argument("--qc-pass-max-n", type=float, default=5.0, help="Maximum internal N rate (percent) for QC PASS")
    parser.add_argument("--qc-warn-depth", type=int, default=25, help="Minimum callable mean depth for QC WARN")
    parser.add_argument("--qc-warn-breadth", type=float, default=80.0, help="Minimum callable breadth (percent) at min_coverage for QC WARN")
    parser.add_argument("--qc-warn-max-n", type=float, default=10.0, help="Maximum internal N rate (percent) for QC WARN")
    parser.add_argument("--ntc-max-breadth", type=float, default=5.0, help="Maximum callable breadth (percent) allowed in negative controls")
    parser.add_argument("--ntc-max-depth", type=float, default=5.0, help="Maximum callable mean depth allowed in negative controls")
    parser.add_argument("--ntc-max-mapped-reads", type=int, default=500, help="Maximum MAPQ-filtered mapped reads allowed in negative controls")
    parser.add_argument("--cohort-dir", default=None, help="Optional directory to emit flat cohort TSV and multi-FASTA deliverables")
    parser.add_argument("--output", default="viromics_run_report.json", help="Output JSON path")
    return parser.parse_args()


def parse_reference(ref_path):
    """Parse all reference sequences from a multi-FASTA file."""
    references = []
    current_name = None
    current_seq = []
    with open(ref_path, "r") as f:
        for line in f:
            if line.startswith(">"):
                if current_name:
                    seq = "".join(current_seq)
                    references.append({
                        "name": current_name,
                        "length": len(seq),
                        "sequence": seq,
                    })
                current_name = line.strip().split()[0][1:]
                current_seq = []
            else:
                current_seq.append(line.strip())
        if current_name:
            seq = "".join(current_seq)
            references.append({
                "name": current_name,
                "length": len(seq),
                "sequence": seq,
            })
    return references


def parse_gff(gff_path):
    """Parse genes and CDS from GFF3 file, grouped by reference sequence ID."""
    features = defaultdict(list)
    if not gff_path or not os.path.exists(gff_path):
        return dict(features)

    with open(gff_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 9:
                continue

            ref_id = parts[0]
            feature_type = parts[2]
            if feature_type in ["gene", "CDS", "exon"]:
                start = int(parts[3])
                end = int(parts[4])
                strand = parts[6]

                phase = 0
                if feature_type == "CDS" and len(parts) >= 8:
                    phase_col = parts[7].strip()
                    if phase_col in [".", "", "null"]:
                        phase = 0
                    elif phase_col in ["0", "1", "2"]:
                        phase = int(phase_col)
                    else:
                        phase = -1  # Invalid phase

                attrs = {}
                for attr in parts[8].split(";"):
                    if not attr.strip():
                        continue
                    if "=" in attr:
                        k, v = attr.split("=", 1)
                        attrs[k.strip()] = urllib.parse.unquote(v.strip())

                name = attrs.get("gene", attrs.get("Name", attrs.get("ID", "Unknown")))
                product = attrs.get("product", "")

                features[ref_id].append({
                    "ref_id": ref_id,
                    "name": name,
                    "type": feature_type,
                    "start": start,
                    "end": end,
                    "strand": strand,
                    "phase": phase,
                    "product": product,
                    "id": attrs.get("ID", ""),
                    "parent": attrs.get("Parent", ""),
                    "gene": attrs.get("gene", ""),
                    "feature_name": attrs.get("Name", ""),
                    "locus_tag": attrs.get("locus_tag", ""),
                    "protein_id": attrs.get("protein_id", ""),
                    "transcript_id": attrs.get("transcript_id", ""),
                    "exception": attrs.get("exception", ""),
                    "note": attrs.get("Note", ""),
                    "transl_except": attrs.get("transl_except", ""),
                    "attributes": attrs,
                })

    # Hierarchical filtering per reference: CDS > gene > exon to prevent duplication clutter
    sorted_genes = {}
    for ref_id, f_list in features.items():
        cds_features = [f for f in f_list if f["type"] == "CDS"]
        if cds_features:
            selected = cds_features
        else:
            gene_features = [f for f in f_list if f["type"] == "gene"]
            selected = gene_features if gene_features else f_list

        cds_only = [f for f in selected if f["type"] == "CDS"]
        non_cds_only = [f for f in selected if f["type"] != "CDS"]

        cds_groups = defaultdict(list)
        ungrouped_count = 0
        for f in cds_only:
            attrs = f["attributes"]
            grouping_key = None
            for key in ["protein_id", "transcript_id", "ID", "Parent", "locus_tag"]:
                val = attrs.get(key, "").strip()
                if val and val.lower() != "unknown":
                    grouping_key = val
                    break

            if not grouping_key:
                ungrouped_count += 1
                grouping_key = f"__ungrouped_cds_{ungrouped_count}__"

            f["grouping_key"] = grouping_key
            cds_groups[(f["strand"], grouping_key)].append(f)

        groups_list = []
        for (strand, _gkey), group_feats in cds_groups.items():
            # Sort CDS parts in biological coding order:
            # + strand: ascending start, then ascending end
            # - strand: descending start, then descending end
            if strand == "+":
                group_feats.sort(key=lambda x: (x["start"], x["end"]))
            else:
                group_feats.sort(key=lambda x: (-x["start"], -x["end"]))

            distinct_intervals = {(f["start"], f["end"]) for f in group_feats}
            is_multi = len(group_feats) >= 2 and len(distinct_intervals) >= 2

            has_fs = False
            has_te = False
            for f in group_feats:
                exc_val = " ".join(f.get("exception", "").lower().replace("_", " ").split())
                note_val = " ".join(f.get("note", "").lower().replace("_", " ").split())
                if (
                    "programmed ribosomal frameshift" in exc_val
                    or "ribosomal slippage" in exc_val
                    or "frameshift" in exc_val
                    or "programmed ribosomal frameshift" in note_val
                    or "ribosomal slippage" in note_val
                    or "frameshift" in note_val
                ):
                    has_fs = True
                if f.get("transl_except", "").strip():
                    has_te = True

            if has_fs:
                exception_status = "unsupported_programmed_frameshift"
            elif has_te:
                exception_status = "unsupported_translation_exception"
            else:
                exception_status = None

            requires_curated = exception_status == "unsupported_programmed_frameshift"

            for f in group_feats:
                f["multi_part"] = is_multi
                f["translation_exception_status"] = exception_status
                f["requires_curated_model"] = requires_curated

            groups_list.append(group_feats)

        for f in non_cds_only:
            f["multi_part"] = False
            f["translation_exception_status"] = None
            f["requires_curated_model"] = False
            f["grouping_key"] = None
            groups_list.append([f])

        groups_list.sort(key=lambda g: min(f["start"] for f in g))
        sorted_genes[ref_id] = [f for g in groups_list for f in g]

    return sorted_genes


def parse_fastp(fastp_path):
    """Parse quality stats from fastp (Illumina) or fastplong (ONT) JSON report."""
    if not os.path.exists(fastp_path):
        raise FileNotFoundError(f"QC JSON report not found: {fastp_path}")

    try:
        with open(fastp_path, "r") as f:
            data = json.load(f)
    except Exception as exc:
        raise ValueError(f"Failed to parse QC JSON '{fastp_path}': {exc}") from exc

    if not isinstance(data, dict) or "summary" not in data:
        raise ValueError(f"QC JSON '{fastp_path}' is missing required 'summary' block.")

    summary = data.get("summary", {}) or {}
    before = summary.get("before_filtering", {}) or {}
    after = summary.get("after_filtering", {}) or {}

    def _opt_float(val, ndigits=6):
        if val is None:
            return None
        return round(float(val), ndigits)

    # fastp emits duplication at top-level data["duplication"]["rate"];
    # fastplong omits duplication completely -> preserve as None (null in JSON).
    dup_rate = None
    top_dup = data.get("duplication")
    if isinstance(top_dup, dict) and top_dup.get("rate") is not None:
        dup_rate = round(float(top_dup["rate"]), 6)
    else:
        sum_dup = summary.get("duplication")
        if isinstance(sum_dup, dict) and sum_dup.get("rate") is not None:
            dup_rate = round(float(sum_dup["rate"]), 6)

    q30_raw = _opt_float(before.get("q30_rate"))
    q30_trimmed = _opt_float(after.get("q30_rate"))

    mean_len_raw = before.get("read_mean_length", before.get("read1_mean_length"))
    mean_len_trimmed = after.get("read_mean_length", after.get("read1_mean_length"))

    return {
        "raw_reads": int(before.get("total_reads", 0)),
        "raw_bases": int(before.get("total_bases", 0)),
        "trimmed_reads": int(after.get("total_reads", 0)),
        "trimmed_bases": int(after.get("total_bases", 0)),
        "q30_rate_raw": q30_raw,
        "q30_rate_trimmed": q30_trimmed,
        "duplication_rate": dup_rate,
        "mean_read_length_raw": _opt_float(mean_len_raw, 2),
        "mean_read_length_trimmed": _opt_float(mean_len_trimmed, 2),
    }


def compute_low_coverage_intervals(ref_depths, threshold, excluded_0b_indices=None, masked_0b_indices=None):
    """Return 1-based inclusive [start, end] intervals where depth < threshold or consensus-masked (excluding consensus-deleted bases)."""
    intervals = []
    in_run = False
    run_start = None
    excl = excluded_0b_indices or ()
    masked = masked_0b_indices or ()
    for idx, depth in enumerate(ref_depths):
        is_low = ((depth < threshold) or (idx in masked)) and (idx not in excl)
        if is_low:
            if not in_run:
                run_start = idx + 1
                in_run = True
        else:
            if in_run:
                intervals.append([run_start, idx])
                in_run = False
    if in_run:
        intervals.append([run_start, len(ref_depths)])
    return intervals


def parse_bed_0b_positions(bed_path, ref_lengths):
    """Parse a 0-based half-open BED file into dict[ref_name] -> set of 0-based reference indices."""
    masked = {r: set() for r in ref_lengths}
    if not bed_path or not os.path.exists(bed_path):
        return masked
    with open(bed_path, "r") as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            if chrom not in masked:
                continue
            try:
                s0 = max(0, int(parts[1]))
                e0 = min(ref_lengths[chrom], int(parts[2]))
            except ValueError:
                continue
            if e0 > s0:
                masked[chrom].update(range(s0, e0))
    return masked


def calculate_coverage(
    bam_path,
    ref_lengths,
    num_bins=500,
    min_cov=10,
    min_consensus_depth=None,
    min_map_qual=20,
    min_base_qual=20,
):
    """Calculate depth of coverage synced with CONSENSUS_GEN/VARIANT_CALL filters."""
    results = {}
    mask_depth = min_consensus_depth if min_consensus_depth is not None else min_cov

    depths = {ref_name: [0] * ref_len for ref_name, ref_len in ref_lengths.items()}
    mapped_reads = {ref_name: 0 for ref_name in ref_lengths}

    # Count primary alignments passing MAPQ filter per contig (exclude unmapped, secondary, supplementary: 0x904 = 2308)
    for ref_name in ref_lengths:
        cmd = ["samtools", "view", "-c", "-F", "2308", "-q", str(min_map_qual), bam_path, ref_name]
        result = subprocess.run(cmd, capture_output=True, text=True, check=True)
        mapped_reads[ref_name] = int(result.stdout.strip() or "0")

    # Depth synced with CONSENSUS_GEN: -aa (all positions), -J (count deletion-spanning reads), -Q MAPQ, -q BaseQ, -G 0xF04
    depth_cmd = [
        "samtools",
        "depth",
        "-aa",
        "-J",
        "-s",
        "-Q",
        str(min_map_qual),
        "-q",
        str(min_base_qual),
        "-G",
        "0xF04",
        bam_path,
    ]
    depth_result = subprocess.run(depth_cmd, capture_output=True, text=True, check=True)
    for line in depth_result.stdout.splitlines():
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) >= 3:
            ref_name = parts[0]
            pos = int(parts[1]) - 1
            depth = int(parts[2])
            if ref_name in depths:
                ref_len = ref_lengths[ref_name]
                if 0 <= pos < ref_len:
                    depths[ref_name][pos] = depth

    for ref_name, ref_len in ref_lengths.items():
        ref_depths = depths[ref_name]
        mean_depth = sum(ref_depths) / ref_len if ref_len > 0 else 0.0
        cov_10x = sum(1 for d in ref_depths if d >= 10) / ref_len if ref_len > 0 else 0.0
        cov_30x = sum(1 for d in ref_depths if d >= 30) / ref_len if ref_len > 0 else 0.0
        cov_min_cov = sum(1 for d in ref_depths if d >= min_cov) / ref_len if ref_len > 0 else 0.0

        bin_size = max(1, ref_len // num_bins)
        downsampled_depths = []
        for i in range(0, ref_len, bin_size):
            chunk = ref_depths[i : i + bin_size]
            avg_depth = round(sum(chunk) / len(chunk)) if chunk else 0
            downsampled_depths.append({
                "pos": i + 1,
                "depth": avg_depth,
            })

        results[ref_name] = {
            "mean_depth": round(mean_depth, 2),
            "coverage_breadth_10x": round(cov_10x * 100, 2),
            "coverage_breadth_30x": round(cov_30x * 100, 2),
            "coverage_breadth_min_cov": round(cov_min_cov * 100, 2),
            "mapped_reads": mapped_reads[ref_name],
            "coverage_profile": downsampled_depths,
            "low_coverage_intervals": compute_low_coverage_intervals(ref_depths, mask_depth),
        }
    return results, depths


GENETIC_CODE = {
    "ATA": "I", "ATC": "I", "ATT": "I", "ATG": "M",
    "ACA": "T", "ACC": "T", "ACG": "T", "ACT": "T",
    "AAC": "N", "AAT": "N", "AAA": "K", "AAG": "K",
    "AGC": "S", "AGT": "S", "AGA": "R", "AGG": "R",
    "CTA": "L", "CTC": "L", "CTG": "L", "CTT": "L",
    "CCA": "P", "CCC": "P", "CCG": "P", "CCT": "P",
    "CAC": "H", "CAT": "H", "CAA": "Q", "CAG": "Q",
    "CGA": "R", "CGC": "R", "CGG": "R", "CGT": "R",
    "GTA": "V", "GTC": "V", "GTG": "V", "GTT": "V",
    "GCA": "A", "GCC": "A", "GCG": "A", "GCT": "A",
    "GAC": "D", "GAT": "D", "GAA": "E", "GAG": "E",
    "GGA": "G", "GGC": "G", "GGG": "G", "GGT": "G",
    "TCA": "S", "TCC": "S", "TCG": "S", "TCT": "S",
    "TTC": "F", "TTT": "F", "TTA": "L", "TTG": "L",
    "TAC": "Y", "TAT": "Y", "TAA": "*", "TAG": "*",
    "TGC": "C", "TGT": "C", "TGA": "*", "TGG": "W",
}

COMPLEMENT = {
    "A": "T", "T": "A", "C": "G", "G": "C",
    "a": "t", "t": "a", "c": "g", "g": "c",
    "N": "N", "n": "n",
}


def _classify_snp_effect(wt_aa, mut_aa):
    if wt_aa == mut_aa:
        return "synonymous"
    if mut_aa == "*":
        return "nonsense"
    if wt_aa == "*":
        return "stop_lost"
    return "missense"


def find_matching_model(ref_id, gene, models):
    """Find a curated CDS frameshift model matching reference, strand, feature identifiers, and exception status."""
    if not models:
        return None
    ref_str = ref_id or ""
    for model in models:
        ref_exact = model.get("reference")
        ref_aliases = model.get("reference_aliases", []) or []
        ref_patterns = model.get("reference_patterns", []) or []

        if ref_exact or ref_aliases or ref_patterns:
            matched_ref = False
            if ref_exact and ref_str == ref_exact:
                matched_ref = True
            elif ref_str in ref_aliases:
                matched_ref = True
            else:
                for pat in ref_patterns:
                    if re.search(pat, ref_str):
                        matched_ref = True
                        break
            if not matched_ref:
                continue

        model_strand = model.get("strand")
        if model_strand and model_strand != gene.get("strand"):
            continue

        feature_names = model.get("feature_names", [])
        products = model.get("products", [])
        prot_id = gene.get("protein_id", "")
        candidate_names = {
            gene.get("name"),
            gene.get("id"),
            gene.get("gene"),
            gene.get("feature_name"),
            prot_id,
            f"cds-{prot_id}" if prot_id else None,
        }
        name_match = any(n in feature_names for n in candidate_names if n) or (gene.get("product") in products)
        if not name_match:
            continue

        model_status = model.get("translation_exception_status")
        if model_status and model_status != gene.get("translation_exception_status"):
            continue

        return model
    return None


def run_curated_aa_annotation(pos, ref, alt, model, ref_seq):
    """Translate a SNP across curated CDS intervals supporting programmed -1/+1 frameshifts on + and - strands."""
    if not ref_seq:
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_reference_mismatch"}

    motif = model.get("motif_check")
    if isinstance(motif, dict):
        m_start = motif.get("start")
        m_end = motif.get("end")
        m_seq = motif.get("sequence", "")
        if (
            m_start is None
            or m_end is None
            or m_start < 1
            or m_end > len(ref_seq)
            or m_start > m_end
            or ref_seq[m_start - 1 : m_end].upper() != m_seq.upper()
        ):
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_reference_mismatch"}

    strand = model.get("strand", "+")
    cds_bases = []
    cds_positions = []
    prev_start = None
    prev_end = None

    for intv in model.get("intervals", []):
        start = intv.get("start")
        end = intv.get("end")
        phase = intv.get("phase", 0)
        frame_offset = intv.get("frame_offset", 0)

        if start is None or end is None or start < 1 or end > len(ref_seq) or start > end:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_reference_mismatch"}

        if frame_offset not in [-1, 0, 1]:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}

        if strand == "+":
            intv_pos = list(range(start, end + 1))
            intv_seq = list(ref_seq[start - 1 : end])
            if prev_end is not None and frame_offset == -1:
                if start == prev_end + 1:
                    # Adjacent intervals with programmed -1 frameshift: re-read prev_end base
                    intv_pos = [prev_end] + intv_pos
                    intv_seq = [ref_seq[prev_end - 1]] + intv_seq
                elif start > prev_end + 1:
                    return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}
            elif prev_end is not None and frame_offset == 1:
                if start == prev_end + 1:
                    # Adjacent intervals with programmed +1 frameshift: skip 1 base at interval start
                    if not intv_seq:
                        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}
                    intv_pos = intv_pos[1:]
                    intv_seq = intv_seq[1:]
                elif start == prev_end + 2:
                    # Explicit 1 bp genomic gap between intervals encodes +1 shift cleanly
                    pass
                else:
                    return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}
        else:
            intv_pos = list(range(end, start - 1, -1))
            raw_seq = ref_seq[start - 1 : end]
            intv_seq = [COMPLEMENT.get(b, b) for b in reversed(raw_seq)]
            if prev_start is not None and frame_offset == -1:
                if end == prev_start - 1:
                    # Adjacent - strand intervals in descending coding order: re-read prev_start base
                    intv_pos = [prev_start] + intv_pos
                    intv_seq = [COMPLEMENT.get(ref_seq[prev_start - 1], "N")] + intv_seq
                elif end < prev_start - 1:
                    return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}
            elif prev_start is not None and frame_offset == 1:
                if end == prev_start - 1:
                    if not intv_seq:
                        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}
                    intv_pos = intv_pos[1:]
                    intv_seq = intv_seq[1:]
                elif end == prev_start - 2:
                    pass
                else:
                    return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}

        prev_start = start
        prev_end = end

        if phase < 0 or phase > len(intv_seq):
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}

        intv_seq = intv_seq[phase:]
        intv_pos = intv_pos[phase:]

        cds_bases.extend(intv_seq)
        cds_positions.extend(intv_pos)

    cds_sequence = "".join(cds_bases)

    matching_indices = [i for i, p in enumerate(cds_positions) if p == pos]
    if not matching_indices:
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_position_out_of_bounds"}

    aa_changes = []
    effects = []
    mut_base = alt if strand == "+" else COMPLEMENT.get(alt, alt)

    for cds_idx in matching_indices:
        codon_start_idx = (cds_idx // 3) * 3
        codon_offset = cds_idx % 3

        if codon_start_idx < 0 or codon_start_idx + 3 > len(cds_sequence):
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_codon_incomplete"}

        wt_codon = cds_sequence[codon_start_idx : codon_start_idx + 3]
        if len(wt_codon) != 3:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_codon_incomplete"}

        mut_codon_list = list(wt_codon)
        mut_codon_list[codon_offset] = mut_base
        mut_codon = "".join(mut_codon_list)

        wt_aa = GENETIC_CODE.get(wt_codon.upper(), "?")
        mut_aa = GENETIC_CODE.get(mut_codon.upper(), "?")
        aa_pos = (cds_idx // 3) + 1

        if wt_aa == "?" or mut_aa == "?":
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}

        effects.append(_classify_snp_effect(wt_aa, mut_aa))
        if wt_aa == mut_aa:
            aa_changes.append(f"{wt_aa}{aa_pos}{mut_aa} (syn)")
        else:
            aa_changes.append(f"{wt_aa}{aa_pos}{mut_aa}")

    if not aa_changes:
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "curated_model_boundary_unsupported"}

    return {"aa_change": "/".join(aa_changes), "effect": "/".join(dict.fromkeys(effects)), "status": None}


def get_aa_change(pos, ref, alt, gene, ref_seq, curated_models=None):
    """Calculate codon-level amino acid change for SNPs and classify coding indels."""
    if gene.get("type") and gene.get("type") != "CDS":
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "non_cds_feature"}

    if len(ref) != len(alt):
        delta = len(alt) - len(ref)
        abs_delta = abs(delta)
        is_inframe = (abs_delta % 3) == 0
        if delta < 0:
            if is_inframe:
                aa_count = abs_delta // 3
                return {"aa_change": f"In-frame del ({aa_count} aa)", "effect": "inframe_deletion", "status": None}
            return {"aa_change": f"Frameshift del (-{abs_delta} bp)", "effect": "frameshift_deletion", "status": None}
        if is_inframe:
            aa_count = abs_delta // 3
            return {"aa_change": f"In-frame ins ({aa_count} aa)", "effect": "inframe_insertion", "status": None}
        return {"aa_change": f"Frameshift ins (+{abs_delta} bp)", "effect": "frameshift_insertion", "status": None}

    if len(ref) > 1:
        return {"aa_change": f"MNP ({len(ref)} bp)", "effect": "mnp", "status": None}

    if not ref_seq:
        return {"aa_change": "", "effect": "unknown", "status": None}

    if gene.get("translation_exception_status"):
        models = curated_models if curated_models is not None else load_curated_models_cached()
        matching_model = find_matching_model(gene.get("ref_id"), gene, models)
        if not matching_model:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": gene["translation_exception_status"]}
        return run_curated_aa_annotation(pos, ref, alt, matching_model, ref_seq)

    phase = gene.get("phase", 0)
    if phase == -1:
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "invalid_phase"}
    if gene.get("multi_part", False):
        return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "unsupported_multipart_cds"}

    g_start = gene["start"]
    g_end = gene["end"]
    strand = gene.get("strand", "+")

    if not (g_start <= pos <= g_end):
        return {"aa_change": "", "effect": "unknown", "status": None}

    if strand == "+":
        # GFF3 spec: phase (0,1,2) is the number of bases to skip at the 5' start of the CDS feature
        rel_offset = (pos - g_start) - phase
        if rel_offset < 0:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}
        codon_index = rel_offset // 3
        codon_offset = rel_offset % 3
        codon_start_1b = g_start + phase + codon_index * 3
        codon_end_1b = codon_start_1b + 2

        if codon_start_1b < g_start or codon_end_1b > g_end or codon_start_1b < 1 or codon_end_1b > len(ref_seq):
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}

        wt_codon = ref_seq[codon_start_1b - 1 : codon_end_1b]
        if len(wt_codon) != 3:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}

        mut_codon_list = list(wt_codon)
        mut_codon_list[codon_offset] = alt
        mut_codon = "".join(mut_codon_list)
    else:
        # Negative-strand GFF3: CDS starts at g_end (5' coding) and proceeds toward g_start
        rel_offset = (g_end - pos) - phase
        if rel_offset < 0:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}
        codon_index = rel_offset // 3
        codon_offset = rel_offset % 3
        codon_hi_1b = g_end - phase - codon_index * 3
        codon_lo_1b = codon_hi_1b - 2

        if codon_lo_1b < g_start or codon_hi_1b > g_end or codon_lo_1b < 1 or codon_hi_1b > len(ref_seq):
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}

        genomic_codon = ref_seq[codon_lo_1b - 1 : codon_hi_1b]
        if len(genomic_codon) != 3:
            return {"aa_change": "AA annotation unavailable", "effect": "unknown", "status": "incomplete_partial_codon"}

        wt_codon = "".join(COMPLEMENT.get(b, b) for b in reversed(genomic_codon))
        mut_codon_list = list(wt_codon)
        mut_codon_list[codon_offset] = COMPLEMENT.get(alt, alt)
        mut_codon = "".join(mut_codon_list)

    wt_aa = GENETIC_CODE.get(wt_codon.upper(), "?")
    mut_aa = GENETIC_CODE.get(mut_codon.upper(), "?")
    aa_pos = codon_index + 1

    if wt_aa == "?" or mut_aa == "?":
        return {"aa_change": "", "effect": "unknown", "status": None}

    effect = _classify_snp_effect(wt_aa, mut_aa)
    if wt_aa == mut_aa:
        return {"aa_change": f"{wt_aa}{aa_pos}{mut_aa} (syn)", "effect": effect, "status": None}
    return {"aa_change": f"{wt_aa}{aa_pos}{mut_aa}", "effect": effect, "status": None}


def _extract_vcf_dp_and_af(parts, info):
    """Extract (dp, af) from FORMAT/AD+DP first, then INFO/DP4, then INFO/DP+VAF/AF. Never fabricates 100 or 1.0."""
    if len(parts) >= 10 and parts[8]:
        fmt_keys = parts[8].split(":")
        smp_vals = parts[9].split(":")
        fmt_map = dict(zip(fmt_keys, smp_vals))
        ad_str = fmt_map.get("AD")
        dp_str = fmt_map.get("DP")
        if ad_str and ad_str != ".":
            try:
                ad_vals = [int(x) for x in ad_str.split(",")]
                if len(ad_vals) >= 2:
                    alt_ad = ad_vals[1]
                    if dp_str and dp_str != ".":
                        dp = int(dp_str)
                    else:
                        dp = sum(ad_vals)
                    af = (alt_ad / dp) if dp > 0 else 0.0
                    return dp, af
            except ValueError:
                pass

    if "DP4" in info and isinstance(info["DP4"], str):
        try:
            dp4 = [int(x) for x in info["DP4"].split(",")]
            if len(dp4) == 4:
                ref_cnt = dp4[0] + dp4[1]
                alt_cnt = dp4[2] + dp4[3]
                dp = ref_cnt + alt_cnt
                af = (alt_cnt / dp) if dp > 0 else 0.0
                return dp, af
        except ValueError:
            pass

    dp = 0
    if "DP" in info and isinstance(info["DP"], str) and info["DP"] != ".":
        try:
            dp = int(info["DP"])
        except ValueError:
            dp = 0

    af = 0.0
    for af_key in ("VAF", "AF"):
        if af_key in info and isinstance(info[af_key], str) and info[af_key] != ".":
            try:
                af = float(info[af_key].split(",")[0])
                break
            except ValueError:
                pass

    return dp, af


def _get_feature_display_name(gene):
    """Disambiguate shared gene=ORF1ab vs product=ORF1a polyprotein labels cleanly."""
    name = gene.get("name", "Unknown")
    product = (gene.get("product") or "").lower()
    if name == "ORF1ab" and "orf1a polyprotein" in product:
        return "ORF1a"
    return name


def parse_vcf(
    vcf_path,
    genes_annotation,
    ref_seqs=None,
    min_freq=0.2,
    min_consensus_freq=0.50,
    curated_models=None,
):
    """Parse VCF file, enforce FILTER, compute FORMAT AD/DP AF, and emit structured coding consequences."""
    variants = []
    if not os.path.exists(vcf_path):
        return variants

    with open(vcf_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue

            filt = parts[6].strip()
            if filt not in ("PASS", "."):
                continue

            ref_chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            if alt == ".":
                continue
            if "," in alt:
                print(
                    f"Warning: Skipping unsplit multiallelic VCF record at {ref_chrom}:{pos} ({ref}->{alt}) in {vcf_path}",
                    file=sys.stderr,
                )
                continue

            if parts[5] != ".":
                try:
                    raw_q = float(parts[5])
                    qual = round(raw_q, 1) if math.isfinite(raw_q) else None
                except ValueError:
                    qual = None
            else:
                qual = None

            info_str = parts[7]
            info = {}
            for item in info_str.split(";"):
                if not item or item == ".":
                    continue
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v
                else:
                    info[item] = True

            gt_val = None
            if len(parts) >= 10 and parts[8]:
                fmt_map = dict(zip(parts[8].split(":"), parts[9].split(":")))
                raw_gt = fmt_map.get("GT")
                if raw_gt and raw_gt != ".":
                    gt_val = raw_gt

            dp, af = _extract_vcf_dp_and_af(parts, info)
            if dp <= 0 or not math.isfinite(af) or af < min_freq:
                continue

            if "CONSENSUS" in info:
                is_consensus = True
            elif "SUBCLONAL" in info:
                is_consensus = False
            else:
                is_consensus = af >= min_consensus_freq

            is_iupac_mixed = bool(info.get("IUPAC_MIXED")) or (
                bool(is_consensus)
                and ("CONSENSUS" in info)
                and len(ref) == 1
                and len(alt) == 1
                and gt_val in ("0/1", "1/0", "1/2", "2/1", "0|1", "1|0", "1|2", "2|1")
            )

            ref_genes = genes_annotation.get(ref_chrom, [])
            is_del = len(ref) > len(alt)
            del_len = (len(ref) - len(alt)) if is_del else 0
            del_start = (pos + len(alt)) if is_del else pos
            del_end = (pos + len(ref) - 1) if is_del else pos
            if is_del:
                raw_matching = [
                    g for g in ref_genes
                    if g["type"] in ["gene", "CDS"] and g["start"] <= del_end and g["end"] >= del_start
                ]
            else:
                raw_matching = [g for g in ref_genes if g["type"] in ["gene", "CDS"] and g["start"] <= pos <= g["end"]]

            # Deduplicate multi-interval CDS parts sharing the same grouping_key/protein so
            # overlapping curated features (e.g. SARS-CoV-2 ORF1ab interval 1 & 2) are annotated once
            seen_features = set()
            matching_genes = []
            for g in raw_matching:
                dedup_key = (
                    g.get("grouping_key") or g.get("protein_id") or g.get("id") or g.get("name"),
                    g.get("strand"),
                )
                if dedup_key not in seen_features:
                    seen_features.add(dedup_key)
                    matching_genes.append(g)

            consequences = []
            if not matching_genes:
                effect_gene = "Intergenic"
                effect_type = "Non-coding"
                aa_change = ""
                status = None
            else:
                effect_type = "Coding"
                gene_labels = []
                resolved_aa = []
                unavailable_statuses = []

                for gene in matching_genes:
                    label = _get_feature_display_name(gene)
                    if label not in gene_labels:
                        gene_labels.append(label)

                    if ref_seqs:
                        res = get_aa_change(
                            pos,
                            ref,
                            alt,
                            gene,
                            ref_seqs.get(ref_chrom, ""),
                            curated_models=curated_models,
                        )
                    else:
                        res = {"aa_change": "", "effect": "unknown", "status": None}

                    consequences.append({
                        "gene": label,
                        "protein_id": gene.get("protein_id") or None,
                        "product": gene.get("product") or None,
                        "aa_change": res["aa_change"],
                        "effect": res.get("effect", "unknown"),
                        "status": res["status"],
                    })

                    if res["aa_change"] and res["aa_change"] != "AA annotation unavailable":
                        if res["aa_change"] not in resolved_aa:
                            resolved_aa.append(res["aa_change"])
                    if res["status"] and res["status"] not in unavailable_statuses:
                        unavailable_statuses.append(res["status"])

                effect_gene = "/".join(gene_labels)
                if resolved_aa:
                    aa_change = "/".join(resolved_aa)
                    status = None
                elif any(c["aa_change"] == "AA annotation unavailable" for c in consequences):
                    aa_change = "AA annotation unavailable"
                    status = unavailable_statuses[0] if unavailable_statuses else None
                else:
                    aa_change = ""
                    status = unavailable_statuses[0] if unavailable_statuses else None

            var_dict = {
                "reference": ref_chrom,
                "position": pos,
                "ref": ref,
                "alt": alt,
                "quality": qual,
                "depth": int(dp),
                "frequency": round(af, 4),
                "is_consensus": bool(is_consensus),
                "gene": effect_gene,
                "type": effect_type,
                "aa_change": aa_change,
                "consequences": consequences,
            }
            if is_del and (del_len >= 10 or "SVTYPE" in info):
                var_dict["sv_type"] = info.get("SVTYPE", "DEL") if isinstance(info.get("SVTYPE"), str) else "DEL"
                var_dict["sv_len"] = -del_len
                var_dict["del_start"] = del_start
                var_dict["del_end"] = del_end
            if isinstance(info.get("CALLER"), str):
                var_dict["caller"] = info["CALLER"]
            if gt_val is not None:
                var_dict["genotype"] = gt_val
            if is_iupac_mixed:
                var_dict["iupac_mixed"] = True
            if isinstance(info.get("TLEN_SHIFT"), str):
                try:
                    raw_tlen = float(info["TLEN_SHIFT"])
                    if math.isfinite(raw_tlen):
                        var_dict["tlen_shift"] = raw_tlen
                except ValueError:
                    pass
            if info.get("NEAR_PRIMER"):
                var_dict["near_primer"] = True
            if info.get("AMBIGUOUS_OVERLAPPING_DEL"):
                var_dict["ambiguous_overlap"] = True
            if status:
                var_dict["status"] = status
            variants.append(var_dict)

    return variants


def parse_vcf_di_junctions(vcf_path):
    """Extract FILTER=DI_JUNCTION records from a VCF as a fallback when sidecar JSON is absent."""
    di_list = []
    if not vcf_path or not os.path.exists(vcf_path):
        return di_list
    with open(vcf_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 8:
                continue
            filt = parts[6].strip()
            info = {}
            for item in parts[7].split(";"):
                if not item or item == ".":
                    continue
                if "=" in item:
                    k, v = item.split("=", 1)
                    info[k] = v
                else:
                    info[item] = True
            if filt != "DI_JUNCTION" and "DI_JUNCTION" not in info:
                continue
            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4].split(",")[0]
            del_len = max(0, len(ref) - len(alt))
            if del_len < 1 and isinstance(info.get("SVLEN"), str):
                try:
                    del_len = abs(int(info["SVLEN"]))
                except ValueError:
                    del_len = 0
            if del_len < 1:
                continue
            dp, af = _extract_vcf_dp_and_af(parts, info)
            if not math.isfinite(af):
                af = 0.0
            ad_del = int(info["AD_DEL"]) if isinstance(info.get("AD_DEL"), str) and info["AD_DEL"].isdigit() else int(round(dp * af))
            ad_ref = int(info["AD_REF"]) if isinstance(info.get("AD_REF"), str) and info["AD_REF"].isdigit() else max(0, dp - ad_del)
            tlen_shift = None
            if isinstance(info.get("TLEN_SHIFT"), str):
                try:
                    raw_tlen = float(info["TLEN_SHIFT"])
                    if math.isfinite(raw_tlen):
                        tlen_shift = raw_tlen
                except ValueError:
                    pass
            raw_adf = info.get("SV_ADF") if isinstance(info.get("SV_ADF"), str) else info.get("ADF")
            raw_adr = info.get("SV_ADR") if isinstance(info.get("SV_ADR"), str) else info.get("ADR")
            di_list.append({
                "reference": chrom,
                "position": pos,
                "del_start": pos + len(alt),
                "del_end": pos + len(ref) - 1 if len(ref) > len(alt) else pos + del_len,
                "length": del_len,
                "af": round(af, 4),
                "depth": int(dp),
                "ad_del": ad_del,
                "ad_ref": ad_ref,
                "adf": int(raw_adf) if isinstance(raw_adf, str) and raw_adf.isdigit() else None,
                "adr": int(raw_adr) if isinstance(raw_adr, str) and raw_adr.isdigit() else None,
                "tlen_shift": tlen_shift,
                "caller": info.get("CALLER") if isinstance(info.get("CALLER"), str) else "vcf_di_junction",
                "near_primer": bool(info.get("NEAR_PRIMER")),
                "filter": "DI_JUNCTION",
            })
    return di_list


def parse_consensus(fasta_path, sample_id=None, ref_names=None):
    """Analyze consensus FASTA sequence for all references.

    Supports single-reference clean headers (`>{sample_id} reference={ref_id}` or `>{sample_id}`),
    multi-reference headers (`>{sample_id}_{ref_id}`), and raw contig headers (`>{ref_id}`).
    """
    results = {}
    if not os.path.exists(fasta_path):
        return results

    records = []
    current_header = None
    current_seq = []
    with open(fasta_path, "r") as f:
        for line in f:
            if line.startswith(">"):
                if current_header is not None:
                    records.append((current_header, "".join(current_seq)))
                current_header = line.strip()[1:]
                current_seq = []
            elif line.strip():
                current_seq.append(line.strip().upper())
        if current_header is not None:
            records.append((current_header, "".join(current_seq)))

    ref_name_list = list(ref_names) if ref_names else []
    ref_name_set = set(ref_name_list)

    for header, seq in records:
        tokens = header.split()
        first_tok = tokens[0] if tokens else ""
        ref_name = None
        for tok in tokens[1:]:
            if tok.startswith("reference="):
                ref_name = tok.split("=", 1)[1].strip()
                break
        if not ref_name:
            if ref_name_set and first_tok in ref_name_set:
                ref_name = first_tok
            elif sample_id and first_tok.startswith(sample_id + "_"):
                ref_name = first_tok[len(sample_id) + 1 :]
            elif sample_id and first_tok == sample_id and len(ref_name_list) == 1:
                ref_name = ref_name_list[0]
            else:
                ref_name = first_tok

        length = len(seq)
        g_count = seq.count("G")
        c_count = seq.count("C")
        n_count = seq.count("N")

        gc_rate = (g_count + c_count) / (length - n_count) if (length - n_count) > 0 else 0.0
        n_rate = n_count / length if length > 0 else 0.0

        results[ref_name] = {
            "length": length,
            "gc_content": round(gc_rate * 100, 2),
            "n_content": round(n_rate * 100, 2),
            "sequence": seq,
        }
    return results


def parse_metadata(metadata_path, processed_sample_ids):
    """Parse sample metadata CSV and validate sample IDs."""
    metadata_map = {}
    if not metadata_path or not os.path.exists(metadata_path):
        return metadata_map

    with open(metadata_path, "r", encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        if not reader.fieldnames or "sample_id" not in reader.fieldnames:
            print("Error: Metadata CSV must contain a 'sample_id' column.", file=sys.stderr)
            sys.exit(1)

        for row in reader:
            s_id = row.get("sample_id")
            if not s_id:
                continue
            metadata_map[s_id] = {k: v for k, v in row.items() if k != "sample_id"}

    processed_set = set(processed_sample_ids)
    metadata_set = set(metadata_map.keys())

    unmatched_metadata = metadata_set - processed_set
    if unmatched_metadata:
        print(
            f"Warning: The following sample IDs in the metadata CSV were not processed in the pipeline run: {', '.join(sorted(unmatched_metadata))}",
            file=sys.stderr,
        )

    unmatched_processed = processed_set - metadata_set
    if unmatched_processed:
        print(
            f"Warning: The following processed sample IDs had no matching metadata entries in the CSV: {', '.join(sorted(unmatched_processed))}",
            file=sys.stderr,
        )

    return metadata_map


_PRIMER_STRICT_RE = re.compile(
    r"[-_](LEFT|RIGHT|FORWARD|REVERSE|FWD|REV|F|R|L)(?:[-_](?:alt)?\d+)?$",
    re.IGNORECASE,
)
_PRE_DIR_ALT_RE = re.compile(r"[-_](?:alt)?\d+$", re.IGNORECASE)


def _primer_side(dir_token, strand):
    if strand == "+":
        return "left"
    if strand == "-":
        return "right"
    if dir_token:
        tok = dir_token.upper()
        if tok in ("LEFT", "FORWARD", "FWD", "F", "L"):
            return "left"
        if tok in ("RIGHT", "REVERSE", "REV", "R"):
            return "right"
    return None


def parse_primer_amplicons(primer_bed_path):
    """Pair primers from BED into trimmed insert amplicons [left_end, right_start) (0-based half-open).

    Supports:
      - ARTIC-style post-direction alt indices: nCoV-2019_1_LEFT_1, nCoV-2019_1_LEFT_alt1, -alt2
      - Pre-direction alt indices: RSV_S1_01_LEFT paired with RSV_S1_RIGHT
      - F/R / FORWARD/REVERSE naming: Pan-CoV-F / Pan-CoV-R
    """
    if not primer_bed_path or not os.path.exists(primer_bed_path):
        return []

    raw_groups = defaultdict(lambda: {"left": [], "right": [], "name": None})

    with open(primer_bed_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            name = parts[3].strip()
            strand = parts[5].strip() if len(parts) >= 6 else "."

            match = _PRIMER_STRICT_RE.search(name)
            dir_token = match.group(1) if match else None
            side = _primer_side(dir_token, strand)
            if side is None:
                continue

            prefix = _PRIMER_STRICT_RE.sub("", name)
            bucket = raw_groups[(chrom, prefix)]
            bucket["name"] = prefix
            bucket[side].append((start, end))

    # Pass 2: Reconcile single-sided alt keys like RSV_S1_01_LEFT -> RSV_S1 with RSV_S1_RIGHT
    merged_groups = defaultdict(lambda: {"left": [], "right": [], "name": None})
    one_sided = []
    for key, val in raw_groups.items():
        if val["left"] and val["right"]:
            merged_groups[key]["left"].extend(val["left"])
            merged_groups[key]["right"].extend(val["right"])
            merged_groups[key]["name"] = key[1]
        else:
            one_sided.append((key, val))

    for (chrom, prefix), val in one_sided:
        alt_prefix = _PRE_DIR_ALT_RE.sub("", prefix)
        target_key = (chrom, prefix)
        if alt_prefix != prefix:
            candidate_key = (chrom, alt_prefix)
            if candidate_key in merged_groups or candidate_key in raw_groups:
                target_key = candidate_key
        merged_groups[target_key]["left"].extend(val["left"])
        merged_groups[target_key]["right"].extend(val["right"])
        merged_groups[target_key]["name"] = target_key[1]

    amplicons = []
    for (chrom, prefix), val in merged_groups.items():
        if not val["left"] or not val["right"]:
            continue
        raw_start = min(p[0] for p in val["left"])
        raw_end = max(p[1] for p in val["right"])
        insert_start = max(p[1] for p in val["left"])
        insert_end = min(p[0] for p in val["right"])
        if insert_start >= insert_end:
            # Degenerate zero/negative insert fallback to full amplicon span
            insert_start, insert_end = raw_start, raw_end

        amplicons.append({
            "chrom": chrom,
            "start": insert_start,
            "end": insert_end,
            "raw_start": raw_start,
            "raw_end": raw_end,
            "name": prefix,
        })

    return amplicons


def parse_explicit_amplicons_bed(amplicons_bed_path):
    """Parse explicit amplicon coordinates BED file."""
    amplicons = []
    if not amplicons_bed_path or not os.path.exists(amplicons_bed_path):
        return amplicons
    with open(amplicons_bed_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) >= 4:
                amplicons.append({
                    "chrom": parts[0],
                    "start": int(parts[1]),
                    "end": int(parts[2]),
                    "name": parts[3],
                })
    return amplicons


def _merge_intervals(intervals, max_len):
    """Merge 0-based half-open intervals clamped to [0, max_len)."""
    cleaned = []
    for s, e in intervals:
        cs = max(0, min(max_len, int(s)))
        ce = max(0, min(max_len, int(e)))
        if cs < ce:
            cleaned.append((cs, ce))
    if not cleaned:
        return []
    cleaned.sort()
    merged = [cleaned[0]]
    for cs, ce in cleaned[1:]:
        ps, pe = merged[-1]
        if cs <= pe:
            merged[-1] = (ps, max(pe, ce))
        else:
            merged.append((cs, ce))
    return merged


def collect_consensus_deletion_positions(s_data, ref_lengths):
    """Return dict[ref_name] -> set of 0-based reference indices cleanly deleted in consensus FASTA."""
    del_pos = {r: set() for r in ref_lengths}
    for item in s_data.get("consensus_large_indels", []) or []:
        if str(item.get("svtype", "DEL")).upper() == "INS":
            continue
        rname = item.get("reference")
        if rname not in del_pos:
            continue
        ds = int(item.get("del_start", 0))
        de = int(item.get("del_end", 0))
        rlen = ref_lengths[rname]
        for p1 in range(max(1, ds), min(rlen, de) + 1):
            del_pos[rname].add(p1 - 1)
    for v in s_data.get("variants", []) or []:
        rname = v.get("reference")
        if rname not in del_pos:
            continue
        if v.get("is_consensus") and len(v.get("ref", "")) > len(v.get("alt", "")):
            ds = int(v["position"]) + len(v["alt"])
            de = int(v["position"]) + len(v["ref"]) - 1
            rlen = ref_lengths[rname]
            for p1 in range(max(1, ds), min(rlen, de) + 1):
                del_pos[rname].add(p1 - 1)
    return del_pos


def collect_ambiguous_mask_positions(s_data, ref_lengths):
    """Return dict[ref_name] -> set of 0-based reference indices masked as N due to unresolved/split alleles."""
    ambig_pos = {r: set() for r in ref_lengths}
    for item in s_data.get("ambiguous_mask_intervals", []) or []:
        rname = item.get("reference")
        if rname not in ambig_pos:
            continue
        s1 = int(item.get("start", 0))
        e1 = int(item.get("end", 0))
        rlen = ref_lengths[rname]
        for p1 in range(max(1, s1), min(rlen, e1) + 1):
            ambig_pos[rname].add(p1 - 1)
    return ambig_pos


_NEG_CONTROL_ID_RE = re.compile(
    r"^(?:ntc|blank|neg|water|no[_-]?template)"
    r"|(?:^|[_-]|synth)(?:ntc|blank)(?:$|[-_\d])",
    re.IGNORECASE,
)
_POS_CONTROL_ID_RE = re.compile(
    r"^(?:pos(?:itive)?(?:[_-]?(?:ctrl|control))?|pc)(?:$|[^a-z])"
    r"|^(?:pos(?:ctrl|control)|positive)",
    re.IGNORECASE,
)
# Tokens valid ONLY in dedicated control-polarity columns (control_type, control)
_CTRL_COL_POS_TOKENS = {
    "positive",
    "positive_control",
    "positive control",
    "pos_control",
    "pos control",
    "pos_ctrl",
    "pos ctrl",
    "pos",
    "pc",
}
_CTRL_COL_NEG_TOKENS = {
    "negative",
    "negative_control",
    "negative control",
    "neg_control",
    "neg control",
    "neg_ctrl",
    "neg ctrl",
    "neg",
    "ntc",
    "blank",
    "no_template_control",
    "no template control",
    "no_template",
    "water",
    "water_control",
    "water control",
    "extraction_blank",
    "extraction blank",
    "negative_template_control",
}
# Strict explicit control tokens allowed in general metadata columns (type, sample_type, role, host)
# Deliberately excludes bare 'positive'/'negative' so diagnostic labels like 'PCR positive' or 'RSV-positive' stay clinical.
_GENERAL_POS_CONTROL_TOKENS = {
    "positive_control",
    "positive control",
    "pos_control",
    "pos control",
    "pos_ctrl",
    "pos ctrl",
    "pc",
}
_GENERAL_NEG_CONTROL_TOKENS = {
    "negative_control",
    "negative control",
    "neg_control",
    "neg control",
    "neg_ctrl",
    "neg ctrl",
    "ntc",
    "blank",
    "no_template_control",
    "no template control",
    "no_template",
    "water_control",
    "water control",
    "extraction_blank",
    "extraction blank",
    "negative_template_control",
}
_CLINICAL_META_TOKENS = {"clinical", "patient", "specimen", "sample"}


def classify_sample_control_role(sample_id, metadata=None):
    """Classify sample into 'negative_control', 'positive_control', or 'clinical' with strict semantics.

    Precedence:
      1. Dedicated control columns (`control_type`, `control`): explicit positive overrides generic control;
         explicit negative returns negative_control; explicit false/none returns clinical.
      2. General role columns (`type`, `sample_type`, `role`, `host`): exact explicit control tokens ONLY
         (e.g. `positive_control`, `negative_control`, `ntc`, `blank`, `water_control`; bare 'positive'/'negative'
         substrings such as 'PCR positive' or 'RSV-positive' NEVER trigger control classification).
      3. Explicit clinical labels (`type=clinical`, `sample_type=clinical`, etc.) -> clinical.
      4. Generic `control` marker (`type=control`, `host=Control`, `control=true`): checks positive ID prefix
         first, otherwise defaults to negative_control.
      5. Sample ID pattern matching: explicit positive prefixes (`POS*`/`PosCtrl*`/`PC_*`) vs documented
         negative wildcards (`NTC*`/`BLANK*`/`NEG*`/`WATER*`/`NO_TEMPLATE*`/`SynthNTC`).
    """
    meta = metadata or {}
    meta_lower = {str(k).strip().lower(): str(v).strip().lower() for k, v in meta.items() if v is not None}

    # 1. Dedicated control columns (highest precedence; overrides generic type=control)
    ctrl_type_val = meta_lower.get("control_type", "")
    ctrl_flag = meta_lower.get("control", "")
    if ctrl_type_val in _CTRL_COL_POS_TOKENS or ctrl_flag in _CTRL_COL_POS_TOKENS:
        return "positive_control"
    if ctrl_type_val in _CTRL_COL_NEG_TOKENS or ctrl_flag in _CTRL_COL_NEG_TOKENS:
        return "negative_control"
    if ctrl_flag in {"false", "no", "0", "none"} or ctrl_type_val in {"none", "na", "n/a", "false", "no", "0"}:
        return "clinical"

    # 2. General metadata columns: exact explicit control tokens only (never bare 'positive'/'negative' substrings)
    general_keys = ("type", "sample_type", "role", "host")
    for key in general_keys:
        val = meta_lower.get(key, "")
        if val in _GENERAL_POS_CONTROL_TOKENS:
            return "positive_control"
    for key in general_keys:
        val = meta_lower.get(key, "")
        if val in _GENERAL_NEG_CONTROL_TOKENS or (key == "host" and val == "water"):
            return "negative_control"

    # 3. Explicit clinical designation in role/type columns
    for key in ("control_type", "type", "sample_type", "role"):
        if meta_lower.get(key, "") in _CLINICAL_META_TOKENS:
            return "clinical"

    sid = (sample_id or "").strip()

    # 4. Generic 'control' metadata (type=control, host=Control, control=true)
    has_generic_control = (
        ctrl_flag in {"true", "yes", "1"}
        or any(meta_lower.get(k, "") == "control" for k in ("control_type", "type", "sample_type", "role", "host"))
    )
    if has_generic_control:
        if _POS_CONTROL_ID_RE.search(sid):
            return "positive_control"
        return "negative_control"

    # 5. Sample ID prefix/token matching
    if _POS_CONTROL_ID_RE.search(sid):
        return "positive_control"
    if _NEG_CONTROL_ID_RE.search(sid):
        return "negative_control"
    return "clinical"


def is_negative_control(sample_id, metadata=None):
    """True if sample is classified as a negative / no-template control (NTC)."""
    return classify_sample_control_role(sample_id, metadata) == "negative_control"


def is_positive_control(sample_id, metadata=None):
    """True if sample is classified as a positive control."""
    return classify_sample_control_role(sample_id, metadata) == "positive_control"


def calculate_amplicon_coverage(
    amplicons,
    depths,
    min_cov,
    del_pos_by_ref=None,
    low_cov_mask_by_ref=None,
    ambig_pos_by_ref=None,
):
    """Calculate per-amplicon coverage stats using and-gated pass criteria.

    Observed depth stats (mean/min/median) come from trimmed BAM depths (excluding consensus deletions);
    callable percent_bases_above_threshold also excludes consensus-masked bases (low_coverage_mask.bed
    and ambiguity_mask.bed) so bases masked to 'N' in FASTA never count as callable.
    """
    amplicon_metrics = []
    del_map = del_pos_by_ref or {}
    low_cov_map = low_cov_mask_by_ref or {}
    ambig_map = ambig_pos_by_ref or {}
    for amp in amplicons:
        chrom = amp["chrom"]
        start = amp["start"]
        end = amp["end"]
        name = amp["name"]

        chrom_depths = depths.get(chrom, [])
        if not chrom_depths:
            continue

        clamped_end = min(end, len(chrom_depths))
        del_set = del_map.get(chrom, ())
        low_cov_set = low_cov_map.get(chrom, ())
        ambig_set = ambig_map.get(chrom, ())
        amp_indices = [i for i in range(start, clamped_end) if i not in del_set]
        amp_depths = [chrom_depths[i] for i in amp_indices]
        if not amp_depths:
            # Zero-denominator guard if entire amplicon insert is deleted in consensus
            raw_slice = chrom_depths[start:clamped_end]
            if not raw_slice:
                continue
            amplicon_metrics.append({
                "amplicon_id": name,
                "reference": chrom,
                "start": start + 1,
                "end": clamped_end,
                "mean_depth": 0.0,
                "min_depth": 0,
                "median_depth": 0,
                "percent_bases_above_threshold": 0.0,
                "status": "fail",
            })
            continue

        mean_depth = sum(amp_depths) / len(amp_depths)
        min_depth = min(amp_depths)

        sorted_depths = sorted(amp_depths)
        median_depth = sorted_depths[len(sorted_depths) // 2]

        bases_above = sum(
            1
            for i in amp_indices
            if chrom_depths[i] >= min_cov and i not in low_cov_set and i not in ambig_set
        )
        pct_above = (bases_above / len(amp_depths)) * 100.0

        status = "pass" if (pct_above >= 90.0 and mean_depth >= min_cov) else "fail"

        amplicon_metrics.append({
            "amplicon_id": name,
            "reference": chrom,
            "start": start + 1,
            "end": clamped_end,
            "mean_depth": round(mean_depth, 2),
            "min_depth": min_depth,
            "median_depth": median_depth,
            "percent_bases_above_threshold": round(pct_above, 2),
            "status": status,
        })
    return amplicon_metrics


def parse_and_calculate_amplicons(
    primer_bed_path,
    amplicons_bed_path,
    depths,
    min_cov,
    del_pos_by_ref=None,
    low_cov_mask_by_ref=None,
    ambig_pos_by_ref=None,
):
    """Parse amplicon boundaries (explicit BED preferred for display, else trimmed primer inserts) and compute stats."""
    if amplicons_bed_path and os.path.exists(amplicons_bed_path):
        amplicons = parse_explicit_amplicons_bed(amplicons_bed_path)
        return calculate_amplicon_coverage(
            amplicons,
            depths,
            min_cov,
            del_pos_by_ref=del_pos_by_ref,
            low_cov_mask_by_ref=low_cov_mask_by_ref,
            ambig_pos_by_ref=ambig_pos_by_ref,
        )

    if primer_bed_path and os.path.exists(primer_bed_path):
        amplicons = parse_primer_amplicons(primer_bed_path)
        if not amplicons:
            print(
                "Error: Could not reliably pair primers into amplicons from the primer BED file. Please check naming conventions (e.g. using '_LEFT' / '_RIGHT' or '_F' / '_R' suffixes) or supply an explicit amplicon coordinates file using --amplicons-bed.",
                file=sys.stderr,
            )
            sys.exit(1)
        return calculate_amplicon_coverage(
            amplicons,
            depths,
            min_cov,
            del_pos_by_ref=del_pos_by_ref,
            low_cov_mask_by_ref=low_cov_mask_by_ref,
            ambig_pos_by_ref=ambig_pos_by_ref,
        )

    return []


def classify_contig_qc(mean_depth, breadth, internal_n_rate, qc_thresholds):
    """Classify per-contig QC tier (PASS/WARN/FAIL) with explicit reason codes."""
    pass_dp = qc_thresholds["pass_depth"]
    pass_br = qc_thresholds["pass_breadth"]
    pass_n = qc_thresholds["pass_max_n"]
    warn_dp = qc_thresholds["warn_depth"]
    warn_br = qc_thresholds["warn_breadth"]
    warn_n = qc_thresholds["warn_max_n"]

    if mean_depth >= pass_dp and breadth >= pass_br and internal_n_rate <= pass_n:
        return "PASS", ["meets_all_pass_thresholds"]

    fail_reasons = []
    if mean_depth < warn_dp:
        fail_reasons.append(f"callable_mean_depth_below_warn ({mean_depth:.2f} < {warn_dp})")
    if breadth < warn_br:
        fail_reasons.append(f"callable_breadth_below_warn ({breadth:.2f}% < {warn_br}%)")
    if internal_n_rate > warn_n:
        fail_reasons.append(f"internal_n_rate_above_warn ({internal_n_rate:.2f}% > {warn_n}%)")
    if fail_reasons:
        return "FAIL", fail_reasons

    warn_reasons = []
    if mean_depth < pass_dp:
        warn_reasons.append(f"callable_mean_depth_below_pass ({mean_depth:.2f} < {pass_dp})")
    if breadth < pass_br:
        warn_reasons.append(f"callable_breadth_below_pass ({breadth:.2f}% < {pass_br}%)")
    if internal_n_rate > pass_n:
        warn_reasons.append(f"internal_n_rate_above_pass ({internal_n_rate:.2f}% > {pass_n}%)")
    return "WARN", warn_reasons


def annotate_callable_targets_and_qc(
    s_data,
    ref_info,
    primer_amplicons,
    explicit_amplicons,
    min_cov,
    mask_depth,
    qc_thresholds,
    del_pos_by_ref=None,
    ambig_pos_by_ref=None,
    ntc_thresholds=None,
    low_cov_mask_by_ref=None,
):
    """Compute per-contig callable-target metrics, internal/terminal/ambiguous Ns, and QC tier classifications.

    Observed depth metrics use trimmed-BAM full_depths, while callability (low_coverage_intervals,
    internal_n_count, callable_breadth_min_cov) incorporates the exact post-deletion-subtraction
    consensus low_coverage_mask.bed (from pileup_bam) and ambiguity_mask_intervals so N-masked bases
    never inflate callable breadth even under >100,000x downsampling.
    """
    full_depths = s_data.get("full_depths", {})
    coverage = s_data.get("coverage", {})
    consensus = s_data.get("consensus", {})
    del_map = del_pos_by_ref or {}
    low_cov_map = (
        low_cov_mask_by_ref
        if low_cov_mask_by_ref is not None
        else (s_data.get("low_coverage_mask_positions") or {})
    )
    if ambig_pos_by_ref is not None:
        ambig_map = ambig_pos_by_ref
    elif s_data.get("ambiguous_mask_intervals"):
        ambig_map = collect_ambiguous_mask_positions(s_data, {r["name"]: r["length"] for r in ref_info})
    else:
        ambig_map = {}
    ntc_cfg = ntc_thresholds or {
        "max_breadth": 5.0,
        "max_depth": 5.0,
        "max_mapped_reads": 500,
    }

    primer_by_ref = defaultdict(list)
    for amp in primer_amplicons:
        primer_by_ref[amp["chrom"]].append((amp["start"], amp["end"]))

    explicit_by_ref = defaultdict(list)
    for amp in explicit_amplicons:
        explicit_by_ref[amp["chrom"]].append((amp["start"], amp["end"]))

    best_ref = None
    best_score = (-1.0, -1.0, -1, 1)  # (callable_breadth, callable_mean_depth, mapped_reads, -idx)
    pruned_ambig_intervals = []

    for ref_idx, ref in enumerate(ref_info):
        ref_name = ref["name"]
        ref_len = ref["length"]
        ref_seq = ref["sequence"].upper()
        ref_depths = full_depths.get(ref_name, [0] * ref_len)
        del_set = del_map.get(ref_name, set())
        low_cov_set = low_cov_map.get(ref_name, set())
        ambig_set = ambig_map.get(ref_name, set())

        if primer_by_ref.get(ref_name):
            qc_basis = "primer_bed"
            target_intervals_0b = _merge_intervals(primer_by_ref[ref_name], ref_len)
        elif explicit_by_ref.get(ref_name):
            qc_basis = "amplicons_bed"
            target_intervals_0b = _merge_intervals(explicit_by_ref[ref_name], ref_len)
        else:
            qc_basis = "whole_contig"
            target_intervals_0b = [(0, ref_len)] if ref_len > 0 else []

        target_mask = [False] * ref_len
        for cs, ce in target_intervals_0b:
            for p in range(cs, ce):
                target_mask[p] = True

        # Exclude promoted consensus deletions from callable denominator, low_coverage_intervals, and N counts;
        # lock callable_breadth_min_cov to exact unmasked consensus callability (excluding low_cov_set & ambig_set).
        target_indices = [i for i in range(ref_len) if target_mask[i] and i not in del_set]
        target_depths = [ref_depths[i] for i in target_indices]
        callable_len = len(target_depths)
        if callable_len > 0:
            callable_mean_depth = round(sum(target_depths) / callable_len, 2)
            callable_called = sum(
                1
                for i in target_indices
                if ref_depths[i] >= min_cov and i not in low_cov_set and i not in ambig_set
            )
            callable_breadth = round((callable_called / callable_len) * 100.0, 2)
        else:
            callable_mean_depth = 0.0
            callable_breadth = 0.0

        # Compute masked/N counts on reference coordinates (immune to consensus deletion shifts & terminal-N trimming).
        # Ambiguous high-depth split-allele sites are tracked separately in ambiguous_n_count so they never
        # inflate low_coverage_intervals dropouts while still being counted in consensus internal_n_count.
        internal_n_count = 0
        terminal_n_count = 0
        ambiguous_n_count = 0
        hi_dp_ambig_1b = []
        for i in range(ref_len):
            if i in del_set:
                continue
            is_low_dp = (ref_depths[i] < mask_depth) or (i in low_cov_set)
            is_ambig = i in ambig_set
            is_ref_n = i < len(ref_seq) and ref_seq[i] == "N"
            if is_ambig and not is_low_dp:
                ambiguous_n_count += 1
                hi_dp_ambig_1b.append(i + 1)
            if is_low_dp or is_ambig or is_ref_n:
                if target_mask[i]:
                    internal_n_count += 1
                else:
                    terminal_n_count += 1

        if hi_dp_ambig_1b:
            iv_s = hi_dp_ambig_1b[0]
            iv_e = hi_dp_ambig_1b[0]
            for p1 in hi_dp_ambig_1b[1:]:
                if p1 == iv_e + 1:
                    iv_e = p1
                else:
                    pruned_ambig_intervals.append({"reference": ref_name, "start": iv_s, "end": iv_e})
                    iv_s = iv_e = p1
            pruned_ambig_intervals.append({"reference": ref_name, "start": iv_s, "end": iv_e})

        internal_n_rate = round((internal_n_count / callable_len) * 100.0, 2) if callable_len > 0 else 0.0

        qc_status, qc_reasons = classify_contig_qc(
            callable_mean_depth,
            callable_breadth,
            internal_n_rate,
            qc_thresholds,
        )

        mapped_reads_ref = 0
        if ref_name in coverage:
            mapped_reads_ref = int(coverage[ref_name].get("mapped_reads", 0))
            if del_set or low_cov_set or ambig_set:
                whole_indices = [i for i in range(ref_len) if i not in del_set]
                whole_depths = [ref_depths[i] for i in whole_indices]
                whole_len = len(whole_depths)
                if whole_len > 0:
                    if del_set:
                        coverage[ref_name]["mean_depth"] = round(sum(whole_depths) / whole_len, 2)
                        coverage[ref_name]["coverage_breadth_10x"] = round((sum(1 for d in whole_depths if d >= 10) / whole_len) * 100.0, 2)
                        coverage[ref_name]["coverage_breadth_30x"] = round((sum(1 for d in whole_depths if d >= 30) / whole_len) * 100.0, 2)
                    whole_called = sum(
                        1
                        for i in whole_indices
                        if ref_depths[i] >= min_cov and i not in low_cov_set and i not in ambig_set
                    )
                    coverage[ref_name]["coverage_breadth_min_cov"] = round((whole_called / whole_len) * 100.0, 2)
                else:
                    coverage[ref_name]["mean_depth"] = 0.0
                    coverage[ref_name]["coverage_breadth_10x"] = 0.0
                    coverage[ref_name]["coverage_breadth_30x"] = 0.0
                    coverage[ref_name]["coverage_breadth_min_cov"] = 0.0
                if del_set or low_cov_set:
                    coverage[ref_name]["low_coverage_intervals"] = compute_low_coverage_intervals(
                        ref_depths, mask_depth, excluded_0b_indices=del_set, masked_0b_indices=low_cov_set
                    )
                if del_set:
                    coverage[ref_name]["consensus_deleted_bases"] = len(del_set)
            coverage[ref_name]["callable_target_length"] = callable_len
            coverage[ref_name]["callable_target_intervals"] = [[cs + 1, ce] for cs, ce in target_intervals_0b]
            coverage[ref_name]["callable_mean_depth"] = callable_mean_depth
            coverage[ref_name]["callable_breadth_min_cov"] = callable_breadth
            coverage[ref_name]["ambiguous_n_count"] = ambiguous_n_count
            coverage[ref_name]["qc_basis"] = qc_basis
            coverage[ref_name]["qc_status"] = qc_status
            coverage[ref_name]["qc_reasons"] = qc_reasons

        if ref_name not in consensus:
            consensus[ref_name] = {
                "length": 0,
                "gc_content": 0.0,
                "n_content": 100.0 if ref_len > 0 else 0.0,
                "internal_n_content": internal_n_rate,
                "internal_n_count": internal_n_count,
                "terminal_n_count": terminal_n_count,
                "ambiguous_n_count": ambiguous_n_count,
                "sequence": "",
                "omitted_unmapped": True,
            }
        else:
            consensus[ref_name]["internal_n_content"] = internal_n_rate
            consensus[ref_name]["internal_n_count"] = internal_n_count
            consensus[ref_name]["terminal_n_count"] = terminal_n_count
            consensus[ref_name]["ambiguous_n_count"] = ambiguous_n_count
            consensus[ref_name]["omitted_unmapped"] = False

        score = (callable_breadth, callable_mean_depth, mapped_reads_ref, -ref_idx)
        if score > best_score:
            best_score = score
            best_ref = ref_name

    # Keep ambiguous_mask_intervals strictly to high-depth unresolved sites (excludes low-coverage dropouts)
    if "ambiguous_mask_intervals" in s_data or pruned_ambig_intervals:
        s_data["ambiguous_mask_intervals"] = pruned_ambig_intervals

    control_role = classify_sample_control_role(s_data.get("sample_id", ""), s_data.get("metadata"))
    s_data["is_control"] = control_role in ("negative_control", "positive_control")
    s_data["control_type"] = control_role if s_data["is_control"] else None

    if control_role == "negative_control":
        max_br_ceil = float(ntc_cfg.get("max_breadth", 5.0))
        max_dp_ceil = float(ntc_cfg.get("max_depth", 5.0))
        max_reads_ceil = int(ntc_cfg.get("max_mapped_reads", 500))

        total_mapped = sum(int(coverage.get(r["name"], {}).get("mapped_reads", 0)) for r in ref_info)
        max_br = max((float(coverage.get(r["name"], {}).get("callable_breadth_min_cov", 0.0)) for r in ref_info), default=0.0)
        max_dp = max((float(coverage.get(r["name"], {}).get("callable_mean_depth", 0.0)) for r in ref_info), default=0.0)

        contam_reasons = []
        if max_br > max_br_ceil:
            contam_reasons.append(f"ntc_breadth_above_ceiling ({max_br:.2f}% > {max_br_ceil}%)")
        if max_dp > max_dp_ceil:
            contam_reasons.append(f"ntc_depth_above_ceiling ({max_dp:.2f}x > {max_dp_ceil}x)")
        if total_mapped > max_reads_ceil:
            contam_reasons.append(f"ntc_mapped_reads_above_ceiling ({total_mapped} > {max_reads_ceil})")

        triggering_refs = []
        for r in ref_info:
            rname = r["name"]
            if rname not in coverage:
                continue
            c_cov = coverage[rname]
            c_reasons = []
            if c_cov["callable_breadth_min_cov"] > max_br_ceil:
                c_reasons.append(f"ntc_breadth_above_ceiling ({c_cov['callable_breadth_min_cov']:.2f}% > {max_br_ceil}%)")
            if c_cov["callable_mean_depth"] > max_dp_ceil:
                c_reasons.append(f"ntc_depth_above_ceiling ({c_cov['callable_mean_depth']:.2f}x > {max_dp_ceil}x)")
            if c_cov["mapped_reads"] > max_reads_ceil:
                c_reasons.append(f"ntc_mapped_reads_above_ceiling ({c_cov['mapped_reads']} > {max_reads_ceil})")
            if c_reasons:
                triggering_refs.append((
                    float(c_cov["callable_mean_depth"]),
                    float(c_cov["callable_breadth_min_cov"]),
                    int(c_cov["mapped_reads"]),
                    rname,
                ))
                c_cov["qc_status"] = "FAIL"
                c_cov["qc_reasons"] = ["CONTAMINATION_ALERT"] + c_reasons
            else:
                c_cov["qc_status"] = "PASS"
                c_cov["qc_reasons"] = ["clean_negative_control"]

        triggering_refs.sort(key=lambda x: (-x[0], -x[1], -x[2], x[3]))
        ordered_triggering_refs = [x[3] for x in triggering_refs]

        if contam_reasons and not ordered_triggering_refs:
            # Combined mapped_reads across contigs exceeded ceiling without a single contig exceeding alone
            fallback_ref = best_ref or (ref_info[0]["name"] if ref_info else None)
            if fallback_ref:
                ordered_triggering_refs = [fallback_ref]
                if fallback_ref in coverage:
                    coverage[fallback_ref]["qc_status"] = "FAIL"
                    coverage[fallback_ref]["qc_reasons"] = ["CONTAMINATION_ALERT"] + contam_reasons

        s_data["_triggering_references"] = ordered_triggering_refs
        s_data["primary_reference"] = (
            ordered_triggering_refs[0]
            if (contam_reasons and ordered_triggering_refs)
            else (best_ref or (ref_info[0]["name"] if ref_info else None))
        )
        if contam_reasons:
            s_data["control_status"] = "CONTAMINATION_ALERT"
            s_data["qc_status"] = "FAIL"
            s_data["qc_reasons"] = ["CONTAMINATION_ALERT"] + contam_reasons
        else:
            s_data["control_status"] = "CLEAN"
            s_data["qc_status"] = "PASS"
            s_data["qc_reasons"] = ["clean_negative_control"]
        return

    # Both clinical samples and positive controls use clinical QC thresholds
    # (positive controls keep is_control=True, control_type='positive_control' so they are excluded from clinical PASS FASTA & trees)
    s_data["control_status"] = None
    if best_ref and best_ref in coverage:
        s_data["primary_reference"] = best_ref
        s_data["qc_status"] = coverage[best_ref]["qc_status"]
        s_data["qc_reasons"] = coverage[best_ref]["qc_reasons"]
    else:
        s_data["primary_reference"] = ref_info[0]["name"] if ref_info else None
        s_data["qc_status"] = "FAIL"
        s_data["qc_reasons"] = ["no_reference_coverage"]


def calculate_distance_matrices(samples_data, ref_info, min_cov, min_consensus_freq=0.50):
    """Calculate coordinate-aligned SNP-only pairwise distances, raw SNP counts, and compared_sites.

    Assigns None (JSON null) instead of 1.0 when zero mutually covered sites exist.
    """
    distance_matrices = {}
    snp_distance_matrices = {}
    compared_sites_matrices = {}
    distance_matrices_by_name = {}

    samples_list = list(samples_data.values())
    num_samples = len(samples_list)
    distance_matrix_order = [s["sample_id"] for s in samples_list]

    for ref in ref_info:
        ref_name = ref["name"]
        ref_len = ref["length"]
        ref_seq = ref["sequence"]

        matrix = [[0.0] * num_samples for _ in range(num_samples)]
        snp_matrix = [[0] * num_samples for _ in range(num_samples)]
        sites_matrix = [[0] * num_samples for _ in range(num_samples)]

        per_sample_vars = []
        per_sample_dels = []
        per_sample_ambig = []
        per_sample_depths = []

        for s in samples_list:
            depths_s = s.get("full_depths", {}).get(ref_name, [0] * ref_len)
            ambig_positions_s = set()
            for item in s.get("ambiguous_mask_intervals", []) or []:
                if item.get("reference") == ref_name:
                    ambig_positions_s.update(range(int(item.get("start", 0)), int(item.get("end", 0)) + 1))
            # Also exclude any position masked in the exact consensus low_coverage_mask.bed (e.g. from downsampled pileup BAM)
            for idx0 in (s.get("low_coverage_mask_positions") or {}).get(ref_name, ()):
                ambig_positions_s.add(int(idx0) + 1)

            # Collect unambiguous consensus SNPs; exclude IUPAC mixed genotypes (0/1, 1/2)
            # and any coordinate with >1 conflicting consensus ALT from compared_sites.
            cons_snps_by_pos = defaultdict(list)
            for v in s.get("variants", []):
                if (
                    v["reference"] == ref_name
                    and len(v["ref"]) == 1
                    and len(v["alt"]) == 1
                    and v.get("is_consensus", v.get("frequency", 1.0) >= min_consensus_freq)
                ):
                    pos = v["position"]
                    if v.get("iupac_mixed") or v.get("genotype") in ("0/1", "1/0", "1/2", "2/1", "0|1", "1|0", "1|2", "2|1"):
                        ambig_positions_s.add(pos)
                    else:
                        cons_snps_by_pos[pos].append(v["alt"].upper())

            vars_s = {}
            for pos, alts in cons_snps_by_pos.items():
                if pos in ambig_positions_s:
                    continue
                unique_alts = set(alts)
                if len(unique_alts) == 1:
                    vars_s[pos] = next(iter(unique_alts))
                else:
                    ambig_positions_s.add(pos)

            del_positions_s = set()
            for item in s.get("consensus_large_indels", []) or []:
                if str(item.get("svtype", "DEL")).upper() == "INS":
                    continue
                if item.get("reference") == ref_name:
                    ds = int(item.get("del_start", 0))
                    de = int(item.get("del_end", 0))
                    if ds > 0 and de >= ds:
                        del_positions_s.update(range(ds, de + 1))
            for v in s.get("variants", []):
                if (
                    v["reference"] == ref_name
                    and len(v["ref"]) > len(v["alt"])
                    and v.get("is_consensus", v.get("frequency", 1.0) >= min_consensus_freq)
                ):
                    start_del = v["position"] + len(v["alt"])
                    end_del = v["position"] + len(v["ref"]) - 1
                    del_positions_s.update(range(start_del, end_del + 1))

            per_sample_depths.append(depths_s)
            per_sample_vars.append(vars_s)
            per_sample_dels.append(del_positions_s)
            per_sample_ambig.append(ambig_positions_s)

        for i in range(num_samples):
            depths_A = per_sample_depths[i]
            vars_A = per_sample_vars[i]
            del_A = per_sample_dels[i]
            ambig_A = per_sample_ambig[i]

            self_sites = sum(
                1
                for pos_idx in range(ref_len)
                if (pos_idx + 1) not in del_A and (pos_idx + 1) not in ambig_A and depths_A[pos_idx] >= min_cov
            )
            sites_matrix[i][i] = self_sites

            for j in range(i + 1, num_samples):
                depths_B = per_sample_depths[j]
                vars_B = per_sample_vars[j]
                del_B = per_sample_dels[j]
                ambig_B = per_sample_ambig[j]

                diffs = 0
                compared = 0

                for pos_idx in range(ref_len):
                    pos = pos_idx + 1
                    if pos in del_A or pos in del_B or pos in ambig_A or pos in ambig_B:
                        continue
                    if depths_A[pos_idx] >= min_cov and depths_B[pos_idx] >= min_cov:
                        compared += 1
                        base_A = vars_A.get(pos, ref_seq[pos_idx])
                        base_B = vars_B.get(pos, ref_seq[pos_idx])
                        if base_A.upper() != base_B.upper():
                            diffs += 1

                if compared > 0:
                    dist = diffs / compared
                    snp_val = diffs
                else:
                    dist = None
                    snp_val = None

                matrix[i][j] = dist
                matrix[j][i] = dist
                snp_matrix[i][j] = snp_val
                snp_matrix[j][i] = snp_val
                sites_matrix[i][j] = compared
                sites_matrix[j][i] = compared

        distance_matrices[ref_name] = matrix
        snp_distance_matrices[ref_name] = snp_matrix
        compared_sites_matrices[ref_name] = sites_matrix

        ref_by_name = {}
        for i, sA_id in enumerate(distance_matrix_order):
            ref_by_name[sA_id] = {}
            for j, sB_id in enumerate(distance_matrix_order):
                ref_by_name[sA_id][sB_id] = matrix[i][j]
        distance_matrices_by_name[ref_name] = ref_by_name

    return (
        distance_matrices,
        distance_matrix_order,
        distance_matrices_by_name,
        snp_distance_matrices,
        compared_sites_matrices,
    )


def parse_versions_files(versions_arg, pipeline_version=None):
    """Parse tool: version pairs from process versions_*.yml files."""
    versions = {"python": sys.version.split()[0]}
    if pipeline_version:
        versions["viromics"] = str(pipeline_version)
    if versions_arg:
        for path in [p.strip() for p in versions_arg.split(",") if p.strip()]:
            if not os.path.exists(path):
                continue
            with open(path, "r") as f:
                for line in f:
                    stripped = line.strip()
                    if not stripped or stripped.startswith("#") or ":" not in stripped:
                        continue
                    k, v = stripped.split(":", 1)
                    k = k.strip()
                    v = v.strip().strip("'\"")
                    if k and v:
                        versions[k] = v
    if "samtools" not in versions:
        try:
            res = subprocess.run(["samtools", "--version"], capture_output=True, text=True, check=True)
            first = res.stdout.splitlines()[0] if res.stdout else ""
            if first.startswith("samtools "):
                versions["samtools"] = first.split()[1]
        except Exception:
            pass
    return dict(sorted(versions.items()))


def load_run_config(args, min_consensus_depth):
    """Load run_config JSON staged by Nextflow or synthesize from CLI arguments."""
    default_cfg = {
        "run_id": args.run_id,
        "platform": "unknown",
        "min_coverage": args.min_coverage,
        "min_freq": args.min_freq,
        "min_consensus_depth": min_consensus_depth,
        "min_consensus_freq": args.min_consensus_freq,
        "min_map_qual": args.min_map_qual,
        "min_base_qual": args.min_base_qual,
        "min_variant_qual": None,
        "reference": os.path.basename(args.reference) if args.reference else None,
        "gff": os.path.basename(args.gff) if args.gff else None,
        "primer_bed": os.path.basename(args.primers) if args.primers else None,
        "amplicons_bed": os.path.basename(args.amplicons_bed) if args.amplicons_bed else None,
        "metadata": os.path.basename(args.metadata) if args.metadata else None,
        "cds_models": os.path.basename(args.cds_models) if args.cds_models else None,
        "qc_thresholds": {
            "pass_depth": args.qc_pass_depth,
            "pass_breadth": args.qc_pass_breadth,
            "pass_max_n": args.qc_pass_max_n,
            "warn_depth": args.qc_warn_depth,
            "warn_breadth": args.qc_warn_breadth,
            "warn_max_n": args.qc_warn_max_n,
            "ntc_max_breadth": args.ntc_max_breadth,
            "ntc_max_depth": args.ntc_max_depth,
            "ntc_max_mapped_reads": args.ntc_max_mapped_reads,
        },
    }
    if args.run_config and os.path.exists(args.run_config):
        with open(args.run_config, "r") as f:
            loaded = json.load(f)
        if isinstance(loaded, dict):
            default_cfg.update(loaded)
    for int_k in (
        "min_coverage",
        "min_consensus_depth",
        "min_map_qual",
        "min_base_qual",
        "min_variant_qual",
        "primer_tolerance",
        "min_clipped_len",
        "max_mpileup_depth",
        "downsample_seed",
        "ont_min_mean_qual",
        "ont_min_length",
        "ont_max_length",
        "min_large_indel_len",
        "min_large_ins_len",
        "max_large_indel_len",
        "max_di_junction_len",
        "min_large_indel_reads",
    ):
        if default_cfg.get(int_k) is not None:
            default_cfg[int_k] = int(default_cfg[int_k])
    for flt_k in ("min_freq", "min_consensus_freq", "min_iupac_freq", "max_iupac_freq", "min_large_indel_consensus_freq"):
        if default_cfg.get(flt_k) is not None:
            default_cfg[flt_k] = float(default_cfg[flt_k])
    if isinstance(default_cfg.get("qc_thresholds"), dict):
        qt = default_cfg["qc_thresholds"]
        for k in ("pass_depth", "warn_depth", "ntc_max_mapped_reads"):
            if qt.get(k) is not None:
                qt[k] = int(qt[k])
        for k in ("pass_breadth", "pass_max_n", "warn_breadth", "warn_max_n", "ntc_max_breadth", "ntc_max_depth"):
            if qt.get(k) is not None:
                qt[k] = float(qt[k])
    return default_cfg


def _write_fasta_records(path, records, line_width=60):
    with open(path, "w") as f:
        for header, seq in records:
            f.write(f">{header}\n")
            for i in range(0, len(seq), line_width):
                f.write(seq[i : i + line_width] + "\n")


def write_cohort_deliverables(cohort_dir, report):
    """Emit flat cohort deliverables for bioinformatics & public-health workflows:
    - viromics_qc_summary.tsv
    - viromics_variants.tsv
    - viromics_consensus_pass.fasta (non-control PASS clinical genomes)
    - viromics_consensus_all.fasta (all non-empty consensus genomes)
    - Per-reference multi-FASTAs on multi-reference panels (clean >{sample_id} headers per ref)
    """
    os.makedirs(cohort_dir, exist_ok=True)
    samples = sorted(report.get("samples", []), key=lambda s: s.get("sample_id", ""))
    refs = report.get("references", [])
    ref_names = [r["name"] for r in refs]
    is_multi_ref = len(ref_names) > 1

    # 1. viromics_qc_summary.tsv
    qc_headers = [
        "sample_id",
        "is_control",
        "control_status",
        "qc_status",
        "primary_reference",
        "raw_reads",
        "trimmed_reads",
        "mapped_reads",
        "callable_mean_depth",
        "callable_breadth_min_cov",
        "whole_mean_depth",
        "whole_breadth_min_cov",
        "consensus_length",
        "internal_n_count",
        "internal_n_pct",
        "ambiguous_n_count",
        "terminal_n_count",
        "consensus_variants",
        "subclonal_variants",
        "consensus_large_indels",
        "di_junctions",
        "qc_reasons",
        "control_type",
    ]
    qc_path = os.path.join(cohort_dir, "viromics_qc_summary.tsv")
    with open(qc_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(qc_headers)
        for s in samples:
            sid = s.get("sample_id", "")
            pref = s.get("primary_reference")
            cov = (s.get("coverage", {}) or {}).get(pref, {}) if pref else {}
            cons = (s.get("consensus", {}) or {}).get(pref, {}) if pref else {}
            qc = s.get("qc", {}) or {}
            variants = s.get("variants", []) or []
            n_cons_v = sum(1 for v in variants if v.get("is_consensus"))
            n_sub_v = len(variants) - n_cons_v
            writer.writerow([
                sid,
                "true" if s.get("is_control") else "false",
                s.get("control_status") or "",
                s.get("qc_status", ""),
                pref or "",
                qc.get("raw_reads", 0),
                qc.get("trimmed_reads", 0),
                cov.get("mapped_reads", 0),
                cov.get("callable_mean_depth", 0.0),
                cov.get("callable_breadth_min_cov", 0.0),
                cov.get("mean_depth", 0.0),
                cov.get("coverage_breadth_min_cov", 0.0),
                cons.get("length", 0),
                cons.get("internal_n_count", 0),
                cons.get("internal_n_content", 0.0),
                cons.get("ambiguous_n_count", 0),
                cons.get("terminal_n_count", 0),
                n_cons_v,
                n_sub_v,
                len(s.get("consensus_large_indels", []) or []),
                len(s.get("di_junctions", []) or []),
                "; ".join(s.get("qc_reasons", []) or []),
                s.get("control_type") or "",
            ])

    # 2. viromics_variants.tsv
    var_headers = [
        "sample_id",
        "reference",
        "position",
        "ref",
        "alt",
        "depth",
        "frequency",
        "quality",
        "is_consensus",
        "gene",
        "type",
        "aa_change",
        "effect",
        "caller",
        "sv_type",
        "sv_len",
        "status",
    ]
    var_path = os.path.join(cohort_dir, "viromics_variants.tsv")
    with open(var_path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(var_headers)
        for s in samples:
            sid = s.get("sample_id", "")
            s_vars = sorted(
                s.get("variants", []) or [],
                key=lambda v: (v.get("reference", ""), int(v.get("position", 0)), v.get("ref", ""), v.get("alt", "")),
            )
            for v in s_vars:
                effects = [c.get("effect", "") for c in (v.get("consequences", []) or []) if c.get("effect")]
                effect_str = "/".join(dict.fromkeys(effects))
                writer.writerow([
                    sid,
                    v.get("reference", ""),
                    v.get("position", ""),
                    v.get("ref", ""),
                    v.get("alt", ""),
                    v.get("depth", 0),
                    v.get("frequency", 0.0),
                    "" if v.get("quality") is None else v.get("quality"),
                    "true" if v.get("is_consensus") else "false",
                    v.get("gene", ""),
                    v.get("type", ""),
                    v.get("aa_change", ""),
                    effect_str,
                    v.get("caller", "bcftools"),
                    v.get("sv_type", ""),
                    "" if v.get("sv_len") is None else v.get("sv_len"),
                    v.get("status", "") or "",
                ])

    # 3. Cohort multi-FASTAs (combined + per-reference when multi-ref panel)
    #    Precompute collision-proof combined first tokens and case-insensitive safe reference filenames
    #    before writing any output file.
    combined_token_counts = defaultdict(int)
    if is_multi_ref:
        for s in samples:
            sid = s.get("sample_id", "")
            for rname in ref_names:
                combined_token_counts[f"{sid}_{rname}"] += 1

    safe_ref_map = {}
    if is_multi_ref:
        raw_safe = {rname: (re.sub(r"[^A-Za-z0-9._-]+", "_", rname).strip("_") or "ref") for rname in ref_names}
        lower_counts = defaultdict(int)
        for base in raw_safe.values():
            lower_counts[base.lower()] += 1
        for rname in ref_names:
            base = raw_safe[rname]
            if lower_counts[base.lower()] > 1:
                h8 = hashlib.sha256(rname.encode("utf-8")).hexdigest()[:8]
                safe_ref_map[rname] = f"{base}__{h8}"
            else:
                safe_ref_map[rname] = base
        if len({v.lower() for v in safe_ref_map.values()}) != len(ref_names):
            raise ValueError(f"Unresolvable per-reference FASTA filename collision across references: {ref_names}")

    pass_combined = []
    all_combined = []
    pass_by_ref = {r: [] for r in ref_names}
    all_by_ref = {r: [] for r in ref_names}

    for s in samples:
        sid = s.get("sample_id", "")
        is_ctrl = bool(s.get("is_control"))
        sample_pass = (not is_ctrl) and (s.get("qc_status") == "PASS")
        cov_map = s.get("coverage", {}) or {}
        cons_map = s.get("consensus", {}) or {}

        for rname in ref_names:
            cons = cons_map.get(rname) or {}
            seq = (cons.get("sequence") or "").strip().upper()
            if not seq or all(ch == "N" for ch in seq):
                continue

            if is_multi_ref:
                base_tok = f"{sid}_{rname}"
                if combined_token_counts[base_tok] > 1:
                    h8 = hashlib.sha256(f"{sid}\0{rname}".encode("utf-8")).hexdigest()[:8]
                    combined_hdr = f"{base_tok}__{h8} sample={sid} reference={rname}"
                else:
                    combined_hdr = base_tok
            else:
                combined_hdr = f"{sid} reference={rname}"
            per_ref_hdr = f"{sid} reference={rname}"

            all_combined.append((combined_hdr, seq))
            all_by_ref[rname].append((per_ref_hdr, seq))

            contig_pass = sample_pass and ((cov_map.get(rname) or {}).get("qc_status") == "PASS")
            if contig_pass:
                pass_combined.append((combined_hdr, seq))
                pass_by_ref[rname].append((per_ref_hdr, seq))

    # Guarantee unique first tokens in combined FASTAs before writing
    for label, recs in (("all", all_combined), ("pass", pass_combined)):
        first_toks = [hdr.split()[0] for hdr, _ in recs]
        if len(set(first_toks)) != len(first_toks):
            raise ValueError(f"Duplicate FASTA header first token detected in combined {label} FASTA: {first_toks}")

    _write_fasta_records(os.path.join(cohort_dir, "viromics_consensus_pass.fasta"), pass_combined)
    _write_fasta_records(os.path.join(cohort_dir, "viromics_consensus_all.fasta"), all_combined)

    if is_multi_ref:
        for rname in ref_names:
            safe_ref = safe_ref_map[rname]
            _write_fasta_records(os.path.join(cohort_dir, f"viromics_consensus_pass_{safe_ref}.fasta"), pass_by_ref[rname])
            _write_fasta_records(os.path.join(cohort_dir, f"viromics_consensus_all_{safe_ref}.fasta"), all_by_ref[rname])


def _is_num(val):
    return isinstance(val, (int, float)) and not isinstance(val, bool) and math.isfinite(val)


def validate_report_schema(report):
    """
    Zero-dependency validator checking report against the Milestone 2
    schema/viromics_run_report.schema.json contract.
    """
    if not isinstance(report, dict):
        raise ValueError("Schema Error: Report must be a JSON object dictionary.")

    required_top = [
        "schema_version",
        "run_id",
        "run_config",
        "software_versions",
        "min_coverage_threshold",
        "references",
        "genes",
        "distance_matrices",
        "distance_matrix_order",
        "distance_matrices_by_name",
        "snp_distance_matrices",
        "compared_sites_matrices",
        "samples",
    ]
    for key in required_top:
        if key not in report:
            raise ValueError(f"Schema Error: Report missing required top-level key '{key}'.")

    if not isinstance(report["schema_version"], str) or not report["schema_version"]:
        raise ValueError("Schema Error: 'schema_version' must be a non-empty string.")
    if not isinstance(report["run_id"], str) or not report["run_id"]:
        raise ValueError("Schema Error: 'run_id' must be a non-empty string.")
    if not isinstance(report["run_config"], dict):
        raise ValueError("Schema Error: 'run_config' must be an object dictionary.")
    for cfg_k in ("platform", "min_coverage", "min_freq", "min_consensus_depth", "min_consensus_freq", "min_map_qual", "min_base_qual", "qc_thresholds"):
        if cfg_k not in report["run_config"]:
            raise ValueError(f"Schema Error: 'run_config' missing required key '{cfg_k}'.")
    qc_t = report["run_config"]["qc_thresholds"]
    if not isinstance(qc_t, dict):
        raise ValueError("Schema Error: 'run_config.qc_thresholds' must be a dictionary.")
    for tk in ("pass_depth", "pass_breadth", "pass_max_n", "warn_depth", "warn_breadth", "warn_max_n"):
        if tk not in qc_t or not _is_num(qc_t[tk]):
            raise ValueError(f"Schema Error: 'run_config.qc_thresholds' missing numeric key '{tk}'.")

    if not isinstance(report["software_versions"], dict):
        raise ValueError("Schema Error: 'software_versions' must be a dictionary.")
    for k, v in report["software_versions"].items():
        if not isinstance(k, str) or not isinstance(v, str):
            raise ValueError(f"Schema Error: 'software_versions' entry '{k}' must map string->string.")

    if not isinstance(report["min_coverage_threshold"], int) or isinstance(report["min_coverage_threshold"], bool):
        raise ValueError("Schema Error: 'min_coverage_threshold' must be an integer.")
    if not isinstance(report["references"], list):
        raise ValueError("Schema Error: 'references' must be a list.")
    if not isinstance(report["genes"], dict):
        raise ValueError("Schema Error: 'genes' must be an object dictionary.")
    if not isinstance(report["distance_matrix_order"], list):
        raise ValueError("Schema Error: 'distance_matrix_order' must be a list.")
    for idx, val in enumerate(report["distance_matrix_order"]):
        if not isinstance(val, str):
            raise ValueError(f"Schema Error: 'distance_matrix_order' entry at index {idx} must be a string.")

    for mat_key in ("distance_matrices", "snp_distance_matrices", "compared_sites_matrices"):
        if not isinstance(report[mat_key], dict):
            raise ValueError(f"Schema Error: '{mat_key}' must be a dictionary.")
        for ref_name, rows in report[mat_key].items():
            if not isinstance(rows, list):
                raise ValueError(f"Schema Error: '{mat_key}[{ref_name}]' must be a 2D list.")
            for r in rows:
                if not isinstance(r, list):
                    raise ValueError(f"Schema Error: '{mat_key}[{ref_name}]' row must be a list.")
                for val in r:
                    if mat_key == "compared_sites_matrices":
                        if not isinstance(val, int) or isinstance(val, bool) or val < 0:
                            raise ValueError(f"Schema Error: '{mat_key}[{ref_name}]' entry must be a non-negative integer.")
                    elif mat_key == "snp_distance_matrices":
                        if val is not None and (not isinstance(val, int) or isinstance(val, bool) or val < 0):
                            raise ValueError(f"Schema Error: '{mat_key}[{ref_name}]' entry must be integer or null.")
                    else:
                        if val is not None and (not _is_num(val) or val < 0):
                            raise ValueError(f"Schema Error: 'distance_matrices[{ref_name}]' entry must be number or null.")

    if not isinstance(report["distance_matrices_by_name"], dict):
        raise ValueError("Schema Error: 'distance_matrices_by_name' must be an object dictionary.")
    for ref_name, matrix_dict in report["distance_matrices_by_name"].items():
        if not isinstance(matrix_dict, dict):
            raise ValueError(f"Schema Error: 'distance_matrices_by_name' for ref '{ref_name}' must be a dictionary.")
        for sA_id, sB_dict in matrix_dict.items():
            if not isinstance(sB_dict, dict):
                raise ValueError(f"Schema Error: 'distance_matrices_by_name' entry for ref '{ref_name}', sample '{sA_id}' must be a dictionary.")
            for sB_id, dist in sB_dict.items():
                if dist is not None and not _is_num(dist):
                    raise ValueError(f"Schema Error: 'distance_matrices_by_name' distance for ref '{ref_name}', samples '{sA_id}' vs '{sB_id}' must be a number or null.")

    if "control_contamination_alerts" in report and not isinstance(report["control_contamination_alerts"], list):
        raise ValueError("Schema Error: 'control_contamination_alerts' must be a list.")
    if not isinstance(report["samples"], list):
        raise ValueError("Schema Error: 'samples' must be a list.")

    for idx, ref in enumerate(report["references"]):
        if not isinstance(ref, dict):
            raise ValueError(f"Schema Error: Reference entry at index {idx} is not a dictionary.")
        for key in ["name", "length", "sequence"]:
            if key not in ref:
                raise ValueError(f"Schema Error: Reference at index {idx} missing key '{key}'.")
        if not isinstance(ref["name"], str):
            raise ValueError(f"Schema Error: Reference at index {idx} 'name' must be a string.")
        if not isinstance(ref["length"], int) or isinstance(ref["length"], bool):
            raise ValueError(f"Schema Error: Reference at index {idx} 'length' must be an integer.")
        if not isinstance(ref["sequence"], str):
            raise ValueError(f"Schema Error: Reference at index {idx} 'sequence' must be a string.")

    valid_tiers = {"PASS", "WARN", "FAIL"}
    for idx, s in enumerate(report["samples"]):
        if not isinstance(s, dict):
            raise ValueError(f"Schema Error: Sample at index {idx} is not a dictionary.")
        required_sample = ["sample_id", "qc_status", "qc_reasons", "primary_reference", "qc", "coverage", "variants", "consensus", "metadata", "amplicons"]
        for key in required_sample:
            if key not in s:
                raise ValueError(f"Schema Error: Sample at index {idx} (ID: {s.get('sample_id', 'unknown')}) missing required key '{key}'.")

        s_id = s["sample_id"]
        if not isinstance(s_id, str):
            raise ValueError(f"Schema Error: Sample at index {idx} 'sample_id' must be a string.")
        if s["qc_status"] not in valid_tiers:
            raise ValueError(f"Schema Error: Sample '{s_id}' invalid 'qc_status': {s['qc_status']}.")
        if not isinstance(s["qc_reasons"], list):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'qc_reasons' must be a list.")
        if s["primary_reference"] is not None and not isinstance(s["primary_reference"], str):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'primary_reference' must be string or null.")
        if "is_control" in s and not isinstance(s["is_control"], bool):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'is_control' must be boolean.")
        if "control_type" in s and s["control_type"] not in ("negative_control", "positive_control", None):
            raise ValueError(f"Schema Error: Sample '{s_id}' invalid 'control_type': {s['control_type']}.")
        if "control_status" in s and s["control_status"] not in ("CLEAN", "CONTAMINATION_ALERT", None):
            raise ValueError(f"Schema Error: Sample '{s_id}' invalid 'control_status': {s['control_status']}.")
        if "ambiguous_mask_intervals" in s and not isinstance(s["ambiguous_mask_intervals"], list):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'ambiguous_mask_intervals' must be a list.")

        qc = s["qc"]
        if not isinstance(qc, dict):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'qc' must be a dictionary.")
        for key in ["raw_reads", "raw_bases", "trimmed_reads", "trimmed_bases"]:
            if key not in qc or not isinstance(qc[key], int) or isinstance(qc[key], bool):
                raise ValueError(f"Schema Error: Sample '{s_id}' QC key '{key}' must be an integer.")
        for key in ["q30_rate_raw", "q30_rate_trimmed", "duplication_rate"]:
            if key not in qc:
                raise ValueError(f"Schema Error: Sample '{s_id}' QC missing key '{key}'.")
            if qc[key] is not None and not _is_num(qc[key]):
                raise ValueError(f"Schema Error: Sample '{s_id}' QC key '{key}' must be number or null.")

        coverage = s["coverage"]
        if not isinstance(coverage, dict):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'coverage' must be a dictionary.")
        for ref_name, cov_data in coverage.items():
            if not isinstance(cov_data, dict):
                raise ValueError(f"Schema Error: Sample '{s_id}' coverage data for ref '{ref_name}' must be a dictionary.")
            required_cov = [
                "mean_depth",
                "coverage_breadth_10x",
                "coverage_breadth_30x",
                "coverage_breadth_min_cov",
                "mapped_reads",
                "coverage_profile",
                "low_coverage_intervals",
                "callable_target_length",
                "callable_target_intervals",
                "callable_mean_depth",
                "callable_breadth_min_cov",
                "qc_basis",
                "qc_status",
                "qc_reasons",
            ]
            for key in required_cov:
                if key not in cov_data:
                    raise ValueError(f"Schema Error: Sample '{s_id}' coverage for ref '{ref_name}' missing key '{key}'.")
            if cov_data["qc_status"] not in valid_tiers:
                raise ValueError(f"Schema Error: Sample '{s_id}' coverage ref '{ref_name}' invalid qc_status.")
            if not isinstance(cov_data["low_coverage_intervals"], list):
                raise ValueError(f"Schema Error: Sample '{s_id}' coverage ref '{ref_name}' 'low_coverage_intervals' must be a list.")

        for v_idx, var in enumerate(s["variants"]):
            if not isinstance(var, dict):
                raise ValueError(f"Schema Error: Sample '{s_id}' variant {v_idx} must be a dict.")
            for vkey in ["reference", "position", "ref", "alt", "quality", "depth", "frequency", "is_consensus", "gene", "type", "aa_change", "consequences"]:
                if vkey not in var:
                    raise ValueError(f"Schema Error: Sample '{s_id}' variant {v_idx} missing '{vkey}'.")
            if var["quality"] is not None and not _is_num(var["quality"]):
                raise ValueError(f"Schema Error: Sample '{s_id}' variant {v_idx} 'quality' must be number or null.")
            if not isinstance(var["consequences"], list):
                raise ValueError(f"Schema Error: Sample '{s_id}' variant {v_idx} 'consequences' must be a list.")

        consensus = s["consensus"]
        if not isinstance(consensus, dict):
            raise ValueError(f"Schema Error: Sample '{s_id}' 'consensus' must be a dictionary.")
        for ref_name, cons_data in consensus.items():
            if not isinstance(cons_data, dict):
                raise ValueError(f"Schema Error: Sample '{s_id}' consensus data for ref '{ref_name}' must be a dictionary.")
            required_cons = ["length", "gc_content", "n_content", "internal_n_content", "internal_n_count", "terminal_n_count", "sequence"]
            for key in required_cons:
                if key not in cons_data:
                    raise ValueError(f"Schema Error: Sample '{s_id}' consensus for ref '{ref_name}' missing key '{key}'.")


def main():
    args = parse_args()
    min_consensus_depth = args.min_consensus_depth if args.min_consensus_depth is not None else args.min_coverage

    ref_info = parse_reference(args.reference)
    ref_lengths = {ref["name"]: ref["length"] for ref in ref_info}
    ref_seqs = {ref["name"]: ref["sequence"] for ref in ref_info}

    genes = parse_gff(args.gff)
    curated_models = load_curated_models_cached(args.cds_models)

    fastp_files = sorted(args.fastp.split(","))
    bam_files = sorted(args.bams.split(","))
    vcf_files = sorted(args.vcfs.split(","))
    consensus_files = sorted(args.consensuses.split(","))

    samples_data = {}
    for fastp_f in fastp_files:
        sample_id = os.path.basename(fastp_f).replace("_fastp.json", "")
        samples_data[sample_id] = {
            "sample_id": sample_id,
            "qc": parse_fastp(fastp_f),
        }

    for bam_f in bam_files:
        sample_id = os.path.basename(bam_f).replace("_trimmed.bam", "").replace("_raw.bam", "")
        if sample_id in samples_data:
            cov, full_depths = calculate_coverage(
                bam_f,
                ref_lengths,
                min_cov=args.min_coverage,
                min_consensus_depth=min_consensus_depth,
                min_map_qual=args.min_map_qual,
                min_base_qual=args.min_base_qual,
            )
            samples_data[sample_id]["coverage"] = cov
            samples_data[sample_id]["full_depths"] = full_depths

    for vcf_f in vcf_files:
        sample_id = os.path.basename(vcf_f).replace(".vcf", "")
        if sample_id in samples_data:
            variants = parse_vcf(
                vcf_f,
                genes,
                ref_seqs,
                min_freq=args.min_freq,
                min_consensus_freq=args.min_consensus_freq,
                curated_models=curated_models,
            )
            samples_data[sample_id]["variants"] = variants
            samples_data[sample_id]["_vcf_di_junctions"] = parse_vcf_di_junctions(vcf_f)

    large_indel_files = sorted([p.strip() for p in args.large_indels.split(",") if p.strip()]) if args.large_indels else []
    for li_f in large_indel_files:
        if not os.path.exists(li_f):
            continue
        sample_id = os.path.basename(li_f).replace("_large_indels.json", "")
        if sample_id in samples_data:
            with open(li_f, "r") as f:
                li_data = json.load(f)
            if isinstance(li_data, dict):
                samples_data[sample_id]["consensus_large_indels"] = li_data.get("consensus_large_indels", []) or []
                samples_data[sample_id]["di_junctions"] = li_data.get("di_junctions", []) or []
                samples_data[sample_id]["ambiguous_indel_regions"] = li_data.get("ambiguous_indel_regions", []) or []
                samples_data[sample_id]["ambiguous_mask_intervals"] = li_data.get("ambiguous_mask_intervals", []) or []
                samples_data[sample_id]["orphan_clip_warnings"] = li_data.get("orphan_clip_warnings", []) or []
                samples_data[sample_id]["tandem_duplications"] = li_data.get("tandem_duplications", []) or []

    ref_names_list = [ref["name"] for ref in ref_info]
    for cons_f in consensus_files:
        sample_id = os.path.basename(cons_f).replace("_consensus.fasta", "")
        if sample_id in samples_data:
            samples_data[sample_id]["consensus"] = parse_consensus(cons_f, sample_id, ref_names=ref_names_list)

    low_cov_mask_files = sorted([p.strip() for p in args.low_coverage_masks.split(",") if p.strip()]) if args.low_coverage_masks else []
    for mask_f in low_cov_mask_files:
        if not os.path.exists(mask_f):
            continue
        sample_id = os.path.basename(mask_f).replace("_low_coverage_mask.bed", "")
        if sample_id in samples_data:
            samples_data[sample_id]["low_coverage_mask_positions"] = parse_bed_0b_positions(mask_f, ref_lengths)

    metadata_map = parse_metadata(args.metadata, list(samples_data.keys()))

    primer_amplicons = parse_primer_amplicons(args.primers) if args.primers else []
    explicit_amplicons = parse_explicit_amplicons_bed(args.amplicons_bed) if args.amplicons_bed else []
    qc_thresholds = {
        "pass_depth": args.qc_pass_depth,
        "pass_breadth": args.qc_pass_breadth,
        "pass_max_n": args.qc_pass_max_n,
        "warn_depth": args.qc_warn_depth,
        "warn_breadth": args.qc_warn_breadth,
        "warn_max_n": args.qc_warn_max_n,
    }
    ntc_thresholds = {
        "max_breadth": args.ntc_max_breadth,
        "max_depth": args.ntc_max_depth,
        "max_mapped_reads": args.ntc_max_mapped_reads,
    }

    control_contamination_alerts = []

    for sample_id, s_data in samples_data.items():
        s_data.setdefault("coverage", {})
        s_data.setdefault("variants", [])
        s_data.setdefault("consensus", {})
        s_data.setdefault("consensus_large_indels", [])
        if "di_junctions" not in s_data:
            s_data["di_junctions"] = s_data.get("_vcf_di_junctions", [])
        s_data.pop("_vcf_di_junctions", None)
        s_data.setdefault("ambiguous_indel_regions", [])
        s_data.setdefault("ambiguous_mask_intervals", [])
        s_data.setdefault("orphan_clip_warnings", [])
        s_data.setdefault("tandem_duplications", [])
        s_data["metadata"] = metadata_map.get(sample_id, {})

        del_pos_by_ref = collect_consensus_deletion_positions(s_data, ref_lengths)
        ambig_pos_by_ref = collect_ambiguous_mask_positions(s_data, ref_lengths)
        low_cov_mask_by_ref = s_data.get("low_coverage_mask_positions") or {}

        s_data["amplicons"] = []
        if (args.primers or args.amplicons_bed) and "full_depths" in s_data:
            s_data["amplicons"] = parse_and_calculate_amplicons(
                args.primers,
                args.amplicons_bed,
                s_data["full_depths"],
                args.min_coverage,
                del_pos_by_ref=del_pos_by_ref,
                low_cov_mask_by_ref=low_cov_mask_by_ref,
                ambig_pos_by_ref=ambig_pos_by_ref,
            )
        annotate_callable_targets_and_qc(
            s_data,
            ref_info,
            primer_amplicons,
            explicit_amplicons,
            min_cov=args.min_coverage,
            mask_depth=min_consensus_depth,
            qc_thresholds=qc_thresholds,
            del_pos_by_ref=del_pos_by_ref,
            ambig_pos_by_ref=ambig_pos_by_ref,
            ntc_thresholds=ntc_thresholds,
            low_cov_mask_by_ref=low_cov_mask_by_ref,
        )
        triggering_refs = s_data.pop("_triggering_references", [])
        if (
            s_data.get("is_control")
            and s_data.get("control_type") != "positive_control"
            and s_data.get("control_status") == "CONTAMINATION_ALERT"
        ):
            pref = s_data.get("primary_reference")
            alert_ref = triggering_refs[0] if triggering_refs else pref
            cov_alert = (s_data.get("coverage", {}) or {}).get(alert_ref, {}) if alert_ref else {}
            total_mapped = sum(int(c.get("mapped_reads", 0)) for c in (s_data.get("coverage", {}) or {}).values())
            control_contamination_alerts.append({
                "sample_id": sample_id,
                "primary_reference": pref,
                "triggering_reference": alert_ref,
                "triggering_references": triggering_refs,
                "mapped_reads": total_mapped,
                "callable_mean_depth": cov_alert.get("callable_mean_depth", 0.0),
                "callable_breadth_min_cov": cov_alert.get("callable_breadth_min_cov", 0.0),
                "reasons": [r for r in (s_data.get("qc_reasons", []) or []) if r != "CONTAMINATION_ALERT"],
            })

    (
        distance_matrices,
        distance_matrix_order,
        distance_matrices_by_name,
        snp_distance_matrices,
        compared_sites_matrices,
    ) = calculate_distance_matrices(
        samples_data,
        ref_info,
        min_cov=min_consensus_depth,
        min_consensus_freq=args.min_consensus_freq,
    )

    for s in samples_data.values():
        s.pop("full_depths", None)
        s.pop("low_coverage_mask_positions", None)

    run_config = load_run_config(args, min_consensus_depth)
    software_versions = parse_versions_files(args.versions, pipeline_version=run_config.get("pipeline_version"))

    report = {
        "schema_version": SCHEMA_VERSION,
        "run_id": args.run_id,
        "run_config": run_config,
        "software_versions": software_versions,
        "min_coverage_threshold": args.min_coverage,
        "references": ref_info,
        "genes": genes,
        "distance_matrices": distance_matrices,
        "distance_matrix_order": distance_matrix_order,
        "distance_matrices_by_name": distance_matrices_by_name,
        "snp_distance_matrices": snp_distance_matrices,
        "compared_sites_matrices": compared_sites_matrices,
        "control_contamination_alerts": control_contamination_alerts,
        "samples": list(samples_data.values()),
    }

    validate_report_schema(report)

    with open(args.output, "w") as f:
        json.dump(report, f, indent=2, allow_nan=False)

    if args.cohort_dir:
        write_cohort_deliverables(args.cohort_dir, report)

    print(f"Successfully generated Viromics Run Report: {args.output}")


if __name__ == "__main__":
    main()
