#!/usr/bin/env python3
"""
Viromics Large Indel & Structural Junction Detector (pure Python 3.12 stdlib + samtools/bwa/minimap2).

Resolves genuine viral deletions exceeding short-read CIGAR gap limits (e.g. 35-500 bp)
via soft-clip / SA:Z: split-alignment discovery and separate mini-haplotype competitive
re-scoring, while protecting consensus genomes against cell-culture artifacts:
  - Hard consensus ceiling (--max-large-indel-len, default 500 bp): larger junctions up
    to --max-di-junction-len (default 8000 bp) are logged as FILTER=DI_JUNCTION records
    only and never applied to consensus FASTA.
  - Strict majority gating (--min-large-indel-consensus-freq, default 0.60) over all
    competing alleles at an overlapping locus (WT + all competing overlapping junctions).
  - Never merges distinct overlapping breakpoints; emits AMBIGUOUS_OVERLAPPING_DEL when
    sum(competing AF) >= min_large_indel_consensus_freq while max(AF) < threshold.
  - Informational-only warnings for high-frequency tandem duplications and orphan
    soft-clip pileups (>= 30% clipped reads with no matching deletion partner).
"""

import argparse
from collections import defaultdict
import json
import os
import random
import re
import statistics
import subprocess
import sys
import tempfile


CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
COMPLEMENT = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# VCF header lines added for large-indel / DI-junction records
LARGE_INDEL_VCF_HEADERS = [
    '##FILTER=<ID=DI_JUNCTION,Description="Large structural deletion (> max_large_indel_len); logged for surveillance only and blocked from consensus">',
    '##INFO=<ID=INDEL,Number=0,Type=Flag,Description="Indicates that the variant is an INDEL.">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between ALT and REF alleles">',
    '##INFO=<ID=AF,Number=1,Type=Float,Description="Competitive re-scored allele frequency across competing alleles at locus">',
    '##INFO=<ID=DP,Number=1,Type=Integer,Description="Effective informative depth across locus (WT normalized + competing junctions)">',
    '##INFO=<ID=AD_DEL,Number=1,Type=Integer,Description="Informative reads supporting this deletion haplotype">',
    '##INFO=<ID=AD_INS,Number=1,Type=Integer,Description="Effective breakpoint-normalized informative reads supporting this insertion haplotype">',
    '##INFO=<ID=AD_REF,Number=1,Type=Integer,Description="Effective breakpoint-normalized informative reads supporting intact reference">',
    '##INFO=<ID=SV_ADF,Number=1,Type=Integer,Description="Forward-strand indel-supporting reads">',
    '##INFO=<ID=SV_ADR,Number=1,Type=Integer,Description="Reverse-strand indel-supporting reads">',
    '##INFO=<ID=TLEN_SHIFT,Number=1,Type=Float,Description="Median paired-end insert-size shift (bp) of junction-spanning pairs vs local WT pairs">',
    '##INFO=<ID=CALLER,Number=1,Type=String,Description="Large indel discovery method (softclip_junction, cigar_sa_junction, or ins_haplotype_rescore)">',
    '##INFO=<ID=DI_JUNCTION,Number=0,Type=Flag,Description="Candidate defective interfering (DI) RNA junction exceeding max_large_indel_len">',
    '##INFO=<ID=NEAR_PRIMER,Number=0,Type=Flag,Description="At least one breakpoint falls within 5 bp of a primer scheme boundary">',
    '##INFO=<ID=AMBIGUOUS_OVERLAPPING_DEL,Number=0,Type=Flag,Description="Competing overlapping deletions split locus without a strict majority">',
    '##INFO=<ID=AMBIGUOUS_OVERLAPPING_INS,Number=0,Type=Flag,Description="Competing insertions at the same locus split allele frequency without a strict majority">',
    '##INFO=<ID=VAF,Number=1,Type=Float,Description="Per-allele variant allele frequency">',
    '##INFO=<ID=SUBCLONAL,Number=0,Type=Flag,Description="Variant below consensus allele frequency threshold">',
    '##INFO=<ID=CONSENSUS,Number=0,Type=Flag,Description="Variant included in consensus sequence">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Effective informative depth">',
    '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (ref_effective,del)">',
]


def parse_args():
    parser = argparse.ArgumentParser(description="Detect and competitively re-score large viral deletions and DI junctions.")
    parser.add_argument("--bam", required=True, help="Coordinate-sorted, indexed primer-trimmed BAM")
    parser.add_argument("--reference", required=True, help="Cleaned reference FASTA")
    parser.add_argument("--sample-id", required=True, help="Sample identifier")
    parser.add_argument("--platform", choices=["illumina", "ont"], default="illumina", help="Sequencing platform")
    parser.add_argument("--primer-bed", default=None, help="Optional primer scheme BED file")
    parser.add_argument("--bcftools-raw-vcf", default=None, help="Optional pre-min_freq-filtered bcftools BCF/VCF for candidate large insertion re-scoring")
    parser.add_argument("--primer-tolerance", type=int, default=5, help="Primer clip tolerance in bp")
    parser.add_argument("--min-map-qual", type=int, default=20, help="Minimum MAPQ for primary reads")
    parser.add_argument("--min-base-qual", type=int, default=15, help="Minimum base quality for interior depth depletion checks")
    parser.add_argument("--min-coverage", type=int, default=10, help="Minimum effective depth for calling")
    parser.add_argument("--min-consensus-depth", type=int, default=None, help="Minimum effective depth for consensus promotion")
    parser.add_argument("--min-freq", type=float, default=0.20, help="Minimum AF to report variant")
    parser.add_argument("--min-consensus-freq", type=float, default=0.50, help="Strict majority AF for consensus insertion promotion")
    parser.add_argument("--min-variant-qual", type=float, default=20.0, help="Minimum bcftools QUAL for standard insertion trigger")
    parser.add_argument("--min-large-indel-len", type=int, default=35, help="Minimum large deletion length (bp)")
    parser.add_argument("--min-large-ins-len", type=int, default=15, help="Minimum insertion length (bp) for competitive haplotype re-scoring")
    parser.add_argument("--max-large-indel-len", type=int, default=500, help="Maximum indel length promoted to consensus (bp)")
    parser.add_argument("--max-di-junction-len", type=int, default=8000, help="Maximum junction span logged as DI_JUNCTION (bp)")
    parser.add_argument("--min-large-indel-consensus-freq", type=float, default=0.60, help="Strict majority AF for consensus deletion promotion")
    parser.add_argument("--min-large-indel-reads", type=int, default=10, help="Minimum supporting junction reads")
    parser.add_argument("--max-rescore-reads", type=int, default=4000, help="Deterministic read cap per local re-scoring cluster")
    parser.add_argument("--seed", type=int, default=42, help="Fixed RNG seed for deterministic subsampling")
    parser.add_argument("--threads", type=int, default=1, help="Threads for local bwa/minimap2 re-scoring")
    parser.add_argument("--vcf-out", required=True, help="Output VCF path for detected large indels & DI junctions")
    parser.add_argument("--json-out", required=True, help="Output structured JSON summary path")
    return parser.parse_args()


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def parse_fasta(path):
    refs = {}
    order = []
    cur = None
    chunks = []
    with open(path, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur is not None:
                    refs[cur] = "".join(chunks).upper()
                cur = line[1:].split()[0]
                order.append(cur)
                chunks = []
            else:
                chunks.append(line)
        if cur is not None:
            refs[cur] = "".join(chunks).upper()
    return refs, order


def parse_primer_boundaries(primer_bed_path):
    """Return per-contig primer intervals and side-specific cut coordinates (1-based)."""
    primers_by_contig = defaultdict(list)
    if not primer_bed_path or not os.path.exists(primer_bed_path):
        return primers_by_contig

    side_re = re.compile(r"[-_](LEFT|RIGHT|FORWARD|REVERSE|FWD|REV|F|R|L)(?:[-_](?:alt)?\d+)?$", re.IGNORECASE)
    with open(primer_bed_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start_0b = int(parts[1])
            end_0b = int(parts[2])
            name = parts[3].strip() if len(parts) >= 4 else ""
            strand = parts[5].strip() if len(parts) >= 6 else "."

            side = None
            if strand == "+":
                side = "left"
            elif strand == "-":
                side = "right"
            else:
                m = side_re.search(name)
                if m:
                    tok = m.group(1).upper()
                    side = "left" if tok in ("LEFT", "FORWARD", "FWD", "F", "L") else "right"

            primers_by_contig[chrom].append({
                "start_1b": start_0b + 1,
                "end_1b": end_0b,
                "side": side,
                "name": name,
            })
    return primers_by_contig


def is_near_primer_boundary(chrom, pos_1b, primers_by_contig, tol=5, side=None):
    """Check if 1-based position is within +/- tol of a primer boundary (optionally side-matched)."""
    for p in primers_by_contig.get(chrom, []):
        if side == "left":
            # Left-clip at first aligned base after a left primer ends at end_1b + 1
            if p["side"] in ("left", None) and (abs(pos_1b - (p["end_1b"] + 1)) <= tol or abs(pos_1b - p["start_1b"]) <= tol):
                return True
        elif side == "right":
            # Right-clip at last aligned base before a right primer starts at start_1b - 1
            if p["side"] in ("right", None) and (abs(pos_1b - (p["start_1b"] - 1)) <= tol or abs(pos_1b - p["end_1b"]) <= tol):
                return True
        else:
            if abs(pos_1b - p["start_1b"]) <= tol or abs(pos_1b - p["end_1b"]) <= tol:
                return True
    return False


def parse_cigar_ops(cigar_str):
    if not cigar_str or cigar_str == "*":
        return []
    return [(int(n), op) for n, op in CIGAR_RE.findall(cigar_str)]


def cigar_geometry(ref_start_1b, ops):
    """Compute reference end (1-based inclusive), query aligned bounds, leading/trailing soft clips, and CIGAR D blocks."""
    ref_pos = ref_start_1b
    q_pos = 0
    left_soft = 0
    right_soft = 0
    left_hard = 0
    q_aligned_start = None
    q_aligned_end = 0
    cigar_dels = []

    for idx, (length, op) in enumerate(ops):
        if op == "H":
            if idx == 0:
                left_hard = length
        elif op == "S":
            if q_aligned_start is None:
                left_soft = length
            else:
                right_soft = length
            q_pos += length
        elif op in ("M", "=", "X"):
            if q_aligned_start is None:
                q_aligned_start = q_pos + left_hard
            ref_pos += length
            q_pos += length
            q_aligned_end = q_pos + left_hard
        elif op == "I":
            if q_aligned_start is None:
                q_aligned_start = q_pos + left_hard
            q_pos += length
            q_aligned_end = q_pos + left_hard
        elif op in ("D", "N"):
            if op == "D":
                # Anchor L = ref_pos - 1, first retained base after del R = ref_pos + length
                cigar_dels.append((ref_pos - 1, ref_pos + length, length))
            ref_pos += length

    ref_end_1b = ref_pos - 1
    if q_aligned_start is None:
        q_aligned_start = left_hard + left_soft
    return {
        "ref_start": ref_start_1b,
        "ref_end": ref_end_1b,
        "left_soft": left_soft,
        "right_soft": right_soft,
        "q_start": q_aligned_start,
        "q_end": q_aligned_end,
        "cigar_dels": cigar_dels,
    }


def left_normalize_deletion(ref_seq, L, R):
    """Canonicalize deletion (L, R) leftward while maintaining identical sequence ref[:L] + ref[R-1:]."""
    ref_len = len(ref_seq)
    L = max(1, min(L, ref_len - 1))
    R = max(L + 2, min(R, ref_len))
    while L > 1 and ref_seq[L - 1] == ref_seq[R - 2]:
        L -= 1
        R -= 1
    return L, R


def microhomology_length(ref_seq, L, R):
    """Compute rightward microhomology length after left-normalization at (L, R)."""
    ref_len = len(ref_seq)
    mh = 0
    while (L + mh) < (R - 1) and (R - 1 + mh) < ref_len and ref_seq[L + mh] == ref_seq[R - 1 + mh]:
        mh += 1
    return mh


def seq_identity(a, b):
    """Ungapped identity over min(len(a), len(b)), ignoring N bases."""
    n = min(len(a), len(b))
    if n == 0:
        return 0.0, 0
    matches = 0
    compared = 0
    for ca, cb in zip(a[:n], b[:n]):
        if ca == "N" or cb == "N":
            continue
        compared += 1
        if ca == cb:
            matches += 1
    if compared == 0:
        return 0.0, 0
    return matches / compared, compared


def build_kmer_index(ref_seq, k=11):
    idx = defaultdict(list)
    n = len(ref_seq)
    for i in range(0, n - k + 1):
        kmer = ref_seq[i : i + k]
        if "N" not in kmer:
            idx[kmer].append(i)
    return idx


def consensus_overhang(seqs, from_right=False, max_len=50):
    """Build simple per-position majority consensus of soft-clipped overhang sequences."""
    if not seqs:
        return ""
    trimmed = []
    for s in seqs:
        if from_right:
            trimmed.append(s[-max_len:])
        else:
            trimmed.append(s[:max_len])
    max_l = max(len(s) for s in trimmed)
    out = []
    for i in range(max_l):
        counts = defaultdict(int)
        for s in trimmed:
            if from_right:
                pos = len(s) - 1 - i
                if pos >= 0:
                    counts[s[pos]] += 1
            else:
                if i < len(s):
                    counts[s[i]] += 1
        total = sum(counts.values())
        if total < max(2, len(trimmed) // 5):
            break
        best_base = max(counts.items(), key=lambda kv: (kv[1], kv[0]))[0]
        out.append(best_base)
    if from_right:
        out.reverse()
    return "".join(out)


def subcluster_overhang_entries(entries, from_right=False, min_cluster_size=3):
    """Split mixed overhangs at a shared breakpoint (e.g. stacked deletions sharing L or R) into coherent subclusters."""
    subclusters = []  # list of (seed_sig, list_of_entries)
    sig_len = 12
    for item in entries:
        ov = item[2]
        if len(ov) < sig_len:
            continue
        sig = ov[-sig_len:] if from_right else ov[:sig_len]
        placed = False
        for seed_sig, bucket in subclusters:
            ident, cmp_n = seq_identity(sig, seed_sig)
            if cmp_n >= 10 and ident >= 0.80:
                bucket.append(item)
                placed = True
                break
        if not placed:
            subclusters.append((sig, [item]))
    return [bucket for _sig, bucket in subclusters if len(bucket) >= min_cluster_size]


def find_distal_matches_right_clip(ref_seq, kmer_idx, clip_L, overhang, min_len, max_len, k=11):
    """Find candidate R positions matching a right-clip overhang at clip_L."""
    ov_len = len(overhang)
    if ov_len < 12:
        return [], []

    candidate_r_0b = set()
    # Query multiple seeds along the first 45 bp of overhang
    seed_offsets = list(range(0, min(ov_len - k + 1, 36), 3))
    if not seed_offsets and ov_len >= k:
        seed_offsets = [0]
    for off in seed_offsets:
        kmer = overhang[off : off + k]
        for hit_0b in kmer_idx.get(kmer, ()):
            r0 = hit_0b - off
            if 0 <= r0 < len(ref_seq) - 10:
                candidate_r_0b.add(r0)

    del_hits = []
    dup_hits = []
    ref_len = len(ref_seq)
    for r0 in candidate_r_0b:
        R = r0 + 1  # 1-based first base after deletion
        cmp_len = min(ov_len, ref_len - r0)
        if cmp_len < 12:
            continue
        ident, compared = seq_identity(overhang[:cmp_len], ref_seq[r0 : r0 + cmp_len])
        if compared < 12 or ident < 0.90:
            continue

        if R > clip_L:
            del_len = R - clip_L - 1
            if min_len <= del_len <= max_len:
                del_hits.append((R, ident, compared))
        else:
            dup_len = clip_L - R + 1
            if min_len <= dup_len <= max_len and compared >= 15:
                dup_hits.append((R, ident, compared))

    del_hits.sort(key=lambda x: (-x[1], -x[2], x[0]))
    dup_hits.sort(key=lambda x: (-x[1], -x[2], x[0]))
    return del_hits, dup_hits


def find_distal_matches_left_clip(ref_seq, kmer_idx, clip_R, overhang, min_len, max_len, k=11):
    """Find candidate L positions matching a left-clip overhang at clip_R."""
    ov_len = len(overhang)
    if ov_len < 12:
        return [], []

    candidate_l_1b = set()
    # Query seeds anchored near the right end of overhang (closest to clip_R)
    start_min = max(0, ov_len - 45)
    seed_offsets = list(range(ov_len - k, start_min - 1, -3))
    if not seed_offsets and ov_len >= k:
        seed_offsets = [ov_len - k]
    for off in seed_offsets:
        kmer = overhang[off : off + k]
        dist_from_end = ov_len - off
        for hit_0b in kmer_idx.get(kmer, ()):
            # L (1-based last base before deletion) = hit_0b + dist_from_end
            L = hit_0b + dist_from_end
            if 10 < L <= len(ref_seq):
                candidate_l_1b.add(L)

    del_hits = []
    dup_hits = []
    for L in candidate_l_1b:
        cmp_len = min(ov_len, L)
        if cmp_len < 12:
            continue
        ident, compared = seq_identity(overhang[ov_len - cmp_len :], ref_seq[L - cmp_len : L])
        if compared < 12 or ident < 0.90:
            continue

        if L < clip_R:
            del_len = clip_R - L - 1
            if min_len <= del_len <= max_len:
                del_hits.append((L, ident, compared))
        else:
            dup_len = L - clip_R + 1
            if min_len <= dup_len <= max_len and compared >= 15:
                dup_hits.append((L, ident, compared))

    del_hits.sort(key=lambda x: (-x[1], -x[2], x[0]))
    dup_hits.sort(key=lambda x: (-x[1], -x[2], x[0]))
    return del_hits, dup_hits


def scan_bam_candidates(
    bam_path,
    refs,
    primers_by_contig,
    platform,
    min_map_qual,
    primer_tolerance,
    min_large_indel_len,
    max_di_junction_len,
    min_large_indel_reads,
    min_freq=0.20,
    max_large_indel_len=500,
):
    """Single-pass SAM scan extracting CIGAR D, SA:Z: splits, soft-clip clusters, local depth bins, and WT TLEN stats."""
    # Per-contig structures
    raw_junctions = defaultdict(lambda: defaultdict(lambda: {
        "left_reads": set(),
        "right_reads": set(),
        "span_reads": set(),
        "fwd_reads": set(),
        "rev_reads": set(),
        "tlen_vals": [],
        "sa_reads": set(),
        "cigar_reads": set(),
    }))
    raw_dups = defaultdict(lambda: defaultdict(lambda: {
        "reads": set(),
        "fwd_reads": set(),
        "rev_reads": set(),
    }))

    # Soft-clip buckets: clips[chrom][pos] = list of (read_key, is_rev, overhang, tlen)
    right_clips = defaultdict(lambda: defaultdict(list))
    left_clips = defaultdict(lambda: defaultdict(list))

    # Fast 100-bp binned primary read-coverage counter (zero extra I/O) for rough-AF pre-filtering
    BIN_SIZE = 100
    depth_bins = {c: [0] * ((len(seq) // BIN_SIZE) + 2) for c, seq in refs.items()}

    # Local WT paired-end TLEN distribution per contig
    wt_tlens = defaultdict(list)

    # Track already-seen (chrom, read_key) for primary vs supplementary deduplication
    seen_primary = set()

    # Include 0x800 if present (we deduplicate strictly by (qname, mate)), drop unmap/secondary/qcfail/dup (0x704)
    cmd = ["samtools", "view", "-F", "0x704", bam_path]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, bufsize=1 << 20)

    primer_clip_tol = max(5, int(primer_tolerance))

    try:
        for line in proc.stdout:
            if not line or line[0] == "@":
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 11:
                continue

            flag = int(parts[1])
            chrom = parts[2]
            if chrom not in refs:
                continue

            is_supp = bool(flag & 0x800)
            mapq = int(parts[4])
            if not is_supp and mapq < min_map_qual:
                continue

            qname = parts[0]
            mate_id = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
            read_key = (qname, mate_id)
            is_rev = bool(flag & 0x10)
            strand_ch = "-" if is_rev else "+"

            pos_1b = int(parts[3])
            cigar_str = parts[5]
            tlen = abs(int(parts[8]))
            seq = parts[9].upper()
            if seq == "*" or not seq:
                continue

            ops = parse_cigar_ops(cigar_str)
            if not ops:
                continue
            geom = cigar_geometry(pos_1b, ops)
            ref_seq = refs[chrom]

            # Accumulate approximate read depth across covered 100-bp bins for primary alignments
            if not is_supp:
                b_start = max(0, (geom["ref_start"] - 1) // BIN_SIZE)
                b_end = min(len(depth_bins[chrom]) - 1, max(0, (geom["ref_end"] - 1) // BIN_SIZE))
                cbins = depth_bins[chrom]
                for bi in range(b_start, b_end + 1):
                    cbins[bi] += 1

            # Record WT proper-pair TLEN baseline from unclipped/cleanly mapped primary reads
            if (
                not is_supp
                and platform == "illumina"
                and (flag & 0x2)
                and 50 <= tlen <= 2000
                and geom["left_soft"] < 10
                and geom["right_soft"] < 10
                and len(wt_tlens[chrom]) < 5000
            ):
                wt_tlens[chrom].append(tlen)

            # 1. Direct CIGAR D spanning deletions >= min_large_indel_len
            for del_L, del_R, del_len in geom["cigar_dels"]:
                if min_large_indel_len <= del_len <= max_di_junction_len and del_L >= 1 and del_R <= len(ref_seq):
                    nL, nR = left_normalize_deletion(ref_seq, del_L, del_R)
                    rec = raw_junctions[chrom][(nL, nR)]
                    rec["span_reads"].add(read_key)
                    rec["cigar_reads"].add(read_key)
                    if is_rev:
                        rec["rev_reads"].add(read_key)
                    else:
                        rec["fwd_reads"].add(read_key)
                    if tlen > 0:
                        rec["tlen_vals"].append(tlen)

            # 2. Parse SA:Z: split alignments on primary records (avoid double-counting 0x800)
            if not is_supp and (chrom, read_key) not in seen_primary:
                seen_primary.add((chrom, read_key))
                sa_val = None
                for tag in parts[11:]:
                    if tag.startswith("SA:Z:"):
                        sa_val = tag[5:]
                        break

                if sa_val:
                    for entry in sa_val.split(";"):
                        if not entry:
                            continue
                        sa_parts = entry.split(",")
                        if len(sa_parts) < 5:
                            continue
                        sa_chrom, sa_pos_s, sa_strand, sa_cigar, sa_mapq_s = sa_parts[:5]
                        if sa_chrom != chrom or sa_strand != strand_ch:
                            continue
                        try:
                            sa_pos_1b = int(sa_pos_s)
                        except ValueError:
                            continue
                        sa_ops = parse_cigar_ops(sa_cigar)
                        if not sa_ops:
                            continue
                        sa_geom = cigar_geometry(sa_pos_1b, sa_ops)

                        # Order the two segments by query coordinate (note: same strand -> same query direction)
                        seg_a, seg_b = (geom, sa_geom) if geom["q_start"] <= sa_geom["q_start"] else (sa_geom, geom)
                        q_gap = seg_b["q_start"] - seg_a["q_end"]
                        # Allow small microhomology overlap (up to 25 bp) or small unaligned gap (up to 10 bp)
                        if not (-25 <= q_gap <= 10):
                            continue

                        q_ov = max(0, -q_gap)
                        if seg_b["ref_start"] > seg_a["ref_end"] - q_ov:
                            L_raw = seg_a["ref_end"] - q_ov
                            R_raw = seg_b["ref_start"]
                            del_len = R_raw - L_raw - 1
                            if min_large_indel_len <= del_len <= max_di_junction_len and L_raw >= 1 and R_raw <= len(ref_seq):
                                nL, nR = left_normalize_deletion(ref_seq, L_raw, R_raw)
                                rec = raw_junctions[chrom][(nL, nR)]
                                # Record side based on which segment is primary
                                if seg_a is geom:
                                    rec["left_reads"].add(read_key)
                                else:
                                    rec["right_reads"].add(read_key)
                                rec["sa_reads"].add(read_key)
                                if is_rev:
                                    rec["rev_reads"].add(read_key)
                                else:
                                    rec["fwd_reads"].add(read_key)
                                if tlen > 0:
                                    rec["tlen_vals"].append(tlen)
                        else:
                            # Tandem duplication signature: seg_b maps upstream of or overlapping seg_a end
                            dup_start = seg_b["ref_start"]
                            dup_end = seg_a["ref_end"] - q_ov
                            dup_len = dup_end - dup_start + 1
                            if min_large_indel_len <= dup_len <= max_di_junction_len and dup_start >= 1 and dup_end <= len(ref_seq):
                                drec = raw_dups[chrom][(dup_start, dup_end)]
                                drec["reads"].add(read_key)
                                if is_rev:
                                    drec["rev_reads"].add(read_key)
                                else:
                                    drec["fwd_reads"].add(read_key)

            # 3. Collect soft-clips from primary reads (skip 0x800 to avoid double-counting)
            if not is_supp:
                if geom["right_soft"] >= 12:
                    clip_L = geom["ref_end"]
                    overhang = seq[len(seq) - geom["right_soft"] :]
                    if len(overhang) >= 12 and clip_L < len(ref_seq):
                        local_ref = ref_seq[clip_L : clip_L + len(overhang)]
                        local_id, _ = seq_identity(overhang, local_ref)
                        # Refinement #2(a): suppress primer-boundary soft-clips matching contiguous reference
                        if not (
                            is_near_primer_boundary(chrom, clip_L, primers_by_contig, tol=primer_clip_tol, side="right")
                            and local_id >= 0.80
                        ):
                            right_clips[chrom][clip_L].append((read_key, is_rev, overhang, tlen, local_id))

                if geom["left_soft"] >= 12:
                    clip_R = geom["ref_start"]
                    overhang = seq[: geom["left_soft"]]
                    if len(overhang) >= 12 and clip_R > 1:
                        lstart = max(0, clip_R - 1 - len(overhang))
                        local_ref = ref_seq[lstart : clip_R - 1]
                        cmp_ov = overhang[len(overhang) - len(local_ref) :]
                        local_id, _ = seq_identity(cmp_ov, local_ref)
                        if not (
                            is_near_primer_boundary(chrom, clip_R, primers_by_contig, tol=primer_clip_tol, side="left")
                            and local_id >= 0.80
                        ):
                            left_clips[chrom][clip_R].append((read_key, is_rev, overhang, tlen, local_id))
    finally:
        proc.stdout.close()
        stderr_out = proc.stderr.read()
        proc.stderr.close()
        ret = proc.wait()
        if ret != 0:
            raise RuntimeError(f"samtools view failed on {bam_path}: {stderr_out}")

    # Match soft-clip pileup clusters against reference k-mer index
    orphan_candidates = defaultdict(list)
    min_clip_cluster = max(3, min_large_indel_reads // 3)

    for chrom, ref_seq in refs.items():
        if not right_clips[chrom] and not left_clips[chrom]:
            continue
        kmer_idx = build_kmer_index(ref_seq, k=11)

        # Cluster nearby right-clip positions (+/- 2 bp) around local peak
        def cluster_clip_positions(pos_map):
            sorted_pos = sorted(pos_map.keys())
            clusters = []
            for p in sorted_pos:
                if not clusters or p - clusters[-1][-1] > 2:
                    clusters.append([p])
                else:
                    clusters[-1].append(p)
            result = []
            for grp in clusters:
                peak_pos = max(grp, key=lambda x: len(pos_map[x]))
                entries = []
                seen_rk = set()
                for x in grp:
                    for item in pos_map[x]:
                        if item[0] not in seen_rk:
                            seen_rk.add(item[0])
                            entries.append(item)
                if len(entries) >= min_clip_cluster:
                    result.append((peak_pos, entries))
            return result

        for clip_L, raw_entries in cluster_clip_positions(right_clips[chrom]):
            for entries in subcluster_overhang_entries(raw_entries, from_right=False, min_cluster_size=min_clip_cluster):
                ov_cons = consensus_overhang([e[2] for e in entries], from_right=False, max_len=55)
                if len(ov_cons) < 12:
                    continue
                local_ref = ref_seq[clip_L : clip_L + len(ov_cons)]
                local_id, _ = seq_identity(ov_cons, local_ref)

                del_hits, dup_hits = find_distal_matches_right_clip(
                    ref_seq, kmer_idx, clip_L, ov_cons, min_large_indel_len, max_di_junction_len
                )
                # Refinement #2(b): if local_id >= 0.90, keep only distal matches with strictly higher identity
                if local_id >= 0.90:
                    del_hits = [h for h in del_hits if h[1] > local_id]
                    dup_hits = [h for h in dup_hits if h[1] > local_id]

                matched_any = False
                if del_hits:
                    matched_any = True
                    best_R = del_hits[0][0]
                    nL, nR = left_normalize_deletion(ref_seq, clip_L, best_R)
                    rec = raw_junctions[chrom][(nL, nR)]
                    for rk, is_rev, _ov, tlen, _lid in entries:
                        rec["left_reads"].add(rk)
                        if is_rev:
                            rec["rev_reads"].add(rk)
                        else:
                            rec["fwd_reads"].add(rk)
                        if tlen > 0:
                            rec["tlen_vals"].append(tlen)
                elif dup_hits:
                    matched_any = True
                    best_R = dup_hits[0][0]
                    drec = raw_dups[chrom][(best_R, clip_L)]
                    for rk, is_rev, _ov, _tl, _lid in entries:
                        drec["reads"].add(rk)
                        if is_rev:
                            drec["rev_reads"].add(rk)
                        else:
                            drec["fwd_reads"].add(rk)

                if not matched_any and local_id < 0.85 and len(entries) >= min_large_indel_reads:
                    if not is_near_primer_boundary(chrom, clip_L, primers_by_contig, tol=primer_clip_tol, side="right"):
                        orphan_candidates[chrom].append({
                            "position": clip_L,
                            "side": "right",
                            "clipped_reads": len(entries),
                            "overhang": ov_cons[:40],
                        })

        for clip_R, raw_entries in cluster_clip_positions(left_clips[chrom]):
            for entries in subcluster_overhang_entries(raw_entries, from_right=True, min_cluster_size=min_clip_cluster):
                ov_cons = consensus_overhang([e[2] for e in entries], from_right=True, max_len=55)
                if len(ov_cons) < 12:
                    continue
                lstart = max(0, clip_R - 1 - len(ov_cons))
                local_ref = ref_seq[lstart : clip_R - 1]
                cmp_ov = ov_cons[len(ov_cons) - len(local_ref) :]
                local_id, _ = seq_identity(cmp_ov, local_ref)

                del_hits, dup_hits = find_distal_matches_left_clip(
                    ref_seq, kmer_idx, clip_R, ov_cons, min_large_indel_len, max_di_junction_len
                )
                if local_id >= 0.90:
                    del_hits = [h for h in del_hits if h[1] > local_id]
                    dup_hits = [h for h in dup_hits if h[1] > local_id]

                matched_any = False
                if del_hits:
                    matched_any = True
                    best_L = del_hits[0][0]
                    nL, nR = left_normalize_deletion(ref_seq, best_L, clip_R)
                    rec = raw_junctions[chrom][(nL, nR)]
                    for rk, is_rev, _ov, tlen, _lid in entries:
                        rec["right_reads"].add(rk)
                        if is_rev:
                            rec["rev_reads"].add(rk)
                        else:
                            rec["fwd_reads"].add(rk)
                        if tlen > 0:
                            rec["tlen_vals"].append(tlen)
                elif dup_hits:
                    matched_any = True
                    best_L = dup_hits[0][0]
                    drec = raw_dups[chrom][(clip_R, best_L)]
                    for rk, is_rev, _ov, _tl, _lid in entries:
                        drec["reads"].add(rk)
                        if is_rev:
                            drec["rev_reads"].add(rk)
                        else:
                            drec["fwd_reads"].add(rk)

                if not matched_any and local_id < 0.85 and len(entries) >= min_large_indel_reads:
                    if not is_near_primer_boundary(chrom, clip_R, primers_by_contig, tol=primer_clip_tol, side="left"):
                        orphan_candidates[chrom].append({
                            "position": clip_R,
                            "side": "left",
                            "clipped_reads": len(entries),
                            "overhang": ov_cons[-40:],
                        })

    # Merge micro-jittered candidate breakpoints:
    # - +/- 3 bp on both L and R for consensus-window deletions (<= max_large_indel_len)
    # - +/- 10 bp on both L and R for kilobase DI junctions (> max_large_indel_len) to collapse junction micro-indel jitter
    merged_junctions = {}
    for chrom, jmap in raw_junctions.items():
        items = sorted(
            jmap.items(),
            key=lambda kv: -(len(kv[1]["left_reads"] | kv[1]["right_reads"] | kv[1]["span_reads"])),
        )
        kept = []
        for (L, R), ev in items:
            del_len = R - L - 1
            merge_tol = 10 if del_len > max_large_indel_len else 3
            merged = False
            for k_L, k_R, k_ev in kept:
                k_tol = 10 if (k_R - k_L - 1) > max_large_indel_len else 3
                tol = max(merge_tol, k_tol) if (del_len > max_large_indel_len and (k_R - k_L - 1) > max_large_indel_len) else 3
                if abs(L - k_L) <= tol and abs(R - k_R) <= tol:
                    k_ev["left_reads"] |= ev["left_reads"]
                    k_ev["right_reads"] |= ev["right_reads"]
                    k_ev["span_reads"] |= ev["span_reads"]
                    k_ev["fwd_reads"] |= ev["fwd_reads"]
                    k_ev["rev_reads"] |= ev["rev_reads"]
                    k_ev["sa_reads"] |= ev["sa_reads"]
                    k_ev["cigar_reads"] |= ev["cigar_reads"]
                    k_ev["tlen_vals"].extend(ev["tlen_vals"])
                    merged = True
                    break
            if not merged:
                kept.append((L, R, ev))

        def _est_local_dp(chrom_name, p1, p2):
            cb = depth_bins[chrom_name]
            b1 = max(0, min(len(cb) - 1, (p1 - 1) // BIN_SIZE))
            b2 = max(0, min(len(cb) - 1, (p2 - 1) // BIN_SIZE))
            # Each read spans ~1.5-2 bins, so average flank bin count approximates local spanning depth
            return max(1, (cb[b1] + cb[b2]) // 2)

        rough_af_floor = max(0.03, min(0.10, min_freq * 0.25))
        valid_kept = []
        for L, R, ev in kept:
            all_reads = ev["left_reads"] | ev["right_reads"] | ev["span_reads"]
            if len(all_reads) < min_large_indel_reads:
                continue
            # Require both strands
            if len(ev["fwd_reads"]) == 0 or len(ev["rev_reads"]) == 0:
                continue
            # Require bidirectional support: either spanning CIGAR/SA or both left- and right-side clips
            has_bidir = (len(ev["span_reads"]) > 0) or (len(ev["left_reads"]) > 0 and len(ev["right_reads"]) > 0)
            if not has_bidir:
                continue
            # Fast rough-AF pre-filter: drops ultra-low (<3-5%) background DI/PCR chimeras on 6,000x amplicons
            local_dp = max(len(all_reads), _est_local_dp(chrom, L, R))
            if (len(all_reads) / local_dp) < rough_af_floor:
                continue
            valid_kept.append((L, R, ev))

        if valid_kept:
            merged_junctions[chrom] = valid_kept

    # Summarize high-frequency informational tandem duplication candidates (>= 10% local depth & both strands)
    tandem_dups = []
    dup_af_floor = max(0.10, min_freq * 0.50)
    for chrom, dmap in raw_dups.items():
        items = sorted(dmap.items(), key=lambda kv: -len(kv[1]["reads"]))
        kept_dups = []
        for (s_pos, e_pos), ev in items:
            merged = False
            for ks, ke, kev in kept_dups:
                if abs(s_pos - ks) <= 5 and abs(e_pos - ke) <= 5:
                    kev["reads"] |= ev["reads"]
                    kev["fwd_reads"] |= ev["fwd_reads"]
                    kev["rev_reads"] |= ev["rev_reads"]
                    merged = True
                    break
            if not merged:
                kept_dups.append((s_pos, e_pos, ev))
        cb = depth_bins[chrom]
        for s_pos, e_pos, ev in kept_dups:
            if len(ev["reads"]) >= min_large_indel_reads and len(ev["fwd_reads"]) > 0 and len(ev["rev_reads"]) > 0:
                b1 = max(0, min(len(cb) - 1, (s_pos - 1) // BIN_SIZE))
                b2 = max(0, min(len(cb) - 1, (e_pos - 1) // BIN_SIZE))
                local_dp = max(len(ev["reads"]), (cb[b1] + cb[b2]) // 2)
                if (len(ev["reads"]) / local_dp) >= dup_af_floor:
                    tandem_dups.append({
                        "reference": chrom,
                        "start": s_pos,
                        "end": e_pos,
                        "length": e_pos - s_pos + 1,
                        "supporting_reads": len(ev["reads"]),
                        "adf": len(ev["fwd_reads"]),
                        "adr": len(ev["rev_reads"]),
                        "warning": "TANDEM_DUPLICATION_SIGNATURE",
                    })

    # Validate orphan soft-clip warnings against local depth (>= 30% clipped reads)
    orphan_warnings = []
    for chrom, cand_list in orphan_candidates.items():
        # Suppress orphan warnings near any valid deletion breakpoint (+/- 10 bp)
        valid_bps = set()
        for L, R, _ev in merged_junctions.get(chrom, []):
            valid_bps.add(L)
            valid_bps.add(R)
        # If a primer scheme defines an amplified callable span, suppress terminal read-through
        # orphan clips strictly outside the outer primers (unamplified 5'/3' genome tails)
        c_primers = primers_by_contig.get(chrom, [])
        left_ends = [p["end_1b"] + 1 for p in c_primers if p["side"] == "left"]
        right_starts = [p["start_1b"] - 1 for p in c_primers if p["side"] == "right"]
        callable_min = min(left_ends) if left_ends else None
        callable_max = max(right_starts) if right_starts else None
        for cand in cand_list:
            pos = cand["position"]
            if callable_min is not None and pos < callable_min:
                continue
            if callable_max is not None and pos > callable_max:
                continue
            if any(abs(pos - bp) <= 10 for bp in valid_bps):
                continue
            region = f"{chrom}:{pos}-{pos}"
            cnt_res = subprocess.run(
                ["samtools", "view", "-c", "-F", "0xF04", "-q", str(min_map_qual), bam_path, region],
                capture_output=True,
                text=True,
                check=True,
            )
            total_dp = int(cnt_res.stdout.strip() or "0")
            if total_dp <= 0:
                continue
            frac = cand["clipped_reads"] / total_dp
            if frac >= 0.30:
                orphan_warnings.append({
                    "reference": chrom,
                    "position": pos,
                    "side": cand["side"],
                    "clipped_reads": cand["clipped_reads"],
                    "total_depth": total_dp,
                    "clip_fraction": round(frac, 4),
                    "overhang_sample": cand["overhang"],
                    "warning": "ORPHAN_SOFTCLIP_PILEUP",
                })

    wt_median_tlen = {}
    for chrom, vals in wt_tlens.items():
        if len(vals) >= 10:
            wt_median_tlen[chrom] = float(statistics.median(vals))

    return merged_junctions, tandem_dups, orphan_warnings, wt_median_tlen


def cluster_overlapping_junctions(junctions, max_large_indel_len=500):
    """Group consensus-window junctions (<= max_large_indel_len) by overlapping spans,
    while keeping DI junctions (> max_large_indel_len) in separate clusters so kilobase
    DI junctions never transitively chain onto smaller biological deletions."""
    if not junctions:
        return []
    cons_window = [x for x in junctions if (x[1] - x[0] - 1) <= max_large_indel_len]
    di_window = [x for x in junctions if (x[1] - x[0] - 1) > max_large_indel_len]

    clusters = []
    if cons_window:
        ordered = sorted(cons_window, key=lambda x: (x[0], x[1]))
        clusters.append([ordered[0]])
        cur_end = ordered[0][1] - 1
        for item in ordered[1:]:
            L, R, _ev = item
            del_start = L + 1
            del_end = R - 1
            if del_start <= cur_end + 5:
                clusters[-1].append(item)
                cur_end = max(cur_end, del_end)
            else:
                clusters.append([item])
                cur_end = del_end

    # Score each DI junction independently against REF so kilobase DI windows stay crisp and unbiased
    for item in sorted(di_window, key=lambda x: (x[0], x[1])):
        clusters.append([item])

    return clusters


def extract_cluster_reads(bam_path, chrom, cluster, ref_len, min_map_qual, max_reads, seed):
    """Extract unique reads covering breakpoint windows of a cluster and deterministically subsample."""
    min_L = min(x[0] for x in cluster)
    max_R = max(x[1] for x in cluster)

    # Pull breakpoint-flanking windows (avoids flooding huge DI interiors with irrelevant WT reads)
    if max_R - min_L <= 1000:
        intervals = [(max(1, min_L - 400), min(ref_len, max_R + 400))]
    else:
        raw_ints = []
        for L, R, _ev in cluster:
            raw_ints.append((max(1, L - 400), min(ref_len, L + 400)))
            raw_ints.append((max(1, R - 400), min(ref_len, R + 400)))
        raw_ints.sort()
        intervals = [raw_ints[0]]
        for s, e in raw_ints[1:]:
            if s <= intervals[-1][1] + 1:
                intervals[-1] = (intervals[-1][0], max(intervals[-1][1], e))
            else:
                intervals.append((s, e))

    reads_by_key = {}
    for s, e in intervals:
        region = f"{chrom}:{s}-{e}"
        res = subprocess.run(
            ["samtools", "view", "-F", "0x704", bam_path, region],
            capture_output=True,
            text=True,
            check=True,
        )
        for line in res.stdout.splitlines():
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 10:
                continue
            flag = int(parts[1])
            is_supp = bool(flag & 0x800)
            mapq = int(parts[4])
            if is_supp or mapq < min_map_qual:
                continue
            seq = parts[9].upper()
            if seq == "*" or len(seq) < 30:
                continue
            qname = parts[0]
            mate_id = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
            rk = (qname, mate_id)
            if rk not in reads_by_key:
                is_rev = bool(flag & 0x10)
                reads_by_key[rk] = {
                    "id": f"{qname}__m{mate_id}",
                    "seq": seq,
                    "is_rev": is_rev,
                }

    ordered_keys = sorted(reads_by_key.keys())
    total_extracted = len(ordered_keys)
    subsampled = False
    if total_extracted > max_reads:
        rng = random.Random(seed)
        ordered_keys = sorted(rng.sample(ordered_keys, max_reads))
        subsampled = True

    return [reads_by_key[k] for k in ordered_keys], total_extracted, subsampled


def align_reads_to_mini_haplotype(hap_fasta, reads_fasta, platform, threads):
    """Align reads to a single mini-haplotype FASTA and return best (AS, aln_start_1b, aln_end_1b) per read_id."""
    if platform == "illumina":
        subprocess.run(
            ["bwa", "index", hap_fasta],
            stdout=subprocess.DEVNULL,
            stderr=subprocess.DEVNULL,
            check=True,
        )
        cmd = ["bwa", "mem", "-t", str(max(1, threads)), "-T", "15", hap_fasta, reads_fasta]
    else:
        cmd = ["minimap2", "-ax", "map-ont", "--secondary=no", "-t", str(max(1, threads)), hap_fasta, reads_fasta]

    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, check=True)
    best = {}
    for line in res.stdout.splitlines():
        if not line or line[0] == "@":
            continue
        parts = line.split("\t")
        if len(parts) < 11:
            continue
        flag = int(parts[1])
        if flag & 0x4:
            continue
        if flag & 0x100:
            continue
        rid = parts[0]
        pos_1b = int(parts[3])
        ops = parse_cigar_ops(parts[5])
        if not ops:
            continue
        geom = cigar_geometry(pos_1b, ops)

        as_score = None
        for tag in parts[11:]:
            if tag.startswith("AS:i:"):
                try:
                    as_score = int(tag[5:])
                except ValueError:
                    as_score = None
                break
        if as_score is None:
            continue

        prev = best.get(rid)
        if prev is None or as_score > prev[0]:
            best[rid] = (as_score, geom["ref_start"], geom["ref_end"])
    return best


def compute_interior_depth_ratio(
    bam_path,
    chrom,
    L,
    R,
    ref_len,
    min_map_qual,
    min_base_qual,
    excluded_intervals=None,
):
    """Measure median non-deletion (M/=/X) base depth inside [L+1..R-1] relative to +/- 100 bp flanks.

    Uses samtools depth WITHOUT -J so CIGAR D operations count as 0 depth. Genuine viral
    deletions exhibit strong interior depletion (ratio ~= 1 - AF), whereas intragenic
    transpositions or tandem duplications masquerading as deletions retain ~100% interior
    depth (ratio >= 0.85-1.10).
    """
    del_start = L + 1
    del_end = R - 1
    del_len = del_end - del_start + 1
    pad = min(10, max(0, (del_len - 10) // 4))
    int_s = del_start + pad
    int_e = del_end - pad
    if int_e < int_s:
        int_s, int_e = del_start, del_end

    fl_s = max(1, L - 100)
    fl_e = max(1, L - 10)
    fr_s = min(ref_len, R + 10)
    fr_e = min(ref_len, R + 100)
    region = f"{chrom}:{fl_s}-{fr_e}"
    res = subprocess.run(
        [
            "samtools",
            "depth",
            "-aa",
            "-Q",
            str(min_map_qual),
            "-q",
            str(min_base_qual),
            "-G",
            "0xF04",
            "-r",
            region,
            bam_path,
        ],
        capture_output=True,
        text=True,
        check=True,
    )
    excl = excluded_intervals or []
    flank_depths = []
    int_depths = []
    for line in res.stdout.splitlines():
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        p = int(parts[1])
        d = int(parts[2])
        if int_s <= p <= int_e:
            int_depths.append(d)
        elif (fl_s <= p <= fl_e) or (fr_s <= p <= fr_e):
            if not any(es <= p <= ee for es, ee in excl):
                flank_depths.append(d)

    flank_med = float(statistics.median(flank_depths)) if flank_depths else 0.0
    int_med = float(statistics.median(int_depths)) if int_depths else 0.0
    ratio = (int_med / flank_med) if flank_med > 0 else 0.0
    return flank_med, int_med, ratio


def rescore_cluster(
    bam_path,
    chrom,
    ref_seq,
    cluster,
    primers_by_contig,
    wt_median_tlen,
    args,
):
    """Separately align local reads against REF and each DEL_i mini-haplotype and compute unbiased AFs."""
    ref_len = len(ref_seq)
    min_L = min(x[0] for x in cluster)
    max_R = max(x[1] for x in cluster)

    # Padded mini-haplotype window [L-600, R+600] clamped to contig bounds (Refinement #1)
    win_start = max(1, min_L - 600)
    win_end = min(ref_len, max_R + 600)

    reads, total_extracted, subsampled = extract_cluster_reads(
        bam_path,
        chrom,
        cluster,
        ref_len,
        args.min_map_qual,
        args.max_rescore_reads,
        args.seed,
    )
    if not reads:
        return [], None

    delta_as_min = 5 if args.platform == "illumina" else 10
    min_flank = 10

    read_meta = {r["id"]: r for r in reads}

    with tempfile.TemporaryDirectory() as td:
        reads_fa = os.path.join(td, "reads.fa")
        with open(reads_fa, "w") as f:
            for r in reads:
                f.write(f">{r['id']}\n{r['seq']}\n")

        # 1. Align separately to REF mini-haplotype
        ref_hap_fa = os.path.join(td, "hap_ref.fa")
        ref_win_seq = ref_seq[win_start - 1 : win_end]
        with open(ref_hap_fa, "w") as f:
            f.write(f">REF\n{ref_win_seq}\n")
        aln_by_hap = {"REF": align_reads_to_mini_haplotype(ref_hap_fa, reads_fa, args.platform, args.threads)}

        # 2. Align separately to each candidate DEL_i mini-haplotype
        cand_meta = []
        for idx, (L, R, ev) in enumerate(cluster):
            hap_key = f"DEL_{idx}"
            del_hap_fa = os.path.join(td, f"hap_{hap_key}.fa")
            # ref[:L] + ref[R-1:] restricted to [win_start, win_end]
            del_win_seq = ref_seq[win_start - 1 : L] + ref_seq[R - 1 : win_end]
            with open(del_hap_fa, "w") as f:
                f.write(f">{hap_key}\n{del_win_seq}\n")
            aln_by_hap[hap_key] = align_reads_to_mini_haplotype(del_hap_fa, reads_fa, args.platform, args.threads)

            mh = microhomology_length(ref_seq, L, R)
            junc_pos = L - win_start + 1  # 1-based last base before deletion in DEL_i
            ref_L_pos = L - win_start + 1
            ref_R_pos = R - win_start + 1
            cand_meta.append({
                "key": hap_key,
                "L": L,
                "R": R,
                "del_start": L + 1,
                "del_end": R - 1,
                "del_len": R - L - 1,
                "mh": mh,
                "junc_pos": junc_pos,
                "ref_L_pos": ref_L_pos,
                "ref_R_pos": ref_R_pos,
                "ev": ev,
            })

    min_cons_depth = args.min_consensus_depth if args.min_consensus_depth is not None else args.min_coverage
    min_base_qual = getattr(args, "min_base_qual", 15)

    def _score_subset(active_meta):
        """Competitively classify reads across REF and active_meta DEL_i haplotypes."""
        if not active_meta:
            return []
        for cm in active_meta:
            cm["ad_del"] = 0
            cm["adf"] = 0
            cm["adr"] = 0
            cm["wt_left"] = 0
            cm["wt_right"] = 0

        del_keys = [c["key"] for c in active_meta]
        cand_by_key = {c["key"]: c for c in active_meta}

        for r in reads:
            rid = r["id"]
            ref_hit = aln_by_hap["REF"].get(rid)
            as_ref = ref_hit[0] if ref_hit is not None else 0

            del_hits = []
            for hk in del_keys:
                hit = aln_by_hap[hk].get(rid)
                del_hits.append((hit[0] if hit is not None else 0, hk, hit))
            del_hits.sort(key=lambda x: -x[0])

            best_del_as, best_del_hk, best_del_hit = del_hits[0]
            second_del_as = del_hits[1][0] if len(del_hits) > 1 else 0

            if (
                best_del_hit is not None
                and (best_del_as - as_ref) >= delta_as_min
                and (best_del_as - second_del_as) >= delta_as_min
            ):
                cm = cand_by_key[best_del_hk]
                mh = cm["mh"]
                aln_s, aln_e = best_del_hit[1], best_del_hit[2]
                if aln_s <= (cm["junc_pos"] - min_flank + 1) and aln_e >= (cm["junc_pos"] + mh + min_flank):
                    cm["ad_del"] += 1
                    if read_meta[rid]["is_rev"]:
                        cm["adr"] += 1
                    else:
                        cm["adf"] += 1
            elif ref_hit is not None and as_ref >= best_del_as:
                aln_s, aln_e = ref_hit[1], ref_hit[2]
                for cm in active_meta:
                    del_hit_i = aln_by_hap[cm["key"]].get(rid)
                    as_del_i = del_hit_i[0] if del_hit_i is not None else 0
                    if (as_ref - as_del_i) < delta_as_min:
                        continue
                    mh = cm["mh"]
                    spans_left = (aln_s <= cm["ref_L_pos"] - min_flank + 1) and (aln_e >= cm["ref_L_pos"] + mh + min_flank)
                    spans_right = (aln_s <= cm["ref_R_pos"] - mh - min_flank) and (aln_e >= cm["ref_R_pos"] + min_flank - 1)
                    if spans_left:
                        cm["wt_left"] += 1
                    if spans_right:
                        cm["wt_right"] += 1

        # Exact per-candidate breakpoint-normalized denominator across competing overlapping alleles:
        # At breakpoint L_i, total molecules = wt_left_i + ad_del_i + sum(ad_del_j where DEL_j disrupts L_i).
        # At breakpoint R_i, total molecules = wt_right_i + ad_del_i + sum(ad_del_j where DEL_j disrupts R_i).
        scored = []
        for idx_i, cm in enumerate(active_meta):
            ad_del = cm["ad_del"]
            if ad_del < args.min_large_indel_reads:
                continue
            if cm["adf"] == 0 or cm["adr"] == 0:
                continue

            other_disrupt_L = 0
            other_disrupt_R = 0
            for idx_j, cm_j in enumerate(active_meta):
                if idx_j == idx_i:
                    continue
                if (cm_j["del_start"] - 1) <= cm["L"] <= cm_j["del_end"]:
                    other_disrupt_L += cm_j["ad_del"]
                if cm_j["del_start"] <= cm["R"] <= (cm_j["del_end"] + 1):
                    other_disrupt_R += cm_j["ad_del"]

            dp_left = cm["wt_left"] + ad_del + other_disrupt_L
            dp_right = cm["wt_right"] + ad_del + other_disrupt_R
            dp_eff = int(round((dp_left + dp_right) / 2.0))
            if dp_eff <= 0 or dp_eff < args.min_coverage:
                continue

            ad_ref_eff = max(0, dp_eff - ad_del - int(round((other_disrupt_L + other_disrupt_R) / 2.0)))
            af = min(1.0, ad_del / dp_eff)
            if af < args.min_freq:
                continue

            ev = cm["ev"]
            is_di = cm["del_len"] > args.max_large_indel_len
            near_primer = (
                is_near_primer_boundary(chrom, cm["L"], primers_by_contig, tol=5)
                or is_near_primer_boundary(chrom, cm["R"], primers_by_contig, tol=5)
            )

            tlen_shift = None
            if args.platform == "illumina" and chrom in wt_median_tlen and len(ev["tlen_vals"]) >= 3:
                tlen_shift = round(float(statistics.median(ev["tlen_vals"])) - wt_median_tlen[chrom], 1)

            caller = "cigar_sa_junction" if (args.platform == "ont" or len(ev["cigar_reads"]) > 0) else "softclip_junction"
            qual = min(999.0, round(10.0 * ad_del * af, 1))

            scored.append({
                "key": cm["key"],
                "reference": chrom,
                "position": cm["L"],
                "del_start": cm["del_start"],
                "del_end": cm["del_end"],
                "del_len": cm["del_len"],
                "ref": ref_seq[cm["L"] - 1 : cm["R"] - 1],
                "alt": ref_seq[cm["L"] - 1],
                "quality": qual,
                "depth": dp_eff,
                "ad_del": ad_del,
                "ad_ref": ad_ref_eff,
                "adf": cm["adf"],
                "adr": cm["adr"],
                "af": round(af, 4),
                "microhomology_len": cm["mh"],
                "tlen_shift": tlen_shift,
                "caller": caller,
                "is_di_junction": is_di,
                "near_primer": near_primer,
                "is_consensus": False,
                "ambiguous_overlap": False,
                "interior_depth_ratio": None,
                "flank_median_depth": None,
                "rescore_extracted_reads": total_extracted,
                "rescore_subsampled": subsampled,
            })
        return scored

    calls = _score_subset(cand_meta)

    # Interior non-deletion depth depletion verification for consensus-window deletions (<= max_large_indel_len):
    # Rejects intragenic transpositions / tandem-repeat relocations that mimic a high-AF deletion
    # at one breakpoint while the supposedly deleted interior retains full (~100%) mapped base depth.
    rejected_keys = set()
    depth_stats_by_key = {}
    non_di_initial = [c for c in calls if not c["is_di_junction"]]
    for c in non_di_initial:
        other_spans = [
            (o["del_start"], o["del_end"])
            for o in non_di_initial
            if o["key"] != c["key"]
        ]
        fmed, imed, ratio = compute_interior_depth_ratio(
            bam_path,
            chrom,
            c["position"],
            c["del_end"] + 1,
            ref_len,
            args.min_map_qual,
            min_base_qual,
            excluded_intervals=other_spans,
        )
        depth_stats_by_key[c["key"]] = (fmed, imed, ratio)
        c["interior_depth_ratio"] = round(ratio, 4)
        c["flank_median_depth"] = round(fmed, 1)
        if fmed >= min_cons_depth and ratio >= 0.85 and c["af"] >= 0.35:
            rejected_keys.add(c["key"])

    if rejected_keys:
        remaining_meta = [cm for cm in cand_meta if cm["key"] not in rejected_keys]
        calls = _score_subset(remaining_meta)
        for c in calls:
            if not c["is_di_junction"]:
                if c["key"] in depth_stats_by_key:
                    fmed, _imed, ratio = depth_stats_by_key[c["key"]]
                else:
                    other_spans = [
                        (o["del_start"], o["del_end"])
                        for o in calls
                        if not o["is_di_junction"] and o["key"] != c["key"]
                    ]
                    fmed, _imed, ratio = compute_interior_depth_ratio(
                        bam_path,
                        chrom,
                        c["position"],
                        c["del_end"] + 1,
                        ref_len,
                        args.min_map_qual,
                        min_base_qual,
                        excluded_intervals=other_spans,
                    )
                c["interior_depth_ratio"] = round(ratio, 4)
                c["flank_median_depth"] = round(fmed, 1)

    # Apply consensus promotion & AMBIGUOUS_OVERLAPPING_DEL rule (Refinement #3)
    # Also enforce interior depletion safety floor (ratio <= 0.70 when flanks >= min_cons_depth)
    # so a non-depleted region can never be deleted from the consensus FASTA.
    def _eligible_for_consensus(c):
        if (
            c["af"] < args.min_large_indel_consensus_freq
            or c["depth"] < min_cons_depth
            or c["ad_del"] < args.min_large_indel_reads
        ):
            return False
        fmed = c.get("flank_median_depth")
        ratio = c.get("interior_depth_ratio")
        if fmed is not None and fmed >= min_cons_depth and ratio is not None and ratio > 0.70:
            return False
        return True

    non_di = [c for c in calls if not c["is_di_junction"]]
    ambiguous_region = None

    if len(non_di) >= 2:
        sum_af = sum(c["af"] for c in non_di)
        max_af = max(c["af"] for c in non_di)
        if sum_af >= args.min_large_indel_consensus_freq and max_af < args.min_large_indel_consensus_freq:
            for c in non_di:
                c["is_consensus"] = False
                c["ambiguous_overlap"] = True
            ambiguous_region = {
                "reference": chrom,
                "start": min(c["del_start"] for c in non_di),
                "end": max(c["del_end"] for c in non_di),
                "combined_af": round(sum_af, 4),
                "depth": max(c["depth"] for c in non_di),
                "ad_ref": min(c["ad_ref"] for c in non_di),
                "competing_deletions": [
                    {
                        "position": c["position"],
                        "del_start": c["del_start"],
                        "del_end": c["del_end"],
                        "length": c["del_len"],
                        "af": c["af"],
                        "ad_del": c["ad_del"],
                    }
                    for c in sorted(non_di, key=lambda x: (-x["af"], x["del_start"]))
                ],
                "warning": "AMBIGUOUS_OVERLAPPING_DEL",
            }
        else:
            # At most one deletion can exceed >= 0.50 (default 0.60) strict majority
            for c in non_di:
                if _eligible_for_consensus(c):
                    c["is_consensus"] = True
    elif len(non_di) == 1:
        c = non_di[0]
        if _eligible_for_consensus(c):
            c["is_consensus"] = True

    return calls, ambiguous_region


def _parse_vcf_info(info_str):
    info = {}
    for item in info_str.split(";"):
        if not item or item == ".":
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            info[k] = v
        else:
            info[item] = True
    return info


def _extract_vcf_dp_ad(parts, info):
    """Extract (hq_dp, ref_ad, alt_ad) from FORMAT/DP+AD, falling back to INFO/DP4."""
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
                    ref_ad, alt_ad = ad_vals[0], ad_vals[1]
                    hq_dp = int(dp_str) if (dp_str and dp_str != ".") else sum(ad_vals)
                    return hq_dp, ref_ad, alt_ad
            except ValueError:
                pass
    if "DP4" in info and isinstance(info["DP4"], str):
        try:
            dp4 = [int(x) for x in info["DP4"].split(",")]
            if len(dp4) == 4:
                ref_ad = dp4[0] + dp4[1]
                alt_ad = dp4[2] + dp4[3]
                return ref_ad + alt_ad, ref_ad, alt_ad
        except ValueError:
            pass
    return 0, 0, 0


def load_bcftools_candidate_insertions(raw_vcf_path, refs, args):
    """Discover candidate insertions (>= min_large_ins_len, <= max_large_indel_len) from pre-filtered bcftools BCF/VCF.

    Triggers on:
      (A) Standard high-confidence candidates: HQ DP >= min_coverage, raw VAF >= min_freq, QUAL >= min_variant_qual; OR
      (B) Soft-clip / read-position biased rescue: IDV >= min_coverage, IMF >= 0.05, and (SCBZ <= -5 or RPBZ <= -5),
          rescuing 40-100+ bp insertions whose bcftools VAF is depressed below min_freq by read-end soft-clipping.
    """
    by_chrom = defaultdict(list)
    if not raw_vcf_path or not os.path.exists(raw_vcf_path):
        return by_chrom

    min_ins_len = int(getattr(args, "min_large_ins_len", 15))
    max_ins_len = int(getattr(args, "max_large_indel_len", 500))
    min_qual = float(getattr(args, "min_variant_qual", 20.0))

    if raw_vcf_path.endswith(".bcf") or raw_vcf_path.endswith(".gz"):
        res = subprocess.run(
            ["bcftools", "view", "-H", raw_vcf_path],
            capture_output=True,
            text=True,
            check=True,
        )
        lines = res.stdout.splitlines()
    else:
        with open(raw_vcf_path, "r") as f:
            lines = [ln.rstrip("\n") for ln in f if ln.strip() and not ln.startswith("#")]

    seen_triggered = {}
    all_raw_ins = []
    for line in lines:
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 8:
            continue
        chrom = parts[0]
        if chrom not in refs:
            continue
        ref = parts[3].upper()
        alt = parts[4].upper()
        if alt == "." or "," in alt or len(alt) <= len(ref):
            continue
        ins_len = len(alt) - len(ref)
        if not (min_ins_len <= ins_len <= max_ins_len):
            continue

        pos = int(parts[1])
        try:
            qual = float(parts[5]) if parts[5] != "." else 0.0
        except ValueError:
            qual = 0.0

        info = _parse_vcf_info(parts[7])
        hq_dp, ref_ad, alt_ad = _extract_vcf_dp_ad(parts, info)
        raw_vaf = (alt_ad / hq_dp) if hq_dp > 0 else 0.0

        def _fval(k):
            v = info.get(k)
            if v is None or v is True:
                return None
            try:
                return float(v)
            except ValueError:
                return None

        idv_f = _fval("IDV")
        idv = int(idv_f) if idv_f is not None else alt_ad
        imf = _fval("IMF")
        if imf is None:
            imf = raw_vaf
        scbz = _fval("SCBZ")
        rpbz = _fval("RPBZ")

        # Z-score threshold -3.0 (p < 0.0013) works reliably on both moderate-depth (100-200x)
        # and ultra-deep (3,000x+) amplicon BAMs, while competitive haplotype re-scoring gates final calls.
        std_trigger = (hq_dp >= args.min_coverage) and (raw_vaf >= args.min_freq) and (qual >= min_qual)
        bias_trigger = (
            (idv >= args.min_coverage)
            and (imf >= 0.05)
            and ((scbz is not None and scbz <= -3.0) or (rpbz is not None and rpbz <= -3.0))
        )

        cand = {
            "reference": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "ins_len": ins_len,
            "raw_qual": qual,
            "raw_dp": hq_dp,
            "raw_ad_ref": ref_ad,
            "raw_ad_alt": alt_ad,
            "raw_vaf": raw_vaf,
            "idv": idv,
            "imf": imf,
            "scbz": scbz,
            "rpbz": rpbz,
            "bias_rescued": (not std_trigger) and bias_trigger,
        }
        all_raw_ins.append(cand)
        if std_trigger or bias_trigger:
            key = (chrom, pos, ref, alt)
            prev = seen_triggered.get(key)
            if prev is None or qual > prev["raw_qual"]:
                seen_triggered[key] = cand

    # Include competing sibling insertions within +/- 3 bp of any triggered insertion locus
    # (prevents a lower-QUAL competing allele at a stacked insertion site from being omitted from the denominator)
    triggered_loci = [(c["reference"], c["pos"]) for c in seen_triggered.values()]
    if triggered_loci:
        min_sib_idv = max(3, args.min_coverage // 2)
        for cand in all_raw_ins:
            key = (cand["reference"], cand["pos"], cand["ref"], cand["alt"])
            if key in seen_triggered:
                continue
            if cand["idv"] >= min_sib_idv and cand["imf"] >= 0.05:
                if any(tc == cand["reference"] and abs(tp - cand["pos"]) <= 3 for tc, tp in triggered_loci):
                    seen_triggered[key] = cand

    for cand in seen_triggered.values():
        by_chrom[cand["reference"]].append(cand)
    return by_chrom


def cluster_overlapping_insertions(ins_cands):
    """Group candidate insertions within +/- 3 bp on the same contig so stacked alleles compete simultaneously."""
    if not ins_cands:
        return []
    ordered = sorted(ins_cands, key=lambda c: (c["pos"], c["ins_len"], c["alt"]))
    clusters = [[ordered[0]]]
    for cand in ordered[1:]:
        if cand["pos"] - clusters[-1][-1]["pos"] <= 3:
            clusters[-1].append(cand)
        else:
            clusters.append([cand])
    return clusters


def extract_insertion_cluster_reads(bam_path, chrom, cluster, ref_len, min_map_qual, max_reads, seed):
    """Extract all primary non-duplicate MAPQ-filtered reads (including soft-clipped reads) overlapping [pos-25, pos+25]."""
    min_pos = min(c["pos"] for c in cluster)
    max_end = max(c["pos"] + len(c["ref"]) - 1 for c in cluster)
    win_s = max(1, min_pos - 25)
    win_e = min(ref_len, max_end + 25)
    region = f"{chrom}:{win_s}-{win_e}"

    res = subprocess.run(
        ["samtools", "view", "-F", "0xF04", bam_path, region],
        capture_output=True,
        text=True,
        check=True,
    )
    reads_by_key = {}
    for line in res.stdout.splitlines():
        if not line:
            continue
        parts = line.split("\t")
        if len(parts) < 10:
            continue
        flag = int(parts[1])
        mapq = int(parts[4])
        if mapq < min_map_qual:
            continue
        seq = parts[9].upper()
        if seq == "*" or len(seq) < 30:
            continue
        qname = parts[0]
        mate_id = 1 if (flag & 0x40) else (2 if (flag & 0x80) else 0)
        rk = (qname, mate_id)
        if rk not in reads_by_key:
            reads_by_key[rk] = {
                "id": f"{qname}__m{mate_id}",
                "seq": seq,
                "is_rev": bool(flag & 0x10),
            }

    ordered_keys = sorted(reads_by_key.keys())
    total_extracted = len(ordered_keys)
    subsampled = False
    if total_extracted > max_reads:
        rng = random.Random(seed)
        ordered_keys = sorted(rng.sample(ordered_keys, max_reads))
        subsampled = True

    return [reads_by_key[k] for k in ordered_keys], total_extracted, subsampled


def rescore_insertion_cluster(
    bam_path,
    chrom,
    ref_seq,
    cluster,
    primers_by_contig,
    args,
):
    """Competitively re-score one or more candidate insertions at a locus against REF using separate mini-haplotypes.

    Uses exact left/right junction normalization: ad_ins_eff = (ins_left + ins_right) / 2, giving a 1:1
    informative read-start window with single-breakpoint WT reads across all insertion lengths (15-500 bp).
    """
    ref_len = len(ref_seq)
    min_pos = min(c["pos"] for c in cluster)
    max_end = max(c["pos"] + len(c["ref"]) - 1 for c in cluster)
    max_ins_len = max(c["ins_len"] for c in cluster)

    pad = max(300, min(600, max_ins_len + 250))
    win_start = max(1, min_pos - pad)
    win_end = min(ref_len, max_end + pad)

    reads, total_extracted, subsampled = extract_insertion_cluster_reads(
        bam_path,
        chrom,
        cluster,
        ref_len,
        args.min_map_qual,
        args.max_rescore_reads,
        args.seed,
    )
    if not reads:
        return []

    delta_as_min = 5 if args.platform == "illumina" else 10
    min_flank = 10
    read_meta = {r["id"]: r for r in reads}

    with tempfile.TemporaryDirectory() as td:
        reads_fa = os.path.join(td, "reads.fa")
        with open(reads_fa, "w") as f:
            for r in reads:
                f.write(f">{r['id']}\n{r['seq']}\n")

        ref_hap_fa = os.path.join(td, "hap_ref.fa")
        ref_win_seq = ref_seq[win_start - 1 : win_end]
        with open(ref_hap_fa, "w") as f:
            f.write(f">REF\n{ref_win_seq}\n")
        aln_by_hap = {"REF": align_reads_to_mini_haplotype(ref_hap_fa, reads_fa, args.platform, args.threads)}

        cand_meta = []
        for idx, cand in enumerate(cluster):
            hap_key = f"INS_{idx}"
            pos = cand["pos"]
            ref_al = cand["ref"]
            alt_al = cand["alt"]
            ins_win_seq = ref_seq[win_start - 1 : pos - 1] + alt_al + ref_seq[pos - 1 + len(ref_al) : win_end]
            ins_hap_fa = os.path.join(td, f"hap_{hap_key}.fa")
            with open(ins_hap_fa, "w") as f:
                f.write(f">{hap_key}\n{ins_win_seq}\n")
            aln_by_hap[hap_key] = align_reads_to_mini_haplotype(ins_hap_fa, reads_fa, args.platform, args.threads)

            # Trim common prefix/suffix between REF and ALT alleles for exact insertion junction coordinates
            pfx = 0
            while pfx < len(ref_al) and pfx < len(alt_al) and ref_al[pfx] == alt_al[pfx]:
                pfx += 1
            sfx = 0
            while (
                sfx < (len(ref_al) - pfx)
                and sfx < (len(alt_al) - pfx)
                and ref_al[len(ref_al) - 1 - sfx] == alt_al[len(alt_al) - 1 - sfx]
            ):
                sfx += 1

            ref_bp_L = (pos - win_start + 1) + pfx - 1
            ref_bp_R = (pos - win_start + 1) + len(ref_al) - sfx
            ins_start_1b = ref_bp_L + 1
            ins_end_1b = ref_bp_L + (len(alt_al) - pfx - sfx)

            # Microhomology / homopolymer repeat length past the left junction where INS and REF are identical
            mh = 0
            i_tail = ins_win_seq[ins_start_1b - 1 :]
            r_tail = ref_win_seq[ref_bp_R - 1 :]
            max_mh = min(50, len(i_tail), len(r_tail))
            while mh < max_mh and i_tail[mh] == r_tail[mh]:
                mh += 1

            cand_meta.append({
                "key": hap_key,
                "cand": cand,
                "ref_bp_L": ref_bp_L,
                "ref_bp_R": ref_bp_R,
                "ins_start_1b": ins_start_1b,
                "ins_end_1b": ins_end_1b,
                "mh": mh,
                "ins_left": 0,
                "ins_right": 0,
                "adf": 0,
                "adr": 0,
                "wt_count": 0,
            })

    ins_keys = [c["key"] for c in cand_meta]
    cand_by_key = {c["key"]: c for c in cand_meta}

    for r in reads:
        rid = r["id"]
        ref_hit = aln_by_hap["REF"].get(rid)
        as_ref = ref_hit[0] if ref_hit is not None else 0

        ins_hits = []
        for hk in ins_keys:
            hit = aln_by_hap[hk].get(rid)
            ins_hits.append((hit[0] if hit is not None else 0, hk, hit))
        ins_hits.sort(key=lambda x: -x[0])

        best_ins_as, best_ins_hk, best_ins_hit = ins_hits[0]
        second_ins_as = ins_hits[1][0] if len(ins_hits) > 1 else 0

        if (
            best_ins_hit is not None
            and (best_ins_as - as_ref) >= delta_as_min
            and (best_ins_as - second_ins_as) >= delta_as_min
        ):
            cm = cand_by_key[best_ins_hk]
            mh = cm["mh"]
            aln_s, aln_e = best_ins_hit[1], best_ins_hit[2]
            spans_left = (aln_s <= cm["ref_bp_L"] - min_flank + 1) and (aln_e >= cm["ins_start_1b"] + mh + min_flank - 1)
            spans_right = (aln_s <= cm["ins_end_1b"] - min_flank + 1) and (aln_e >= cm["ins_end_1b"] + mh + min_flank)
            if spans_left:
                cm["ins_left"] += 1
            if spans_right:
                cm["ins_right"] += 1
            if spans_left or spans_right:
                if read_meta[rid]["is_rev"]:
                    cm["adr"] += 1
                else:
                    cm["adf"] += 1
        elif ref_hit is not None and as_ref >= best_ins_as:
            aln_s, aln_e = ref_hit[1], ref_hit[2]
            for cm in cand_meta:
                ins_hit_i = aln_by_hap[cm["key"]].get(rid)
                as_ins_i = ins_hit_i[0] if ins_hit_i is not None else 0
                if (as_ref - as_ins_i) < delta_as_min:
                    continue
                mh = cm["mh"]
                if (aln_s <= cm["ref_bp_L"] - min_flank + 1) and (aln_e >= cm["ref_bp_R"] + mh + min_flank - 1):
                    cm["wt_count"] += 1

    min_cons_depth = args.min_consensus_depth if args.min_consensus_depth is not None else args.min_coverage
    min_cons_freq = max(float(getattr(args, "min_consensus_freq", 0.50)), 0.50)

    # Effective breakpoint-normalized alt support per insertion allele
    for cm in cand_meta:
        cm["ad_ins_eff"] = (cm["ins_left"] + cm["ins_right"]) / 2.0

    calls = []
    for idx_i, cm in enumerate(cand_meta):
        cand = cm["cand"]
        ad_ins_f = cm["ad_ins_eff"]
        ad_ins = int(round(ad_ins_f))
        min_req_reads = args.min_large_indel_reads if cand["ins_len"] >= args.min_large_indel_len else max(3, min(args.min_large_indel_reads, args.min_coverage))
        if ad_ins < min_req_reads:
            continue
        # Require bidirectional junction support and both strands
        if cm["ins_left"] == 0 or cm["ins_right"] == 0:
            continue
        if cm["adf"] == 0 or cm["adr"] == 0:
            continue

        other_ins_sum = sum(
            cm_j["ad_ins_eff"]
            for idx_j, cm_j in enumerate(cand_meta)
            if idx_j != idx_i and cm_j["ins_left"] > 0 and cm_j["ins_right"] > 0 and cm_j["adf"] > 0 and cm_j["adr"] > 0
        )
        dp_eff = int(round(cm["wt_count"] + ad_ins_f + other_ins_sum))
        if dp_eff <= 0 or dp_eff < args.min_coverage:
            continue

        af = min(1.0, ad_ins_f / dp_eff)
        if af < args.min_freq:
            continue

        near_primer = is_near_primer_boundary(chrom, cand["pos"], primers_by_contig, tol=5)
        qual = max(cand["raw_qual"], min(999.0, round(10.0 * ad_ins * af, 1)))

        calls.append({
            "svtype": "INS",
            "reference": chrom,
            "position": cand["pos"],
            "del_start": cand["pos"],
            "del_end": cand["pos"],
            "del_len": 0,
            "ins_len": cand["ins_len"],
            "ref": cand["ref"],
            "alt": cand["alt"],
            "quality": qual,
            "depth": dp_eff,
            "ad_del": 0,
            "ad_ins": ad_ins,
            "ad_ref": cm["wt_count"],
            "adf": cm["adf"],
            "adr": cm["adr"],
            "af": round(af, 4),
            "microhomology_len": cm["mh"],
            "tlen_shift": None,
            "interior_depth_ratio": None,
            "caller": "ins_haplotype_rescore",
            "is_di_junction": False,
            "near_primer": near_primer,
            "is_consensus": False,
            "ambiguous_overlap": False,
            "rescore_extracted_reads": total_extracted,
            "rescore_subsampled": subsampled,
        })

    # Strict majority consensus promotion for insertions (never merge stacked insertion mixtures)
    if len(calls) >= 2:
        sum_af = sum(c["af"] for c in calls)
        max_af = max(c["af"] for c in calls)
        if sum_af >= min_cons_freq and max_af <= 0.50:
            for c in calls:
                c["is_consensus"] = False
                c["ambiguous_overlap"] = True
        else:
            for c in calls:
                min_req_reads = args.min_large_indel_reads if c["ins_len"] >= args.min_large_indel_len else max(3, min(args.min_large_indel_reads, args.min_coverage))
                if (
                    c["af"] > 0.50
                    and c["af"] >= min_cons_freq
                    and c["depth"] >= min_cons_depth
                    and c["ad_ins"] >= min_req_reads
                    and c["ins_len"] <= args.max_large_indel_len
                ):
                    c["is_consensus"] = True
    elif len(calls) == 1:
        c = calls[0]
        min_req_reads = args.min_large_indel_reads if c["ins_len"] >= args.min_large_indel_len else max(3, min(args.min_large_indel_reads, args.min_coverage))
        if (
            c["af"] >= min_cons_freq
            and c["depth"] >= min_cons_depth
            and c["ad_ins"] >= min_req_reads
            and c["ins_len"] <= args.max_large_indel_len
        ):
            c["is_consensus"] = True

    return calls


def annotate_explained_tandem_duplications(tandem_dups, consensus_large_indels):
    """Annotate tandem duplication signatures that are explained by a resolved consensus INS+DEL translocation pair."""
    if not tandem_dups or not consensus_large_indels:
        return
    cons_dels = [c for c in consensus_large_indels if str(c.get("svtype", "DEL")).upper() == "DEL"]
    cons_ins = [c for c in consensus_large_indels if str(c.get("svtype", "DEL")).upper() == "INS"]
    if not cons_dels or not cons_ins:
        return

    for td in tandem_dups:
        td_ref = td.get("reference")
        td_s = int(td.get("start", 0))
        td_e = int(td.get("end", 0))
        for ins_item in cons_ins:
            if ins_item.get("reference") != td_ref:
                continue
            ins_pos = int(ins_item.get("position", 0))
            ins_len = int(ins_item.get("length", 0))
            for del_item in cons_dels:
                if del_item.get("reference") != td_ref:
                    continue
                d_s = int(del_item.get("del_start", 0))
                d_e = int(del_item.get("del_end", 0))
                d_len = int(del_item.get("length", 0))
                if abs(ins_len - d_len) > 5:
                    continue
                matches_upstream = (abs(td_s - ins_pos) <= 5) and (abs(td_e - d_e) <= 5)
                matches_downstream = (abs(td_s - d_s) <= 5) and (abs(td_e - ins_pos) <= 5)
                if matches_upstream or matches_downstream:
                    td["explained_by_translocation"] = True
                    td["resolved_ins_pos"] = ins_pos
                    td["resolved_del_start"] = d_s
                    td["resolved_del_end"] = d_e
                    td["note"] = (
                        f"Explained by promoted {ins_len}-bp intragenic translocation "
                        f"(DEL {d_s}-{d_e} -> INS {ins_pos})"
                    )
                    break
            if td.get("explained_by_translocation"):
                break


def write_vcf(vcf_path, sample_id, refs, ref_order, calls):
    lines = ["##fileformat=VCFv4.2"]
    for cname in ref_order:
        lines.append(f"##contig=<ID={cname},length={len(refs[cname])}>")
    lines.extend(LARGE_INDEL_VCF_HEADERS)
    lines.append(f"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample_id}")

    ref_rank = {name: i for i, name in enumerate(ref_order)}
    sorted_calls = sorted(
        calls,
        key=lambda c: (ref_rank.get(c["reference"], 999999), c["position"], c.get("del_len", 0), c.get("ins_len", 0)),
    )

    for c in sorted_calls:
        svtype = c.get("svtype", "DEL")
        if svtype == "INS":
            filt = "PASS"
            ins_len = c["ins_len"]
            alt_ad = c["ad_ins"]
            info_parts = [
                "INDEL",
                "SVTYPE=INS",
                f"SVLEN=+{ins_len}",
                f"AF={c['af']:.4f}",
                f"VAF={c['af']:.4f}",
                f"DP={c['depth']}",
                f"AD_INS={alt_ad}",
                f"AD_REF={c['ad_ref']}",
                f"SV_ADF={c['adf']}",
                f"SV_ADR={c['adr']}",
                f"CALLER={c['caller']}",
            ]
            if c["near_primer"]:
                info_parts.append("NEAR_PRIMER")
            if c["ambiguous_overlap"]:
                info_parts.append("AMBIGUOUS_OVERLAPPING_INS")
            info_parts.append("CONSENSUS" if c["is_consensus"] else "SUBCLONAL")
        else:
            filt = "DI_JUNCTION" if c["is_di_junction"] else "PASS"
            alt_ad = c["ad_del"]
            info_parts = [
                "INDEL",
                "SVTYPE=DEL",
                f"SVLEN=-{c['del_len']}",
                f"AF={c['af']:.4f}",
                f"VAF={c['af']:.4f}",
                f"DP={c['depth']}",
                f"AD_DEL={alt_ad}",
                f"AD_REF={c['ad_ref']}",
                f"SV_ADF={c['adf']}",
                f"SV_ADR={c['adr']}",
                f"CALLER={c['caller']}",
            ]
            if c["tlen_shift"] is not None:
                info_parts.append(f"TLEN_SHIFT={c['tlen_shift']}")
            if c["is_di_junction"]:
                info_parts.append("DI_JUNCTION")
            if c["near_primer"]:
                info_parts.append("NEAR_PRIMER")
            if c["ambiguous_overlap"]:
                info_parts.append("AMBIGUOUS_OVERLAPPING_DEL")
            if not c["is_di_junction"]:
                info_parts.append("CONSENSUS" if c["is_consensus"] else "SUBCLONAL")

        gt = "1" if c["is_consensus"] else "0/1"
        fmt = "GT:DP:AD"
        smp = f"{gt}:{c['depth']}:{c['ad_ref']},{alt_ad}"
        lines.append(
            f"{c['reference']}\t{c['position']}\t.\t{c['ref']}\t{c['alt']}\t{c['quality']:.1f}\t{filt}\t{';'.join(info_parts)}\t{fmt}\t{smp}"
        )

    with open(vcf_path, "w") as f:
        f.write("\n".join(lines) + "\n")


def detect_large_indels(args):
    refs, ref_order = parse_fasta(args.reference)
    primers_by_contig = parse_primer_boundaries(args.primer_bed)

    merged_junctions, tandem_dups, orphan_warnings, wt_median_tlen = scan_bam_candidates(
        bam_path=args.bam,
        refs=refs,
        primers_by_contig=primers_by_contig,
        platform=args.platform,
        min_map_qual=args.min_map_qual,
        primer_tolerance=args.primer_tolerance,
        min_large_indel_len=args.min_large_indel_len,
        max_di_junction_len=args.max_di_junction_len,
        min_large_indel_reads=args.min_large_indel_reads,
        min_freq=args.min_freq,
        max_large_indel_len=args.max_large_indel_len,
    )

    all_calls = []
    ambiguous_regions = []

    for chrom in ref_order:
        cand_list = merged_junctions.get(chrom, [])
        if not cand_list:
            continue
        clusters = cluster_overlapping_junctions(cand_list, max_large_indel_len=args.max_large_indel_len)
        for cluster in clusters:
            cluster_calls, amb_region = rescore_cluster(
                bam_path=args.bam,
                chrom=chrom,
                ref_seq=refs[chrom],
                cluster=cluster,
                primers_by_contig=primers_by_contig,
                wt_median_tlen=wt_median_tlen,
                args=args,
            )
            all_calls.extend(cluster_calls)
            if amb_region:
                ambiguous_regions.append(amb_region)

    # Competitive local haplotype re-scoring for candidate large insertions from pre-filtered bcftools BCF/VCF
    raw_vcf_path = getattr(args, "bcftools_raw_vcf", None)
    if raw_vcf_path:
        ins_by_chrom = load_bcftools_candidate_insertions(raw_vcf_path, refs, args)
        for chrom in ref_order:
            ins_cands = ins_by_chrom.get(chrom, [])
            if not ins_cands:
                continue
            for ins_cluster in cluster_overlapping_insertions(ins_cands):
                ins_calls = rescore_insertion_cluster(
                    bam_path=args.bam,
                    chrom=chrom,
                    ref_seq=refs[chrom],
                    cluster=ins_cluster,
                    primers_by_contig=primers_by_contig,
                    args=args,
                )
                all_calls.extend(ins_calls)

    write_vcf(args.vcf_out, args.sample_id, refs, ref_order, all_calls)

    consensus_large_indels = []
    for c in all_calls:
        if c["is_consensus"] and not c["is_di_junction"]:
            svtype = c.get("svtype", "DEL")
            if svtype == "INS":
                consensus_large_indels.append({
                    "svtype": "INS",
                    "reference": c["reference"],
                    "position": c["position"],
                    "del_start": c["position"],
                    "del_end": c["position"],
                    "length": c["ins_len"],
                    "af": c["af"],
                    "depth": c["depth"],
                    "ad_ins": c["ad_ins"],
                    "ad_ref": c["ad_ref"],
                    "adf": c["adf"],
                    "adr": c["adr"],
                    "tlen_shift": None,
                    "interior_depth_ratio": None,
                    "caller": c["caller"],
                    "near_primer": c["near_primer"],
                })
            else:
                consensus_large_indels.append({
                    "svtype": "DEL",
                    "reference": c["reference"],
                    "position": c["position"],
                    "del_start": c["del_start"],
                    "del_end": c["del_end"],
                    "length": c["del_len"],
                    "af": c["af"],
                    "depth": c["depth"],
                    "ad_del": c["ad_del"],
                    "ad_ref": c["ad_ref"],
                    "adf": c["adf"],
                    "adr": c["adr"],
                    "tlen_shift": c["tlen_shift"],
                    "interior_depth_ratio": c.get("interior_depth_ratio"),
                    "caller": c["caller"],
                    "near_primer": c["near_primer"],
                })

    annotate_explained_tandem_duplications(tandem_dups, consensus_large_indels)

    di_junctions = [
        {
            "svtype": "DEL",
            "reference": c["reference"],
            "position": c["position"],
            "del_start": c["del_start"],
            "del_end": c["del_end"],
            "length": c["del_len"],
            "af": c["af"],
            "depth": c["depth"],
            "ad_del": c["ad_del"],
            "ad_ref": c["ad_ref"],
            "adf": c["adf"],
            "adr": c["adr"],
            "tlen_shift": c["tlen_shift"],
            "interior_depth_ratio": c.get("interior_depth_ratio"),
            "caller": c["caller"],
            "near_primer": c["near_primer"],
            "filter": "DI_JUNCTION",
        }
        for c in all_calls
        if c["is_di_junction"]
    ]

    summary = {
        "sample_id": args.sample_id,
        "consensus_large_indels": consensus_large_indels,
        "di_junctions": di_junctions,
        "ambiguous_indel_regions": ambiguous_regions,
        "orphan_clip_warnings": orphan_warnings,
        "tandem_duplications": tandem_dups,
    }
    with open(args.json_out, "w") as f:
        json.dump(summary, f, indent=2)

    return summary


def main():
    args = parse_args()
    detect_large_indels(args)


if __name__ == "__main__":
    main()
