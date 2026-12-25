#!/usr/bin/env python3
"""
Subtracts promoted consensus deletion intervals from low_coverage_mask.bed
before running `bcftools consensus -m low_coverage_mask.bed`.

For any consensus VCF deletion record (POS = 1-based anchor L, len(REF) > len(ALT)),
the deleted reference coordinates are 1-based inclusive [POS + len(ALT), POS + len(REF) - 1],
which corresponds to 0-based half-open [POS + len(ALT) - 1, POS + len(REF) - 1).
Removing these deleted intervals from the depth mask ensures genuine biological
deletions (including Illumina soft-clipped deletions where `samtools depth -J`
reports 0x) are cleanly deleted rather than falsely masked with 'N', while keeping
the anchor base at POS subject to normal depth masking.
"""

import argparse
from collections import defaultdict
import os


def parse_args():
    parser = argparse.ArgumentParser(description="Subtract consensus deletion spans from low_coverage_mask.bed.")
    parser.add_argument("--bed", required=True, help="Input low_coverage_mask.bed path")
    parser.add_argument("--vcf", required=True, help="Consensus VCF path (uncompressed)")
    parser.add_argument("--out", required=True, help="Output BED path (may equal --bed)")
    return parser.parse_args()


def extract_consensus_deletion_intervals_0b(vcf_path):
    """Return dict[chrom] -> merged sorted list of 0-based half-open (start, end) deleted spans."""
    raw = defaultdict(list)
    if not vcf_path or not os.path.exists(vcf_path):
        return {}

    with open(vcf_path, "r") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 7:
                continue
            filt = parts[6].strip()
            if filt not in ("PASS", "."):
                continue
            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4].split(",")[0]
            if len(ref) > len(alt):
                # Deleted 1-based bases: [pos + len(alt), pos + len(ref) - 1]
                # 0-based half-open: [pos + len(alt) - 1, pos + len(ref) - 1)
                start_0b = pos + len(alt) - 1
                end_0b = pos + len(ref) - 1
                if start_0b < end_0b:
                    raw[chrom].append((start_0b, end_0b))

    merged = {}
    for chrom, ivals in raw.items():
        ivals.sort()
        acc = [ivals[0]]
        for s, e in ivals[1:]:
            if s <= acc[-1][1]:
                acc[-1] = (acc[-1][0], max(acc[-1][1], e))
            else:
                acc.append((s, e))
        merged[chrom] = acc
    return merged


def subtract_intervals_from_span(s, e, del_spans):
    """Subtract sorted non-overlapping 0-based half-open del_spans from [s, e)."""
    if not del_spans:
        return [(s, e)]
    cur = s
    out = []
    for ds, de in del_spans:
        if de <= cur:
            continue
        if ds >= e:
            break
        if ds > cur:
            out.append((cur, ds))
        cur = max(cur, de)
        if cur >= e:
            break
    if cur < e:
        out.append((cur, e))
    return out


def subtract_deletions_from_bed(bed_path, vcf_path, out_path):
    del_map = extract_consensus_deletion_intervals_0b(vcf_path)
    out_lines = []
    if os.path.exists(bed_path):
        with open(bed_path, "r") as f:
            for line in f:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                chrom = parts[0]
                s = int(parts[1])
                e = int(parts[2])
                if chrom not in del_map:
                    out_lines.append(f"{chrom}\t{s}\t{e}\n")
                else:
                    for rs, re_pos in subtract_intervals_from_span(s, e, del_map[chrom]):
                        out_lines.append(f"{chrom}\t{rs}\t{re_pos}\n")

    with open(out_path, "w") as f:
        f.writelines(out_lines)


def main():
    args = parse_args()
    subtract_deletions_from_bed(args.bed, args.vcf, args.out)


if __name__ == "__main__":
    main()
