#!/usr/bin/env python3
"""
Decouples reported subclonal/major variants from consensus variant selection,
merges competitively re-scored large indels & DI junctions, enforces the
--max-large-indel-len DI-particle ceiling across both Illumina and ONT, and
strips spurious interior variants falling inside promoted consensus deletions.

Resolution order & tie policy (order-independent):
  1. Parse large-indel VCF records and filtered bcftools records; enforce
     --max-large-indel-len ceiling on both deletions (DI_JUNCTION) and
     insertions (reported SUBCLONAL only) regardless of whether optional
     large-indel discovery ran.
  2. Resolve same-coordinate (chrom, pos) consensus candidates:
     - Under --use-iupac, two biallelic 0/1 SNPs with REF < min_iupac_freq
       merge deterministically (sorted by -vaf, -qual, alt) into GT=1/2
       (flagged IUPAC_MIXED so distance matrices exclude the mixed locus).
     - Otherwise, strictly highest (VAF, QUAL) wins. Exact equal-support ties
       (equal VAF and equal QUAL within 1e-9) promote NEITHER allele; the tied
       span is emitted to ambiguity_mask.bed so consensus masks to 'N'
       independently of VCF record order.
  3. Resolve cross-coordinate overlapping deletion conflicts (overlapping VCF
     REF spans [pos, pos+len(REF)-1]) using order-independent graph resolution:
     - Strictly interior low-depth repeat-bleed small deletions (< min_large_len,
       strictly inside a large deletion with <50% depth and lower alt_ad) do not
       block the enclosing large deletion.
     - Among competing deletions, strictly highest (VAF, QUAL) wins. Equal-support
       overlapping ties promote NEITHER deletion, retain both as PASS/SUBCLONAL
       with AMBIGUOUS_OVERLAPPING_DEL, and mask their conflicted spans to 'N' via
       ambiguity_mask.bed.
  4. Only FINAL surviving consensus deletions suppress interior variants
     (FILTER=INTERIOR_TO_CONSENSUS_DEL for large deletions; excluded from
     consensus.vcf for all surviving deletions) and appear in consensus_large_indels.
  5. Tag reported.vcf CONSENSUS/SUBCLONAL/IUPAC_MIXED strictly from the final
     consensus decision so reported VCF, consensus VCF, consensus FASTA,
     JSON/TSV, and pairwise distances share one authoritative genotype.
  6. Build ambiguity_mask.bed (0-based half-open) from:
     - AMBIGUOUS_OVERLAPPING_DEL regions (per-base WT < min_consensus_freq),
     - unresolved equal-support ties from steps 2-3,
     - unresolved filtered records with REF < min_consensus_freq, and
     - pre-filter normalized --raw-vcf records (well-covered split-allele sites
       filtered out by reporting AF e.g. ONT min_freq=0.50, plus DP-filtered
       majority-ALT/minority-REF sites passing QUAL), while preserving the
       public reported VCF strictly at --min-freq.
"""

import argparse
from collections import defaultdict
import json
import os
import subprocess
import sys


REQUIRED_HEADERS = [
    '##FILTER=<ID=DI_JUNCTION,Description="Large structural deletion (> max_large_indel_len); logged for surveillance only and blocked from consensus">',
    '##FILTER=<ID=INTERIOR_TO_CONSENSUS_DEL,Description="Variant falls strictly inside a promoted consensus large deletion (e.g. repeat bleed); excluded from consensus and variant summary">',
    '##INFO=<ID=VAF,Number=1,Type=Float,Description="Per-allele variant allele frequency from FORMAT/AD and FORMAT/DP">',
    '##INFO=<ID=SUBCLONAL,Number=0,Type=Flag,Description="Variant below consensus allele frequency threshold">',
    '##INFO=<ID=CONSENSUS,Number=0,Type=Flag,Description="Variant included in consensus sequence">',
    '##INFO=<ID=IUPAC_MIXED,Number=0,Type=Flag,Description="Mixed biallelic SNP emitted as IUPAC ambiguity code in consensus (GT=0/1 or 1/2); excluded from unambiguous SNP distance comparisons">',
    '##INFO=<ID=AMBIGUOUS_OVERLAPPING_DEL,Number=0,Type=Flag,Description="Competing overlapping deletions split locus without a strict majority">',
    '##INFO=<ID=AMBIGUOUS_MASKED,Number=0,Type=Flag,Description="Variant overlaps finalized ambiguity_mask.bed (masked to N in consensus FASTA); excluded from consensus.vcf">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between ALT and REF alleles">',
    '##INFO=<ID=CALLER,Number=1,Type=String,Description="Variant/junction calling source">',
    '##INFO=<ID=DI_JUNCTION,Number=0,Type=Flag,Description="Candidate defective interfering (DI) RNA junction exceeding max_large_indel_len">',
]


def parse_args():
    parser = argparse.ArgumentParser(description="Prepare decoupled reported and consensus VCFs.")
    parser.add_argument("--input", required=True, help="Normalized, filtered input VCF path (from bcftools)")
    parser.add_argument(
        "--raw-vcf",
        default=None,
        help="Optional pre-filter normalized BCF/VCF used exclusively to detect unresolved/split-allele & DP-dropped sites for ambiguity_mask.bed",
    )
    parser.add_argument("--reported-out", required=True, help="Output path for reported VCF")
    parser.add_argument("--consensus-out", required=True, help="Output path for consensus VCF")
    parser.add_argument("--min-freq", type=float, required=True, help="Minimum VAF to report variant")
    parser.add_argument("--min-consensus-freq", type=float, default=0.50, help="Minimum VAF for haploid consensus / major indels")
    parser.add_argument("--min-coverage", type=int, required=True, help="Minimum HQ depth (FORMAT/DP)")
    parser.add_argument(
        "--min-consensus-depth",
        type=int,
        default=None,
        help="Minimum HQ depth (FORMAT/DP) for consensus promotion and high-depth ambiguity masking (defaults to --min-coverage)",
    )
    parser.add_argument("--min-variant-qual", type=float, required=True, help="Minimum QUAL")
    parser.add_argument("--use-iupac", action="store_true", help="Enable IUPAC ambiguity genotypes for mixed biallelic SNPs")
    parser.add_argument("--min-iupac-freq", type=float, default=0.25, help="Lower VAF bound (inclusive) for IUPAC SNPs")
    parser.add_argument("--max-iupac-freq", type=float, default=0.75, help="Upper VAF bound (exclusive) for IUPAC SNPs")
    # Optional large-indel / DI-junction integration arguments
    parser.add_argument("--large-indels-vcf", default=None, help="Optional VCF from detect_large_indels.py")
    parser.add_argument("--large-indels-json", default=None, help="Optional JSON summary from detect_large_indels.py")
    parser.add_argument("--large-indels-json-out", default=None, help="Optional merged JSON summary output path")
    parser.add_argument("--ambiguity-mask-out", default=None, help="Optional 0-based BED output of unresolved/split-allele positions to N-mask separately from low coverage")
    parser.add_argument("--min-large-indel-len", type=int, default=35, help="Minimum large deletion size (bp)")
    parser.add_argument("--min-large-ins-len", type=int, default=15, help="Minimum large insertion size (bp) for haplotype re-scoring")
    parser.add_argument("--max-large-indel-len", type=int, default=500, help="Hard ceiling (bp) for consensus indels (<=0 disables ceiling)")
    parser.add_argument("--max-di-junction-len", type=int, default=8000, help="Maximum deletion size logged as DI_JUNCTION")
    parser.add_argument("--min-large-indel-consensus-freq", type=float, default=0.60, help="Minimum AF to promote large deletion to consensus")
    parser.add_argument("--min-large-indel-reads", type=int, default=10, help="Minimum alt reads to promote large deletion to consensus")
    return parser.parse_args()


def parse_info_dict(info_str):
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


def extract_hq_depth_and_ad(parts):
    """Return (hq_dp, ref_ad, alt_ad) from FORMAT/DP+AD, falling back to INFO/DP4."""
    info = parse_info_dict(parts[7])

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
                    ref_ad = ad_vals[0]
                    alt_ad = ad_vals[1]
                    if dp_str and dp_str != ".":
                        hq_dp = int(dp_str)
                    else:
                        hq_dp = sum(ad_vals)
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


def set_sample_gt(parts, gt):
    """Set or prepend FORMAT/GT in VCF record parts."""
    if len(parts) < 10:
        return list(parts) + ["GT", gt]
    fmt_keys = parts[8].split(":")
    smp_vals = parts[9].split(":")
    if "GT" in fmt_keys:
        idx = fmt_keys.index("GT")
        while len(smp_vals) <= idx:
            smp_vals.append(".")
        smp_vals[idx] = gt
    else:
        fmt_keys = ["GT"] + fmt_keys
        smp_vals = [gt] + smp_vals
    out = list(parts)
    out[8] = ":".join(fmt_keys)
    out[9] = ":".join(smp_vals)
    return out


def append_info_tags(info_str, vaf, is_consensus, extra_tags=None):
    """Append VAF and authoritative CONSENSUS/SUBCLONAL tags cleanly to INFO column."""
    items = [
        x
        for x in info_str.split(";")
        if x
        and x != "."
        and not x.startswith("VAF=")
        and x not in ("SUBCLONAL", "CONSENSUS", "IUPAC_MIXED", "AMBIGUOUS_MASKED")
    ]
    existing_keys = {x.split("=", 1)[0] for x in items}
    items.append(f"VAF={vaf:.4f}")
    if is_consensus is not None:
        items.append("CONSENSUS" if is_consensus else "SUBCLONAL")
    if extra_tags:
        for tag in extra_tags:
            tkey = tag.split("=", 1)[0]
            if tkey not in existing_keys:
                items.append(tag)
                existing_keys.add(tkey)
    return ";".join(items)


def _same_large_deletion(rec_a, rec_b):
    """True if two deletion records represent the same event within overlap/breakpoint tolerance."""
    if rec_a["chrom"] != rec_b["chrom"]:
        return False
    a_start, a_end = rec_a["pos"] + len(rec_a["alt"]), rec_a["pos"] + len(rec_a["ref"]) - 1
    b_start, b_end = rec_b["pos"] + len(rec_b["alt"]), rec_b["pos"] + len(rec_b["ref"]) - 1
    a_len = a_end - a_start + 1
    b_len = b_end - b_start + 1
    if a_len <= 0 or b_len <= 0:
        return False
    ov = max(0, min(a_end, b_end) - max(a_start, b_start) + 1)
    recip = min(ov / a_len, ov / b_len)
    return recip >= 0.80 and abs(rec_a["pos"] - rec_b["pos"]) <= 15 and abs(a_len - b_len) <= 15


def _same_large_insertion(rec_a, rec_b):
    """True if two insertion records represent the same allele at the same locus."""
    if rec_a["chrom"] != rec_b["chrom"]:
        return False
    a_len = len(rec_a["alt"]) - len(rec_a["ref"])
    b_len = len(rec_b["alt"]) - len(rec_b["ref"])
    if a_len <= 0 or b_len <= 0:
        return False
    if rec_a["pos"] == rec_b["pos"] and rec_a["ref"].upper() == rec_b["ref"].upper() and rec_a["alt"].upper() == rec_b["alt"].upper():
        return True
    return abs(rec_a["pos"] - rec_b["pos"]) <= 3 and a_len == b_len and rec_a["alt"].upper() == rec_b["alt"].upper()


def _load_vcf_file(vcf_path):
    """Load VCF/BCF/VCF.GZ records cleanly (uses bcftools view for binary .bcf / .vcf.gz)."""
    meta_lines = []
    chrom_header = None
    records = []
    if not vcf_path or not os.path.exists(vcf_path):
        return meta_lines, chrom_header, records

    if vcf_path.endswith(".bcf") or vcf_path.endswith(".vcf.gz"):
        res = subprocess.run(["bcftools", "view", vcf_path], capture_output=True, text=True, check=True)
        line_iter = res.stdout.splitlines()
    else:
        with open(vcf_path, "r") as f:
            line_iter = f.read().splitlines()

    for line in line_iter:
        if line.startswith("##"):
            meta_lines.append(line)
        elif line.startswith("#CHROM"):
            chrom_header = line
        elif line.strip():
            records.append(line.split("\t"))
    return meta_lines, chrom_header, records


def _extract_contig_order(meta_lines):
    order = {}
    idx = 0
    for line in meta_lines:
        if line.startswith("##contig=<ID="):
            cid = line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
            if cid and cid not in order:
                order[cid] = idx
                idx += 1
    return order


def _merge_header_lines(base_meta, extra_meta):
    out = list(base_meta)
    seen_exact = set(out)
    seen_ids = set()
    for line in out:
        if "ID=" in line:
            prefix = line.split("<", 1)[0]
            tid = line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
            seen_ids.add((prefix, tid))

    for line in list(extra_meta) + list(REQUIRED_HEADERS):
        if line.startswith("##fileformat=") or line.startswith("##contig="):
            continue
        if line in seen_exact:
            continue
        if "ID=" in line:
            prefix = line.split("<", 1)[0]
            tid = line.split("ID=", 1)[1].split(",", 1)[0].rstrip(">")
            if (prefix, tid) in seen_ids:
                continue
            seen_ids.add((prefix, tid))
        out.append(line)
        seen_exact.add(line)
    return out


def _ref_spans_overlap(rec_a, rec_b):
    """True if two VCF records on the same chrom have overlapping REF spans [pos, pos+len(ref)-1]."""
    if rec_a["chrom"] != rec_b["chrom"]:
        return False
    return rec_a["pos"] <= rec_b["ref_end"] and rec_b["pos"] <= rec_a["ref_end"]


def _is_repeat_bleed_interior_del(small, big, min_large_len):
    """True when a small deletion is low-depth repeat bleed strictly inside a large deletion."""
    if big["del_len"] < min_large_len or small["del_len"] >= min_large_len:
        return False
    if small["chrom"] != big["chrom"]:
        return False
    if not (big["del_start"] <= small["pos"] and small["ref_end"] <= big["del_end"]):
        return False
    return small["alt_ad"] < big["alt_ad"] and small["hq_dp"] < (big["hq_dp"] * 0.5)


def _select_top_tied(cands, eps=1e-9):
    """Return all records tied at the maximum (vaf, qual) within floating-point tolerance."""
    if not cands:
        return []
    top_vaf = max(c["vaf"] for c in cands)
    vaf_tied = [c for c in cands if abs(c["vaf"] - top_vaf) <= eps]
    top_qual = max(c["qual"] for c in vaf_tied)
    return [c for c in vaf_tied if abs(c["qual"] - top_qual) <= eps]


def _resolve_overlapping_deletions(del_winners, min_large_len):
    """Resolve cross-coordinate overlapping deletion conflicts order-independently.

    Returns (surviving_dels, tie_conflict_dels).
    """
    by_chrom = defaultdict(list)
    for d in del_winners:
        by_chrom[d["chrom"]].append(d)

    surviving = []
    tie_conflicts = []

    for chrom, dels in by_chrom.items():
        n = len(dels)
        visited = [False] * n
        for i in range(n):
            if visited[i]:
                continue
            # Build connected component under REF-span overlap (graph property -> order-independent)
            comp = []
            stack = [i]
            visited[i] = True
            while stack:
                cur = stack.pop()
                comp.append(dels[cur])
                for j in range(n):
                    if not visited[j] and _ref_spans_overlap(dels[cur], dels[j]):
                        visited[j] = True
                        stack.append(j)

            if len(comp) == 1:
                surviving.append(comp[0])
                continue

            # Exclude low-depth strictly interior repeat-bleed small deletions from blocking enclosing large deletions
            rem = [
                d
                for d in comp
                if not any(
                    other["rec_id"] != d["rec_id"] and _is_repeat_bleed_interior_del(d, other, min_large_len)
                    for other in comp
                )
            ]
            if not rem:
                rem = list(comp)

            # Iteratively resolve order-independently by (vaf, qual) waves
            while rem:
                top_tied = _select_top_tied(rem)
                if len(top_tied) == 1:
                    winner = top_tied[0]
                    surviving.append(winner)
                    rem = [x for x in rem if x["rec_id"] != winner["rec_id"] and not _ref_spans_overlap(x, winner)]
                    continue

                # Multiple deletions tied at top (vaf, qual): separate mutually overlapping from mutually disjoint
                tied_conflicting = [
                    d
                    for d in top_tied
                    if any(o["rec_id"] != d["rec_id"] and _ref_spans_overlap(d, o) for o in top_tied)
                ]
                tied_independent = [
                    d
                    for d in top_tied
                    if not any(o["rec_id"] != d["rec_id"] and _ref_spans_overlap(d, o) for o in top_tied)
                ]

                for w in tied_independent:
                    surviving.append(w)
                for tc in tied_conflicting:
                    tie_conflicts.append(tc)

                removed_set = tied_independent + tied_conflicting
                rem = [
                    x
                    for x in rem
                    if not any(x["rec_id"] == r["rec_id"] or _ref_spans_overlap(x, r) for r in removed_set)
                ]

    return surviving, tie_conflicts


def _subtract_0b_spans(s0, e0, del_0b_spans):
    """Subtract sorted non-overlapping 0-based half-open deletion spans from [s0, e0)."""
    if e0 <= s0:
        return []
    if not del_0b_spans:
        return [(s0, e0)]
    cur = s0
    out = []
    for ds, de in del_0b_spans:
        if de <= cur:
            continue
        if ds >= e0:
            break
        if ds > cur:
            out.append((cur, ds))
        cur = max(cur, de)
        if cur >= e0:
            break
    if cur < e0:
        out.append((cur, e0))
    return out


def _record_mask_span_0b(rec):
    """Return 0-based half-open (s0, e0) reference span to N-mask for an unresolved/tied record."""
    if rec["del_len"] > 0:
        return (rec["pos"] + len(rec["alt"]) - 1, rec["pos"] + len(rec["ref"]) - 1)
    return (rec["pos"] - 1, rec["pos"] + len(rec["ref"]) - 1)


def prepare_vcfs(args):
    meta_lines, chrom_header, raw_records = _load_vcf_file(args.input)
    if chrom_header is None:
        raise ValueError(f"Input VCF {args.input} is missing #CHROM header line.")

    raw_prefilter_path = getattr(args, "raw_vcf", None)
    large_vcf_path = getattr(args, "large_indels_vcf", None)
    large_json_path = getattr(args, "large_indels_json", None)
    large_json_out = getattr(args, "large_indels_json_out", None)
    ambiguity_mask_out = getattr(args, "ambiguity_mask_out", None)
    min_large_len = int(getattr(args, "min_large_indel_len", 35))
    min_large_ins_len = int(getattr(args, "min_large_ins_len", 15))
    max_large_len = int(getattr(args, "max_large_indel_len", 500))
    max_di_len = int(getattr(args, "max_di_junction_len", 8000))
    min_large_cons_freq = float(getattr(args, "min_large_indel_consensus_freq", 0.60))
    min_large_reads = int(getattr(args, "min_large_indel_reads", 10))
    raw_min_cons_depth = getattr(args, "min_consensus_depth", None)
    min_consensus_depth = args.min_coverage if raw_min_cons_depth is None else int(raw_min_cons_depth)

    li_meta, _li_chrom, li_raw_records = _load_vcf_file(large_vcf_path)
    meta_lines = _merge_header_lines(meta_lines, li_meta)
    contig_order = _extract_contig_order(meta_lines)

    # Load optional structured summary from detect_large_indels.py
    summary = {
        "consensus_large_indels": [],
        "di_junctions": [],
        "ambiguous_indel_regions": [],
        "orphan_clip_warnings": [],
        "tandem_duplications": [],
    }
    if large_json_path and os.path.exists(large_json_path):
        with open(large_json_path, "r") as f:
            loaded = json.load(f)
        if isinstance(loaded, dict):
            summary.update(loaded)

    next_rec_id = 0

    # 1. Parse large-indel VCF records first (they win deduplication over bcftools in 35-50 bp overlap zone)
    large_indel_records = []
    for parts in li_raw_records:
        if len(parts) < 8:
            continue
        chrom = parts[0]
        pos = int(parts[1])
        ref = parts[3]
        alt = parts[4]
        filt = parts[6].strip()
        info = parse_info_dict(parts[7])
        hq_dp, ref_ad, alt_ad = extract_hq_depth_and_ad(parts)
        vaf = (alt_ad / hq_dp) if hq_dp > 0 else float(info.get("AF", info.get("VAF", 0.0)))
        try:
            qual = float(parts[5]) if parts[5] != "." else 0.0
        except ValueError:
            qual = 0.0

        del_len = len(ref) - len(alt) if len(ref) > len(alt) else 0
        ins_len = len(alt) - len(ref) if len(alt) > len(ref) else 0
        is_ins = ins_len > 0 and del_len == 0
        is_di = (not is_ins) and (
            (filt == "DI_JUNCTION") or ("DI_JUNCTION" in info) or (max_large_len > 0 and del_len > max_large_len)
        )
        is_ambig = ("AMBIGUOUS_OVERLAPPING_DEL" in info) or ("AMBIGUOUS_OVERLAPPING_INS" in info)
        if is_ins:
            min_req_reads = min_large_reads if ins_len >= min_large_len else max(3, min(min_large_reads, args.min_coverage))
            provisional_eligible = (
                (not is_ambig)
                and (max_large_len <= 0 or ins_len <= max_large_len)
                and ("CONSENSUS" in info)
                and (vaf >= args.min_consensus_freq)
                and (alt_ad >= min_req_reads)
                and (hq_dp >= min_consensus_depth)
            )
        else:
            provisional_eligible = (
                (not is_di)
                and (not is_ambig)
                and ("CONSENSUS" in info)
                and (vaf >= min_large_cons_freq)
                and (alt_ad >= min_large_reads)
                and (hq_dp >= min_consensus_depth)
            )

        cons_gt = "1/1" if args.use_iupac else "1"
        rec_id = next_rec_id
        next_rec_id += 1
        large_indel_records.append({
            "rec_id": rec_id,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "ref_end": pos + len(ref) - 1,
            "del_len": del_len,
            "ins_len": ins_len,
            "del_start": (pos + len(alt)) if del_len > 0 else pos,
            "del_end": (pos + len(ref) - 1) if del_len > 0 else pos,
            "is_snp": False,
            "vaf": vaf,
            "qual": qual,
            "hq_dp": hq_dp,
            "ref_ad": ref_ad,
            "alt_ad": alt_ad,
            "is_di": is_di,
            "is_ambig": is_ambig,
            "is_ambig_del": "AMBIGUOUS_OVERLAPPING_DEL" in info,
            "is_ambig_ins": "AMBIGUOUS_OVERLAPPING_INS" in info,
            "is_oversized": (is_ins and max_large_len > 0 and ins_len > max_large_len),
            "is_large_del": (not is_di and del_len >= min_large_len),
            "provisional_eligible": provisional_eligible,
            "cons_gt": cons_gt,
            "is_iupac_mixed": False,
            "raw_parts": list(parts),
            "extra_tags": None,
            "source": "large_indel",
        })

    # 2. Parse bcftools input records, deduplicating against large_indel_records & enforcing DI/size ceiling
    bcftools_records = []
    for parts in raw_records:
        if len(parts) < 8:
            continue
        chrom = parts[0]
        pos = int(parts[1])
        ref = parts[3]
        alt = parts[4]
        if alt == "." or "," in alt:
            continue

        try:
            qual = float(parts[5]) if parts[5] != "." else 0.0
        except ValueError:
            qual = 0.0

        hq_dp, ref_ad, alt_ad = extract_hq_depth_and_ad(parts)
        if hq_dp <= 0:
            continue
        vaf = alt_ad / hq_dp

        if qual < args.min_variant_qual or hq_dp < args.min_coverage or vaf < args.min_freq:
            continue

        is_snp = (len(ref) == 1 and len(alt) == 1)
        del_len = (len(ref) - len(alt)) if len(ref) > len(alt) else 0
        ins_len = (len(alt) - len(ref)) if len(alt) > len(ref) else 0
        rec_stub = {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt}

        # Deduplicate bcftools deletions and insertions against competitively re-scored calls
        if del_len >= max(15, min_large_len - 5) and any(
            _same_large_deletion(rec_stub, li) for li in large_indel_records if li["del_len"] > 0
        ):
            continue
        if ins_len >= min_large_ins_len and any(
            _same_large_insertion(rec_stub, li) for li in large_indel_records if li.get("ins_len", 0) > 0
        ):
            continue

        # Enforce hard consensus deletion ceiling (protects both Illumina & ONT even when discovery is disabled)
        if max_large_len > 0 and del_len > max_large_len:
            if del_len <= max_di_len:
                rec_id = next_rec_id
                next_rec_id += 1
                bcftools_records.append({
                    "rec_id": rec_id,
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "ref_end": pos + len(ref) - 1,
                    "del_len": del_len,
                    "ins_len": 0,
                    "del_start": pos + len(alt),
                    "del_end": pos + len(ref) - 1,
                    "is_snp": False,
                    "vaf": vaf,
                    "qual": qual,
                    "hq_dp": hq_dp,
                    "ref_ad": ref_ad,
                    "alt_ad": alt_ad,
                    "is_di": True,
                    "is_ambig": False,
                    "is_ambig_del": False,
                    "is_ambig_ins": False,
                    "is_oversized": False,
                    "is_large_del": False,
                    "provisional_eligible": False,
                    "cons_gt": None,
                    "is_iupac_mixed": False,
                    "raw_parts": list(parts),
                    "extra_tags": ["SVTYPE=DEL", f"SVLEN=-{del_len}", "DI_JUNCTION", "CALLER=bcftools_cigar"],
                    "source": "bcftools_di",
                })
                del_start = pos + len(alt)
                del_end = pos + len(ref) - 1
                already_in_di = any(
                    d.get("reference") == chrom
                    and abs(d.get("del_start", -999) - del_start) <= 15
                    and abs(d.get("length", 0) - del_len) <= 15
                    for d in summary["di_junctions"]
                )
                if not already_in_di:
                    summary["di_junctions"].append({
                        "reference": chrom,
                        "position": pos,
                        "del_start": del_start,
                        "del_end": del_end,
                        "length": del_len,
                        "af": round(vaf, 4),
                        "depth": hq_dp,
                        "ad_del": alt_ad,
                        "ad_ref": ref_ad,
                        "adf": None,
                        "adr": None,
                        "tlen_shift": None,
                        "caller": "bcftools_cigar",
                        "near_primer": False,
                        "filter": "DI_JUNCTION",
                    })
            continue

        # Enforce hard consensus ceiling on oversized bcftools insertions (> max_large_indel_len)
        is_oversized_ins = (max_large_len > 0) and (ins_len > max_large_len)
        # Large deletions called directly by bcftools (e.g. ONT CIGAR D 35-500 bp or Illumina 35-45 bp)
        is_large_del = (max_large_len > 0) and (min_large_len <= del_len <= max_large_len)
        is_iupac_mixed = False
        if hq_dp < min_consensus_depth:
            provisional_eligible = False
            cons_gt = "1/1" if args.use_iupac else "1"
        elif is_oversized_ins:
            provisional_eligible = False
            cons_gt = "1/1" if args.use_iupac else "1"
        elif is_large_del:
            provisional_eligible = (vaf >= min_large_cons_freq) and (alt_ad >= min_large_reads)
            cons_gt = "1/1" if args.use_iupac else "1"
        elif not args.use_iupac:
            provisional_eligible = vaf >= args.min_consensus_freq
            cons_gt = "1"
        else:
            if not is_snp:
                provisional_eligible = vaf >= args.min_consensus_freq
                cons_gt = "1/1"
            else:
                if vaf >= args.max_iupac_freq:
                    provisional_eligible = True
                    cons_gt = "1/1"
                elif vaf >= args.min_iupac_freq:
                    provisional_eligible = True
                    cons_gt = "0/1"
                    is_iupac_mixed = True
                else:
                    provisional_eligible = False
                    cons_gt = "0/1"

        extra_tags = ["SVTYPE=DEL", f"SVLEN=-{del_len}", "CALLER=bcftools_cigar"] if is_large_del else None
        rec_id = next_rec_id
        next_rec_id += 1
        bcftools_records.append({
            "rec_id": rec_id,
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "ref_end": pos + len(ref) - 1,
            "del_len": del_len,
            "ins_len": ins_len,
            "del_start": (pos + len(alt)) if del_len > 0 else pos,
            "del_end": (pos + len(ref) - 1) if del_len > 0 else pos,
            "is_snp": is_snp,
            "vaf": vaf,
            "qual": qual,
            "hq_dp": hq_dp,
            "ref_ad": ref_ad,
            "alt_ad": alt_ad,
            "is_di": False,
            "is_ambig": False,
            "is_ambig_del": False,
            "is_ambig_ins": False,
            "is_oversized": is_oversized_ins,
            "is_large_del": is_large_del,
            "provisional_eligible": provisional_eligible,
            "cons_gt": cons_gt,
            "is_iupac_mixed": is_iupac_mixed,
            "raw_parts": list(parts),
            "extra_tags": extra_tags,
            "source": "bcftools",
        })

    all_records = bcftools_records + large_indel_records

    # 3. Resolve same-coordinate (chrom, pos) consensus winners & equal-support ties (order-independent)
    provisional_by_pos = defaultdict(list)
    for r in all_records:
        if r["provisional_eligible"] and not r["is_di"] and not r["is_ambig"]:
            provisional_by_pos[(r["chrom"], r["pos"])].append(r)

    coord_del_winners = []
    coord_non_del_winners = []  # each item: {"kind": "single", "rec": r} or {"kind": "iupac_merge", "recs": [r0, r1]}
    tie_conflict_recs = []

    for (chrom, pos), cands in provisional_by_pos.items():
        if len(cands) == 1:
            w = cands[0]
            if w["del_len"] > 0:
                coord_del_winners.append(w)
            else:
                coord_non_del_winners.append({"kind": "single", "rec": w})
            continue

        # IUPAC 1/2 biallelic merge when 2 mixed SNPs split a locus with REF < min_iupac_freq
        valid_refs = [c["ref_ad"] / c["hq_dp"] for c in cands if c["hq_dp"] > 0]
        if (
            args.use_iupac
            and len(cands) == 2
            and all(c["is_snp"] and c["cons_gt"] == "0/1" for c in cands)
            and valid_refs
            and min(valid_refs) < args.min_iupac_freq
        ):
            # Deterministic order-independent ALT ordering (IUPAC code is symmetric over {ALT1, ALT2})
            cands_sorted = sorted(cands, key=lambda x: (-x["vaf"], -x["qual"], x["alt"]))
            coord_non_del_winners.append({"kind": "iupac_merge", "recs": cands_sorted})
            continue

        top_tied = _select_top_tied(cands)
        if len(top_tied) == 1:
            w = top_tied[0]
            if w["del_len"] > 0:
                coord_del_winners.append(w)
            else:
                coord_non_del_winners.append({"kind": "single", "rec": w})
        else:
            # Equal-support tie: promote neither allele and mask conflicted site/span to 'N'
            tie_conflict_recs.extend(top_tied)

    # 4. Resolve cross-coordinate overlapping deletion conflicts order-independently BEFORE interior suppression
    surviving_dels, del_tie_conflicts = _resolve_overlapping_deletions(coord_del_winners, min_large_len)
    tie_conflict_recs.extend(del_tie_conflicts)
    tie_conflict_rec_ids = {r["rec_id"] for r in tie_conflict_recs}

    # Build final surviving deletion spans (1-based inclusive [del_start, del_end] and 0-based [s0, e0))
    surviving_del_ids = {d["rec_id"] for d in surviving_dels}
    surviving_all_del_spans = [
        (d["chrom"], d["pos"], d["del_start"], d["del_end"], d["del_len"], d["rec_id"])
        for d in surviving_dels
    ]
    surviving_large_del_spans = [
        span for span in surviving_all_del_spans if span[4] >= min_large_len
    ]

    surviving_del_0b_by_chrom = defaultdict(list)
    for d in surviving_dels:
        s0 = d["del_start"] - 1
        e0 = d["del_end"]
        if e0 > s0:
            surviving_del_0b_by_chrom[d["chrom"]].append((s0, e0))
    for chrom in surviving_del_0b_by_chrom:
        ivals = sorted(surviving_del_0b_by_chrom[chrom])
        acc = [ivals[0]]
        for s0, e0 in ivals[1:]:
            if s0 <= acc[-1][1]:
                acc[-1] = (acc[-1][0], max(acc[-1][1], e0))
            else:
                acc.append((s0, e0))
        surviving_del_0b_by_chrom[chrom] = acc

    def _is_strictly_interior_to_spans(rec, spans):
        """True if rec falls strictly inside deleted bases [d_start .. d_end] of a surviving deletion."""
        if rec["rec_id"] in surviving_del_ids:
            return False
        rec_start = rec["pos"]
        rec_end = rec["ref_end"]
        for s_chrom, _s_pos, d_start, d_end, _s_len, s_id in spans:
            if rec["chrom"] != s_chrom or rec["rec_id"] == s_id:
                continue
            if len(rec["ref"]) == 1:
                if d_start <= rec_start <= d_end:
                    return True
            else:
                if d_start <= rec_start and rec_end <= d_end:
                    return True
        return False

    def _overlaps_any_surviving_del_bases(rec):
        """True if rec's REF span overlaps deleted bases [d_start .. d_end] of any surviving deletion."""
        if rec["rec_id"] in surviving_del_ids:
            return False
        rec_start = rec["pos"]
        rec_end = rec["ref_end"]
        for s_chrom, _s_pos, d_start, d_end, _s_len, s_id in surviving_all_del_spans:
            if rec["chrom"] != s_chrom or rec["rec_id"] == s_id:
                continue
            if rec_start <= d_end and rec_end >= d_start:
                return True
        return False

    # 5. Assemble provisional post-conflict consensus entries (before final ambiguity-mask reconciliation)
    raw_consensus_entries = []  # (chrom, pos, ref, alt, parts, rec_ids_set)
    final_consensus_rec_ids = set()
    final_iupac_mixed_rec_ids = set()
    final_promoted_keys = set()

    # 5a. Surviving deletions enter consensus.vcf
    for d in surviving_dels:
        p = set_sample_gt(d["raw_parts"], d["cons_gt"])
        p[6] = "PASS"
        p[7] = append_info_tags(p[7], d["vaf"], True, extra_tags=d["extra_tags"])
        raw_consensus_entries.append((d["chrom"], d["pos"], d["ref"], d["alt"], p, {d["rec_id"]}))
        final_consensus_rec_ids.add(d["rec_id"])
        final_promoted_keys.add((d["chrom"], d["pos"]))

        # Record bcftools_cigar large deletions in summary ONLY after surviving final resolution
        if d["source"] == "bcftools" and d["is_large_del"]:
            already_in_cons = any(
                item.get("reference") == d["chrom"]
                and abs(item.get("del_start", -999) - d["del_start"]) <= 15
                and abs(item.get("length", 0) - d["del_len"]) <= 15
                for item in summary["consensus_large_indels"]
            )
            if not already_in_cons:
                summary["consensus_large_indels"].append({
                    "svtype": "DEL",
                    "reference": d["chrom"],
                    "position": d["pos"],
                    "del_start": d["del_start"],
                    "del_end": d["del_end"],
                    "length": d["del_len"],
                    "af": round(d["vaf"], 4),
                    "depth": d["hq_dp"],
                    "ad_del": d["alt_ad"],
                    "ad_ref": d["ref_ad"],
                    "adf": None,
                    "adr": None,
                    "tlen_shift": None,
                    "caller": "bcftools_cigar",
                    "near_primer": False,
                })

    # 5b. Surviving non-deletion winners not overlapping any final surviving deletion's deleted bases
    for entry in coord_non_del_winners:
        if entry["kind"] == "single":
            r = entry["rec"]
            if _overlaps_any_surviving_del_bases(r):
                continue
            p = set_sample_gt(r["raw_parts"], r["cons_gt"])
            p[6] = "PASS"
            extra = list(r["extra_tags"] or [])
            if r["is_iupac_mixed"]:
                extra.append("IUPAC_MIXED")
                final_iupac_mixed_rec_ids.add(r["rec_id"])
            p[7] = append_info_tags(p[7], r["vaf"], True, extra_tags=extra or None)
            raw_consensus_entries.append((r["chrom"], r["pos"], r["ref"], r["alt"], p, {r["rec_id"]}))
            final_consensus_rec_ids.add(r["rec_id"])
            final_promoted_keys.add((r["chrom"], r["pos"]))
        else:
            r0, r1 = entry["recs"]
            if _overlaps_any_surviving_del_bases(r0):
                continue
            p = set_sample_gt(r0["raw_parts"], "1/2")
            p[4] = f"{r0['alt']},{r1['alt']}"
            p[6] = "PASS"
            if len(p) >= 10 and "AD" in p[8].split(":"):
                fmt_keys = p[8].split(":")
                smp_vals = p[9].split(":")
                ad_idx = fmt_keys.index("AD")
                smp_vals[ad_idx] = f"{r0['ref_ad']},{r0['alt_ad']},{r1['alt_ad']}"
                p[9] = ":".join(smp_vals)
            p[7] = append_info_tags(p[7], r0["vaf"] + r1["vaf"], True, extra_tags=["IUPAC_MIXED"])
            raw_consensus_entries.append((r0["chrom"], r0["pos"], r0["ref"], p[4], p, {r0["rec_id"], r1["rec_id"]}))
            final_consensus_rec_ids.add(r0["rec_id"])
            final_consensus_rec_ids.add(r1["rec_id"])
            final_iupac_mixed_rec_ids.add(r0["rec_id"])
            final_iupac_mixed_rec_ids.add(r1["rec_id"])
            final_promoted_keys.add((r0["chrom"], r0["pos"]))

    # 6. Compute unresolved / split-allele ambiguity mask (0-based half-open BED intervals)
    raw_ambig_spans = defaultdict(list)

    def _add_ambig_span(chrom, s0, e0):
        for sub_s, sub_e in _subtract_0b_spans(s0, e0, surviving_del_0b_by_chrom.get(chrom, [])):
            if sub_e > sub_s:
                raw_ambig_spans[chrom].append((sub_s, sub_e))

    # 6a. Per-base WT check across AMBIGUOUS_OVERLAPPING_DEL regions (only mask bases where WT < min_consensus_freq)
    ambig_region_spans_by_chrom = defaultdict(list)
    for reg in summary.get("ambiguous_indel_regions", []) or []:
        r_chrom = reg.get("reference")
        r_start = int(reg.get("start", 0))
        r_end = int(reg.get("end", 0))
        competing = reg.get("competing_deletions", []) or []
        if not r_chrom or r_start <= 0 or r_end < r_start or not competing:
            continue
        ambig_region_spans_by_chrom[r_chrom].append((r_start, r_end))
        for p1 in range(r_start, r_end + 1):
            del_af_p = sum(
                float(c.get("af", 0.0))
                for c in competing
                if int(c.get("del_start", 0)) <= p1 <= int(c.get("del_end", 0))
            )
            wt_af_p = max(0.0, 1.0 - del_af_p)
            if wt_af_p < args.min_consensus_freq:
                _add_ambig_span(r_chrom, p1 - 1, p1)

    # 6b. Equal-support tie conflicts from Phase 3 & Phase 4 (prevents arbitrary order-dependent winners or silent REF)
    for r in tie_conflict_recs:
        s0, e0 = _record_mask_span_0b(r)
        _add_ambig_span(r["chrom"], s0, e0)

    # 6c. Unresolved non-DI, non-oversized filtered records where no allele entered consensus AND REF < min_consensus_freq
    unresolved_by_pos = defaultdict(list)
    for r in all_records:
        if r["is_di"] or r.get("is_oversized") or r.get("is_ambig_del"):
            continue
        if r["hq_dp"] < min_consensus_depth:
            continue
        if r["rec_id"] in final_consensus_rec_ids or r["rec_id"] in tie_conflict_rec_ids:
            continue
        if (r["chrom"], r["pos"]) in final_promoted_keys:
            continue
        if _is_strictly_interior_to_spans(r, surviving_all_del_spans):
            continue
        unresolved_by_pos[(r["chrom"], r["pos"])].append(r)

    for (chrom, _pos), recs in unresolved_by_pos.items():
        valid_ref_freqs = [r["ref_ad"] / r["hq_dp"] for r in recs if r["hq_dp"] > 0]
        if not valid_ref_freqs:
            continue
        ref_freq = min(valid_ref_freqs)
        has_ambig_ins = any(r.get("is_ambig_ins") for r in recs)
        if ref_freq < args.min_consensus_freq or (has_ambig_ins and sum(r["vaf"] for r in recs) > (1.0 - args.min_consensus_freq)):
            for r in recs:
                s0, e0 = _record_mask_span_0b(r)
                _add_ambig_span(chrom, s0, e0)

    # 6d. Pre-filter normalized --raw-vcf scan exclusively for ambiguity_mask.bed:
    #     catches well-covered split-allele sites removed by reporting AF (e.g. ONT min_freq=0.50: 20% REF / 45% ALT1 / 35% ALT2)
    #     and DP-filtered majority-ALT / minority-REF sites without altering the public reported VCF.
    if raw_prefilter_path and os.path.exists(raw_prefilter_path):
        _rmeta, _rchrom, prefilter_rows = _load_vcf_file(raw_prefilter_path)
        raw_unresolved_by_pos = defaultdict(list)
        for parts in prefilter_rows:
            if len(parts) < 8:
                continue
            chrom = parts[0]
            pos = int(parts[1])
            ref = parts[3]
            alt = parts[4]
            if alt == "." or "," in alt:
                continue
            try:
                qual = float(parts[5]) if parts[5] != "." else 0.0
            except ValueError:
                qual = 0.0
            hq_dp, ref_ad, alt_ad = extract_hq_depth_and_ad(parts)
            if hq_dp <= 0:
                continue
            del_len = (len(ref) - len(alt)) if len(ref) > len(alt) else 0
            ins_len = (len(alt) - len(ref)) if len(alt) > len(ref) else 0
            # Never N-mask DI junctions or oversized indels
            if max_large_len > 0 and (del_len > max_large_len or ins_len > max_large_len):
                continue
            # Do not override loci already resolved by consensus or competitively re-scored large indels
            if (chrom, pos) in final_promoted_keys:
                continue
            rec_stub = {
                "rec_id": -1,
                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "ref_end": pos + len(ref) - 1,
                "del_len": del_len,
                "ins_len": ins_len,
                "hq_dp": hq_dp,
                "ref_ad": ref_ad,
                "alt_ad": alt_ad,
                "vaf": alt_ad / hq_dp,
                "qual": qual,
            }
            if _is_strictly_interior_to_spans(rec_stub, surviving_all_del_spans):
                continue
            if del_len >= max(15, min_large_len - 5) and any(
                _same_large_deletion(rec_stub, li) for li in large_indel_records if li["del_len"] > 0
            ):
                continue
            if ins_len >= min_large_ins_len and any(
                _same_large_insertion(rec_stub, li) for li in large_indel_records if li.get("ins_len", 0) > 0
            ):
                continue
            if del_len > 0 and any(
                pos + len(alt) <= re_1b and pos + len(ref) - 1 >= rs_1b
                for rs_1b, re_1b in ambig_region_spans_by_chrom.get(chrom, [])
            ):
                continue
            raw_unresolved_by_pos[(chrom, pos)].append(rec_stub)

        for (chrom, _pos), recs in raw_unresolved_by_pos.items():
            max_qual = max(r["qual"] for r in recs)
            if max_qual < args.min_variant_qual:
                continue
            max_dp = max(r["hq_dp"] for r in recs)
            ref_freq = min(r["ref_ad"] / r["hq_dp"] for r in recs if r["hq_dp"] > 0)
            max_vaf = max(r["vaf"] for r in recs)

            well_covered_split = (max_dp >= min_consensus_depth) and (ref_freq < args.min_consensus_freq)
            dp_filtered_non_ref = (0 < max_dp < args.min_coverage) and (
                max_vaf >= args.min_consensus_freq or ref_freq < args.min_consensus_freq
            )
            if well_covered_split or dp_filtered_non_ref:
                for r in recs:
                    s0, e0 = _record_mask_span_0b(r)
                    _add_ambig_span(chrom, s0, e0)

    # Merge overlapping/adjacent ambiguity spans per contig
    merged_ambig_bed = []
    ambig_intervals_json = []
    merged_ambig_0b_by_chrom = {}
    for chrom in sorted(raw_ambig_spans.keys(), key=lambda c: (contig_order.get(c, 999999), c)):
        ivals = sorted(raw_ambig_spans[chrom])
        if not ivals:
            continue
        acc = [ivals[0]]
        for s0, e0 in ivals[1:]:
            if s0 <= acc[-1][1]:
                acc[-1] = (acc[-1][0], max(acc[-1][1], e0))
            else:
                acc.append((s0, e0))
        merged_ambig_0b_by_chrom[chrom] = acc
        for s0, e0 in acc:
            merged_ambig_bed.append(f"{chrom}\t{s0}\t{e0}\n")
            ambig_intervals_json.append({"reference": chrom, "start": s0 + 1, "end": e0})

    if ambiguity_mask_out:
        with open(ambiguity_mask_out, "w") as f:
            f.writelines(merged_ambig_bed)

    summary["ambiguous_mask_intervals"] = ambig_intervals_json

    # 6.5 Final reconciliation pass (R3): strip any consensus variant overlapping finalized
    #     ambiguity_mask.bed so consensus.vcf, reported CONSENSUS flags, JSON/TSV, and FASTA
    #     ('N' at masked positions) never diverge.
    def _overlaps_final_ambiguity(chrom, pos, ref_allele):
        spans = merged_ambig_0b_by_chrom.get(chrom)
        if not spans:
            return False
        s0 = pos - 1
        e0 = pos + len(ref_allele) - 1
        for as0, ae0 in spans:
            if s0 < ae0 and e0 > as0:
                return True
        return False

    consensus_entries = []  # (chrom, pos, ref, alt, parts)
    ambig_masked_rec_ids = set()
    for chrom, pos, ref_a, alt_a, p_parts, rids in raw_consensus_entries:
        if _overlaps_final_ambiguity(chrom, pos, ref_a):
            final_consensus_rec_ids.difference_update(rids)
            final_iupac_mixed_rec_ids.difference_update(rids)
            ambig_masked_rec_ids.update(rids)
            continue
        consensus_entries.append((chrom, pos, ref_a, alt_a, p_parts))

    # 6.6 Build final reported VCF records strictly from the reconciled final consensus decision
    reported_entries = []  # (chrom, pos, del_len, ref, alt, parts)
    for r in all_records:
        in_consensus = r["rec_id"] in final_consensus_rec_ids
        is_mixed = r["rec_id"] in final_iupac_mixed_rec_ids
        is_ambig_masked = r["rec_id"] in ambig_masked_rec_ids
        interior_to_large_del = (not r["is_di"]) and (not in_consensus) and _is_strictly_interior_to_spans(
            r, surviving_large_del_spans
        )
        extra = list(r["extra_tags"] or [])

        if r["is_di"]:
            rep_parts = set_sample_gt(r["raw_parts"], "0/1")
            rep_parts[6] = "DI_JUNCTION"
            if "DI_JUNCTION" not in extra:
                extra.append("DI_JUNCTION")
            rep_parts[7] = append_info_tags(rep_parts[7], r["vaf"], None, extra_tags=extra)
        elif in_consensus:
            rep_gt = "0/1" if is_mixed else r["cons_gt"]
            rep_parts = set_sample_gt(r["raw_parts"], rep_gt)
            rep_parts[6] = "PASS"
            if is_mixed:
                extra.append("IUPAC_MIXED")
            rep_parts[7] = append_info_tags(rep_parts[7], r["vaf"], True, extra_tags=extra or None)
        elif interior_to_large_del:
            rep_parts = set_sample_gt(r["raw_parts"], "0/1")
            rep_parts[6] = "INTERIOR_TO_CONSENSUS_DEL"
            rep_parts[7] = append_info_tags(rep_parts[7], r["vaf"], False, extra_tags=extra or None)
        else:
            rep_parts = set_sample_gt(r["raw_parts"], "0/1")
            rep_parts[6] = "PASS"
            if r["rec_id"] in tie_conflict_rec_ids and r["del_len"] > 0:
                extra.append("AMBIGUOUS_OVERLAPPING_DEL")
            if is_ambig_masked:
                extra.append("AMBIGUOUS_MASKED")
            rep_parts[7] = append_info_tags(rep_parts[7], r["vaf"], False, extra_tags=extra or None)

        reported_entries.append((r["chrom"], r["pos"], r["del_len"], r["ref"], r["alt"], rep_parts))

    # 7. Coordinate-sort both VCFs deterministically so bgzip + tabix always succeeds cleanly
    def _sort_key_rep(item):
        chrom, pos, del_len, ref, alt, _parts = item
        return (contig_order.get(chrom, 999999), chrom, pos, del_len, ref, alt)

    def _sort_key_cons(item):
        chrom, pos, ref, alt, _parts = item
        return (contig_order.get(chrom, 999999), chrom, pos, ref, alt)

    reported_lines = ["\t".join(x[5]) for x in sorted(reported_entries, key=_sort_key_rep)]
    consensus_lines = ["\t".join(x[4]) for x in sorted(consensus_entries, key=_sort_key_cons)]

    header_block = meta_lines + [chrom_header]
    with open(args.reported_out, "w") as f:
        f.write("\n".join(header_block + reported_lines) + "\n")
    with open(args.consensus_out, "w") as f:
        f.write("\n".join(header_block + consensus_lines) + "\n")

    if large_json_out:
        # Keep only consensus_large_indels that actually survived into consensus_vcf
        surviving_cons = set()
        for chrom, pos, ref_a, alt_a, _p_parts in consensus_entries:
            first_alt = alt_a.split(",")[0]
            if len(ref_a) > len(first_alt):
                surviving_cons.add((chrom, pos, "DEL", len(ref_a) - len(first_alt)))
            elif len(first_alt) > len(ref_a):
                surviving_cons.add((chrom, pos, "INS", len(first_alt) - len(ref_a)))
        summary["consensus_large_indels"] = [
            item
            for item in summary.get("consensus_large_indels", [])
            if (
                item.get("reference"),
                int(item.get("position", 0)),
                str(item.get("svtype", "DEL")).upper(),
                int(item.get("length", 0)),
            ) in surviving_cons
        ]

        # Cross-annotate tandem_duplications explained by a promoted consensus INS+DEL translocation pair
        cons_dels = [c for c in summary.get("consensus_large_indels", []) if str(c.get("svtype", "DEL")).upper() == "DEL"]
        cons_ins = [c for c in summary.get("consensus_large_indels", []) if str(c.get("svtype", "DEL")).upper() == "INS"]
        for td in summary.get("tandem_duplications", []):
            if td.get("explained_by_translocation"):
                continue
            td_ref = td.get("reference")
            td_s = int(td.get("start", 0))
            td_e = int(td.get("end", 0))
            for ins_item in cons_ins:
                if ins_item.get("reference") != td_ref:
                    continue
                ins_pos = int(ins_item.get("position", 0))
                ins_l = int(ins_item.get("length", 0))
                for del_item in cons_dels:
                    if del_item.get("reference") != td_ref:
                        continue
                    d_s = int(del_item.get("del_start", 0))
                    d_e = int(del_item.get("del_end", 0))
                    d_l = int(del_item.get("length", 0))
                    if abs(ins_l - d_l) > 5:
                        continue
                    if (abs(td_s - ins_pos) <= 5 and abs(td_e - d_e) <= 5) or (abs(td_s - d_s) <= 5 and abs(td_e - ins_pos) <= 5):
                        td["explained_by_translocation"] = True
                        td["resolved_ins_pos"] = ins_pos
                        td["resolved_del_start"] = d_s
                        td["resolved_del_end"] = d_e
                        td["note"] = (
                            f"Explained by promoted {ins_l}-bp intragenic translocation "
                            f"(DEL {d_s}-{d_e} -> INS {ins_pos})"
                        )
                        break
                if td.get("explained_by_translocation"):
                    break
        with open(large_json_out, "w") as f:
            json.dump(summary, f, indent=2)


def main():
    args = parse_args()
    if not (0.0 <= args.min_freq <= 1.0):
        print("Error: --min-freq must be in [0, 1].", file=sys.stderr)
        sys.exit(1)
    if not (0.0 <= args.min_iupac_freq < args.max_iupac_freq <= 1.0):
        print("Error: require 0 <= --min-iupac-freq < --max-iupac-freq <= 1.", file=sys.stderr)
        sys.exit(1)
    if args.min_consensus_depth is not None and args.min_consensus_depth < args.min_coverage:
        print("Error: --min-consensus-depth must be >= --min-coverage.", file=sys.stderr)
        sys.exit(1)
    prepare_vcfs(args)


if __name__ == "__main__":
    main()
