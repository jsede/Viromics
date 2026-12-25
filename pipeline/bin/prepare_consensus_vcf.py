#!/usr/bin/env python3
"""
Decouples reported subclonal/major variants from consensus variant selection,
merges competitively re-scored large indels & DI junctions, enforces the
--max-large-indel-len DI-particle ceiling across both Illumina and ONT, and
strips spurious interior variants falling inside promoted consensus deletions.

- Reported VCF keeps every normalized biallelic record passing QUAL, HQ depth
  (FORMAT/DP), and allele frequency (FORMAT/AD[0:1] / FORMAT/DP >= min_freq),
  plus FILTER=DI_JUNCTION records (> max_large_indel_len) and flags variants
  strictly interior to a promoted consensus large deletion as
  FILTER=INTERIOR_TO_CONSENSUS_DEL.
- Consensus VCF admits ONLY alleles appropriate for consensus assembly:
  * Haploid mode (--use-iupac false): VAF >= min_consensus_freq, GT=1.
  * IUPAC mode (--use-iupac true):
      - Indels/MNPs: VAF >= min_consensus_freq, GT=1/1 (never 0/1 IUPAC).
      - Biallelic SNPs: VAF >= max_iupac_freq -> GT=1/1 (fixed);
        min_iupac_freq <= VAF < max_iupac_freq -> GT=0/1 (IUPAC ambiguity).
  * Large deletions (>= min_large_indel_len): require length <= max_large_indel_len,
    VAF >= min_large_indel_consensus_freq, and alt_ad >= min_large_indel_reads.
  * Never promotes DI_JUNCTION (> max_large_indel_len) or AMBIGUOUS_OVERLAPPING_DEL.
  * Strips SNPs/small indels strictly inside (L+1 .. R-1) of promoted consensus
    deletions and emits coordinate-sorted VCFs ready for bgzip + tabix.
"""

import argparse
from collections import defaultdict
import json
import os
import sys


REQUIRED_HEADERS = [
    '##FILTER=<ID=DI_JUNCTION,Description="Large structural deletion (> max_large_indel_len); logged for surveillance only and blocked from consensus">',
    '##FILTER=<ID=INTERIOR_TO_CONSENSUS_DEL,Description="Variant falls strictly inside a promoted consensus large deletion (e.g. repeat bleed); excluded from consensus and variant summary">',
    '##INFO=<ID=VAF,Number=1,Type=Float,Description="Per-allele variant allele frequency from FORMAT/AD and FORMAT/DP">',
    '##INFO=<ID=SUBCLONAL,Number=0,Type=Flag,Description="Variant below consensus allele frequency threshold">',
    '##INFO=<ID=CONSENSUS,Number=0,Type=Flag,Description="Variant included in consensus sequence">',
    '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Structural variant type">',
    '##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Difference in length between ALT and REF alleles">',
    '##INFO=<ID=CALLER,Number=1,Type=String,Description="Variant/junction calling source">',
    '##INFO=<ID=DI_JUNCTION,Number=0,Type=Flag,Description="Candidate defective interfering (DI) RNA junction exceeding max_large_indel_len">',
]


def parse_args():
    parser = argparse.ArgumentParser(description="Prepare decoupled reported and consensus VCFs.")
    parser.add_argument("--input", required=True, help="Normalized input VCF path (from bcftools)")
    parser.add_argument("--reported-out", required=True, help="Output path for reported VCF")
    parser.add_argument("--consensus-out", required=True, help="Output path for consensus VCF")
    parser.add_argument("--min-freq", type=float, required=True, help="Minimum VAF to report variant")
    parser.add_argument("--min-consensus-freq", type=float, default=0.50, help="Minimum VAF for haploid consensus / major indels")
    parser.add_argument("--min-coverage", type=int, required=True, help="Minimum HQ depth (FORMAT/DP)")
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
        return parts + ["GT", gt]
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
    """Append VAF and CONSENSUS/SUBCLONAL tags cleanly to INFO column."""
    items = [
        x
        for x in info_str.split(";")
        if x and x != "." and not x.startswith("VAF=") and x not in ("SUBCLONAL", "CONSENSUS")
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
    meta_lines = []
    chrom_header = None
    records = []
    if not vcf_path or not os.path.exists(vcf_path):
        return meta_lines, chrom_header, records
    with open(vcf_path, "r") as f:
        for raw_line in f:
            line = raw_line.rstrip("\n")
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


def prepare_vcfs(args):
    meta_lines, chrom_header, raw_records = _load_vcf_file(args.input)
    if chrom_header is None:
        raise ValueError(f"Input VCF {args.input} is missing #CHROM header line.")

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
        is_di = (not is_ins) and ((filt == "DI_JUNCTION") or ("DI_JUNCTION" in info) or (max_large_len > 0 and del_len > max_large_len))
        is_ambig = ("AMBIGUOUS_OVERLAPPING_DEL" in info) or ("AMBIGUOUS_OVERLAPPING_INS" in info)
        if is_ins:
            min_req_reads = min_large_reads if ins_len >= min_large_len else max(3, min(min_large_reads, args.min_coverage))
            eligible = (
                (not is_ambig)
                and (max_large_len <= 0 or ins_len <= max_large_len)
                and ("CONSENSUS" in info)
                and (vaf >= args.min_consensus_freq)
                and (alt_ad >= min_req_reads)
                and (hq_dp >= args.min_coverage)
            )
        else:
            eligible = (
                (not is_di)
                and (not is_ambig)
                and ("CONSENSUS" in info)
                and (vaf >= min_large_cons_freq)
                and (alt_ad >= min_large_reads)
                and (hq_dp >= args.min_coverage)
            )

        cons_gt = "1/1" if args.use_iupac else "1"
        rep_gt = cons_gt if eligible else "0/1"
        rep_parts = set_sample_gt(parts, rep_gt)
        if is_di:
            rep_parts[6] = "DI_JUNCTION"
            rep_parts[7] = append_info_tags(rep_parts[7], vaf, None, extra_tags=["DI_JUNCTION"])
        else:
            rep_parts[6] = "PASS"
            rep_parts[7] = append_info_tags(rep_parts[7], vaf, eligible)

        large_indel_records.append({
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "del_len": del_len,
            "ins_len": ins_len,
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
            "is_oversized": False,
            "eligible": eligible,
            "cons_gt": cons_gt,
            "rep_parts": rep_parts,
            "cons_parts": set_sample_gt(parts, cons_gt) if eligible else None,
            "source": "large_indel",
        })

    # 2. Parse bcftools input records, deduplicating against large_indel_records & enforcing DI ceiling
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
        if del_len >= max(15, min_large_len - 5) and any(_same_large_deletion(rec_stub, li) for li in large_indel_records if li["del_len"] > 0):
            continue
        if ins_len >= min_large_ins_len and any(_same_large_insertion(rec_stub, li) for li in large_indel_records if li.get("ins_len", 0) > 0):
            continue

        # Enforce hard consensus deletion ceiling (also protects ONT CIGAR D DI particles)
        if max_large_len > 0 and del_len > max_large_len:
            if del_len <= max_di_len:
                rep_parts = set_sample_gt(parts, "0/1")
                rep_parts[6] = "DI_JUNCTION"
                rep_parts[7] = append_info_tags(
                    rep_parts[7],
                    vaf,
                    None,
                    extra_tags=[f"SVTYPE=DEL", f"SVLEN=-{del_len}", "DI_JUNCTION", "CALLER=bcftools_cigar"],
                )
                bcftools_records.append({
                    "chrom": chrom,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "del_len": del_len,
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
                    "eligible": False,
                    "cons_gt": None,
                    "rep_parts": rep_parts,
                    "cons_parts": None,
                    "source": "bcftools_di",
                })
                # Record in structured DI junctions summary if not already present
                del_start = pos + len(alt)
                del_end = pos + len(ref) - 1
                already_in_di = any(
                    d.get("reference") == chrom and abs(d.get("del_start", -999) - del_start) <= 15 and abs(d.get("length", 0) - del_len) <= 15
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
        if is_oversized_ins:
            eligible = False
            cons_gt = "1/1" if args.use_iupac else "1"
            rep_gt = "0/1"
        elif is_large_del:
            eligible = (vaf >= min_large_cons_freq) and (alt_ad >= min_large_reads)
            cons_gt = "1/1" if args.use_iupac else "1"
            rep_gt = cons_gt if eligible else "0/1"
        elif not args.use_iupac:
            eligible = vaf >= args.min_consensus_freq
            cons_gt = "1"
            rep_gt = "1" if eligible else "0/1"
        else:
            if not is_snp:
                eligible = vaf >= args.min_consensus_freq
                cons_gt = "1/1"
                rep_gt = "1/1" if eligible else "0/1"
            else:
                if vaf >= args.max_iupac_freq:
                    eligible = True
                    cons_gt = "1/1"
                elif vaf >= args.min_iupac_freq:
                    eligible = True
                    cons_gt = "0/1"
                else:
                    eligible = False
                    cons_gt = "0/1"
                rep_gt = cons_gt

        extra_tags = [f"SVTYPE=DEL", f"SVLEN=-{del_len}", "CALLER=bcftools_cigar"] if is_large_del else None
        rep_parts = set_sample_gt(parts, rep_gt)
        rep_parts[7] = append_info_tags(rep_parts[7], vaf, eligible, extra_tags=extra_tags)

        cons_parts = None
        if eligible:
            cons_parts = set_sample_gt(parts, cons_gt)
            cons_parts[7] = append_info_tags(cons_parts[7], vaf, True, extra_tags=extra_tags)
            if is_large_del:
                del_start = pos + len(alt)
                del_end = pos + len(ref) - 1
                already_in_cons = any(
                    d.get("reference") == chrom and abs(d.get("del_start", -999) - del_start) <= 15 and abs(d.get("length", 0) - del_len) <= 15
                    for d in summary["consensus_large_indels"]
                )
                if not already_in_cons:
                    summary["consensus_large_indels"].append({
                        "svtype": "DEL",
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
                    })

        bcftools_records.append({
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "del_len": del_len,
            "ins_len": ins_len,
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
            "eligible": eligible,
            "cons_gt": cons_gt,
            "rep_parts": rep_parts,
            "cons_parts": cons_parts,
            "source": "bcftools",
        })

    all_records = bcftools_records + large_indel_records

    # 3. Identify promoted consensus large deletion intervals (1-based inclusive [del_start, del_end])
    #    and ALL promoted consensus deletions to prevent bcftools consensus overlap conflicts.
    promoted_large_del_spans = []
    promoted_all_del_spans = []
    for r in all_records:
        if r["eligible"] and not r["is_di"] and r["del_len"] > 0:
            del_start = r["pos"] + len(r["alt"])
            del_end = r["pos"] + len(r["ref"]) - 1
            span = (r["chrom"], r["pos"], del_start, del_end, r["del_len"])
            promoted_all_del_spans.append(span)
            if r["del_len"] >= min_large_len:
                promoted_large_del_spans.append(span)

    def _is_interior_to_spans(rec, spans):
        rec_start = rec["pos"]
        rec_end = rec["pos"] + len(rec["ref"]) - 1
        for s_chrom, s_pos, d_start, d_end, s_len in spans:
            if rec["chrom"] != s_chrom:
                continue
            if rec["pos"] == s_pos and rec["del_len"] == s_len:
                continue
            # Strictly inside deleted bases [d_start .. d_end] (or overlapping deleted bases for a smaller variant)
            if rec_start >= d_start and rec_start <= d_end:
                return True
            if rec_end >= d_start and rec_start <= d_end and rec["del_len"] < s_len:
                return True
        return False

    # 4. Build final reported and consensus candidate lists
    reported_entries = []
    consensus_candidates = defaultdict(list)

    for r in all_records:
        interior_to_large_del = (not r["is_di"]) and _is_interior_to_spans(r, promoted_large_del_spans)
        interior_to_any_del = (not r["is_di"]) and _is_interior_to_spans(r, promoted_all_del_spans)

        rep_parts = list(r["rep_parts"])
        if interior_to_large_del:
            # Flag spurious interior variants (e.g. repeat-bleed SNPs inside a consensus large deletion)
            # so they are excluded from consensus AND excluded from standard FILTER=PASS variant summaries.
            rep_parts[6] = "INTERIOR_TO_CONSENSUS_DEL"
            rep_parts[7] = append_info_tags(rep_parts[7], r["vaf"], False)
        reported_entries.append((r["chrom"], r["pos"], r["del_len"], rep_parts))

        if r["eligible"] and not r["is_di"] and not interior_to_any_del and r["cons_parts"] is not None:
            key = (r["chrom"], r["pos"])
            consensus_candidates[key].append({
                "parts": list(r["cons_parts"]),
                "ref": r["ref"],
                "alt": r["alt"],
                "is_snp": r["is_snp"],
                "vaf": r["vaf"],
                "qual": r["qual"],
                "hq_dp": r["hq_dp"],
                "ref_ad": r["ref_ad"],
                "alt_ad": r["alt_ad"],
                "gt": r["cons_gt"],
            })

    consensus_entries = []
    for key, cands in consensus_candidates.items():
        chrom, pos = key
        if len(cands) == 1:
            c = cands[0]
            p = list(c["parts"])
            p[7] = append_info_tags(p[7], c["vaf"], True)
            consensus_entries.append((chrom, pos, p))
            continue

        # Multiple consensus-eligible alleles at the same (chrom, pos) after norm -m -any
        if (
            args.use_iupac
            and len(cands) == 2
            and all(c["is_snp"] and c["gt"] == "0/1" for c in cands)
            and (cands[0]["ref_ad"] / cands[0]["hq_dp"]) < args.min_iupac_freq
        ):
            cands_sorted = sorted(cands, key=lambda x: (-x["vaf"], -x["qual"]))
            p = list(cands_sorted[0]["parts"])
            p[4] = f"{cands_sorted[0]['alt']},{cands_sorted[1]['alt']}"
            p = set_sample_gt(p, "1/2")
            if len(p) >= 10 and "AD" in p[8].split(":"):
                fmt_keys = p[8].split(":")
                smp_vals = p[9].split(":")
                ad_idx = fmt_keys.index("AD")
                smp_vals[ad_idx] = f"{cands_sorted[0]['ref_ad']},{cands_sorted[0]['alt_ad']},{cands_sorted[1]['alt_ad']}"
                p[9] = ":".join(smp_vals)
            p[7] = append_info_tags(p[7], cands_sorted[0]["vaf"] + cands_sorted[1]["vaf"], True)
            consensus_entries.append((chrom, pos, p))
        else:
            best = max(cands, key=lambda x: (x["vaf"], x["qual"]))
            p = list(best["parts"])
            p[7] = append_info_tags(p[7], best["vaf"], True)
            consensus_entries.append((chrom, pos, p))

    # 5. Compute unresolved / split-allele ambiguity mask (0-based half-open BED intervals)
    #    Prevents silent reference bias when REF_freq < min_consensus_freq and no ALT allele reaches
    #    consensus threshold (kept separate from low_coverage_mask.bed so high-depth ambiguous sites
    #    are never reported as low-coverage dropouts).
    raw_ambig_spans = defaultdict(list)
    promoted_keys = set(consensus_candidates.keys())

    # 5a. Per-base WT check across AMBIGUOUS_OVERLAPPING_DEL regions (only mask bases where WT < min_consensus_freq)
    for reg in summary.get("ambiguous_indel_regions", []) or []:
        r_chrom = reg.get("reference")
        r_start = int(reg.get("start", 0))
        r_end = int(reg.get("end", 0))
        competing = reg.get("competing_deletions", []) or []
        if not r_chrom or r_start <= 0 or r_end < r_start or not competing:
            continue
        for p1 in range(r_start, r_end + 1):
            del_af_p = sum(
                float(c.get("af", 0.0))
                for c in competing
                if int(c.get("del_start", 0)) <= p1 <= int(c.get("del_end", 0))
            )
            wt_af_p = max(0.0, 1.0 - del_af_p)
            if wt_af_p < args.min_consensus_freq:
                raw_ambig_spans[r_chrom].append((p1 - 1, p1))

    # 5b. Unresolved non-DI, non-oversized sites where no allele entered consensus AND REF < min_consensus_freq
    unresolved_by_pos = defaultdict(list)
    for r in all_records:
        if r["is_di"] or r.get("is_oversized") or r.get("is_ambig_del"):
            continue
        if (r["chrom"], r["pos"]) in promoted_keys:
            continue
        if _is_interior_to_spans(r, promoted_all_del_spans):
            continue
        unresolved_by_pos[(r["chrom"], r["pos"])].append(r)

    for (chrom, pos), recs in unresolved_by_pos.items():
        # Check whether reference allele still holds >= min_consensus_freq
        valid_ref_freqs = [r["ref_ad"] / r["hq_dp"] for r in recs if r["hq_dp"] > 0]
        if not valid_ref_freqs:
            continue
        ref_freq = min(valid_ref_freqs)
        has_ambig_ins = any(r.get("is_ambig_ins") for r in recs)
        if ref_freq < args.min_consensus_freq or (has_ambig_ins and sum(r["vaf"] for r in recs) > (1.0 - args.min_consensus_freq)):
            for r in recs:
                if r["del_len"] > 0:
                    s0 = r["pos"] + len(r["alt"]) - 1
                    e0 = r["pos"] + len(r["ref"]) - 1
                else:
                    s0 = r["pos"] - 1
                    e0 = r["pos"] + len(r["ref"]) - 1
                if e0 > s0:
                    raw_ambig_spans[chrom].append((s0, e0))

    # Merge overlapping/adjacent ambiguity spans per contig
    merged_ambig_bed = []
    ambig_intervals_json = []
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
        for s0, e0 in acc:
            merged_ambig_bed.append(f"{chrom}\t{s0}\t{e0}\n")
            ambig_intervals_json.append({"reference": chrom, "start": s0 + 1, "end": e0})

    if ambiguity_mask_out:
        with open(ambiguity_mask_out, "w") as f:
            f.writelines(merged_ambig_bed)

    summary["ambiguous_mask_intervals"] = ambig_intervals_json

    # 6. Coordinate-sort both VCFs so bgzip + tabix always succeeds cleanly
    def _sort_key_rep(item):
        chrom, pos, del_len, _parts = item
        return (contig_order.get(chrom, 999999), chrom, pos, del_len)

    def _sort_key_cons(item):
        chrom, pos, _parts = item
        return (contig_order.get(chrom, 999999), chrom, pos)

    reported_lines = ["\t".join(x[3]) for x in sorted(reported_entries, key=_sort_key_rep)]
    consensus_lines = ["\t".join(x[2]) for x in sorted(consensus_entries, key=_sort_key_cons)]

    header_block = meta_lines + [chrom_header]
    with open(args.reported_out, "w") as f:
        f.write("\n".join(header_block + reported_lines) + "\n")
    with open(args.consensus_out, "w") as f:
        f.write("\n".join(header_block + consensus_lines) + "\n")

    if large_json_out:
        # Keep only consensus_large_indels that actually survived into consensus_vcf
        # (e.g., drops any insertion/deletion flagged INTERIOR_TO_CONSENSUS_DEL)
        surviving_cons = set()
        for chrom, pos, p_parts in consensus_entries:
            ref_a, alt_a = p_parts[3], p_parts[4].split(",")[0]
            if len(ref_a) > len(alt_a):
                surviving_cons.add((chrom, pos, "DEL", len(ref_a) - len(alt_a)))
            elif len(alt_a) > len(ref_a):
                surviving_cons.add((chrom, pos, "INS", len(alt_a) - len(ref_a)))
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
    prepare_vcfs(args)


if __name__ == "__main__":
    main()
