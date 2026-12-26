#!/usr/bin/env python3
"""
Post-processes raw `bcftools consensus` FASTA output for public-health & submission readiness:
  1. Omits 0-coverage / 100%-N "ghost" contigs (e.g. unmapped subtypes in multi-reference
     panels like RSV-A/RSV-B, or empty 0-read NTCs).
  2. Optionally strips leading and trailing terminal 'N' runs (--trim-terminal-ns) while
     preserving all internal 'N' masks so sequences are directly accepted by GenBank/GISAID.
  3. Formats headers cleanly:
       - Single-reference runs (total_refs == 1): `>{sample_id} reference={ref_id}`
         (first FASTA token equals sample_id for metadata/Nextstrain/IQ-TREE joins).
       - Multi-reference panels (total_refs > 1): `>{sample_id}_{ref_id} reference={ref_id}`
         (explicit `reference=` token guarantees collision-proof round-tripping).
  4. Always writes the output file (0-byte file if zero contigs have called bases) to preserve
     Nextflow `output: path` cardinality and `-resume` determinism.
"""

import argparse


def parse_args():
    parser = argparse.ArgumentParser(description="Clean consensus FASTA: omit 100%-N ghost contigs and optionally trim terminal Ns.")
    parser.add_argument("--input", required=True, help="Raw consensus FASTA from bcftools consensus")
    parser.add_argument("--output", required=True, help="Cleaned consensus FASTA output path")
    parser.add_argument("--sample-id", required=True, help="Sample identifier")
    parser.add_argument("--trim-terminal-ns", action="store_true", help="Strip leading and trailing terminal N runs")
    parser.add_argument("--total-refs", type=int, default=0, help="Total contigs in the reference FASTA (0 = infer from input)")
    parser.add_argument("--line-width", type=int, default=60, help="FASTA line wrap width (default 60)")
    return parser.parse_args()


def clean_consensus_fasta(input_path, output_path, sample_id, trim_terminal_ns=True, total_refs=0, line_width=60):
    records = []
    cur_ref = None
    chunks = []
    with open(input_path, "r") as f:
        for raw_line in f:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_ref is not None:
                    records.append((cur_ref, "".join(chunks).upper()))
                tokens = line[1:].split()
                cur_ref = tokens[0] if tokens else ""
                chunks = []
            else:
                chunks.append(line)
        if cur_ref is not None:
            records.append((cur_ref, "".join(chunks).upper()))

    n_refs = total_refs if total_refs > 0 else len(records)
    out_lines = []
    emitted_refs = []

    for ref_id, seq in records:
        # Omit 0-coverage / 100%-N ghost contigs
        if not seq or all(ch == "N" for ch in seq):
            continue
        cleaned = seq.strip("N") if trim_terminal_ns else seq
        if not cleaned or all(ch == "N" for ch in cleaned):
            continue

        if n_refs == 1:
            header = f">{sample_id} reference={ref_id}"
        else:
            header = f">{sample_id}_{ref_id} reference={ref_id}"

        out_lines.append(header + "\n")
        for i in range(0, len(cleaned), line_width):
            out_lines.append(cleaned[i : i + line_width] + "\n")
        emitted_refs.append(ref_id)

    # Always write output file (0-byte if zero contigs had called bases) for Nextflow cardinality safety
    with open(output_path, "w") as f:
        f.writelines(out_lines)

    return emitted_refs


def main():
    args = parse_args()
    clean_consensus_fasta(
        input_path=args.input,
        output_path=args.output,
        sample_id=args.sample_id,
        trim_terminal_ns=args.trim_terminal_ns,
        total_refs=args.total_refs,
        line_width=args.line_width,
    )


if __name__ == "__main__":
    main()
