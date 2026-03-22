#!/usr/bin/env python3
"""
Analyze trinucleotide context around C>T (and G>A) mutations from CBE editing.

For each C>T SNV, extracts the 5' and 3' flanking base from the reference genome
to determine the trinucleotide context (e.g., ACG>ATG, TCT>TTT).

For G>A SNVs (reverse strand), reverse-complements to report on the C>T strand.

Outputs:
  1. Trinucleotide context counts TSV
  2. Summary to stderr

Usage:
    python scripts/trinucleotide_context.py \
        --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
        --fasta /path/to/GRCh38.fa \
        --pair O2-ko_vs_wt \
        --out analysis/tables/O2-ko_vs_wt.trinuc_context.tsv
"""

import argparse
import csv
import sys
from pathlib import Path
from collections import Counter


COMPLEMENT = str.maketrans("ACGTacgt", "TGCAtgca")


def reverse_complement(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta_index(fasta_path):
    """Read .fai index to enable random access."""
    fai_path = fasta_path + ".fai"
    if not Path(fai_path).exists():
        print(f"ERROR: FASTA index not found: {fai_path}", file=sys.stderr)
        print("       Run: samtools faidx <fasta>", file=sys.stderr)
        sys.exit(1)

    index = {}
    with open(fai_path) as f:
        for line in f:
            parts = line.strip().split("\t")
            name = parts[0]
            length = int(parts[1])
            offset = int(parts[2])
            line_bases = int(parts[3])
            line_width = int(parts[4])
            index[name] = (length, offset, line_bases, line_width)
    return index


def fetch_base(fasta_fh, index, chrom, pos_0based):
    """Fetch a single base from an indexed FASTA (0-based position)."""
    if chrom not in index:
        return "N"
    length, offset, line_bases, line_width = index[chrom]
    if pos_0based < 0 or pos_0based >= length:
        return "N"

    # Calculate byte offset
    line_number = pos_0based // line_bases
    line_offset = pos_0based % line_bases
    byte_offset = offset + line_number * line_width + line_offset

    fasta_fh.seek(byte_offset)
    base = fasta_fh.read(1).decode("ascii")
    return base.upper()


def main():
    ap = argparse.ArgumentParser(
        description="Trinucleotide context analysis for CBE C>T mutations."
    )
    ap.add_argument("--classified", required=True,
                    help="Classified variants TSV")
    ap.add_argument("--fasta", required=True,
                    help="Reference genome FASTA (must have .fai index)")
    ap.add_argument("--pair", required=True, help="Pair identifier")
    ap.add_argument("--out", required=True, help="Output trinuc context TSV")
    args = ap.parse_args()

    # Read FASTA index
    index = read_fasta_index(args.fasta)

    # Read classified variants
    with open(args.classified) as f:
        reader = csv.DictReader(f, delimiter="\t")
        variants = list(reader)

    # Filter to CBE-like SNVs only (C>T and G>A)
    cbe_snvs = [v for v in variants if v["substitution"] in ("C>T", "G>A")]
    print(f"  CBE-like SNVs: {len(cbe_snvs)}", file=sys.stderr)

    # Detect chromosome naming convention in FASTA index
    fasta_chroms = set(index.keys())
    sample_chr = cbe_snvs[0]["chr"] if cbe_snvs else "chr1"
    strip_chr = sample_chr.startswith("chr") and sample_chr not in fasta_chroms
    if strip_chr:
        print("  Note: stripping 'chr' prefix for FASTA lookup", file=sys.stderr)

    # Extract trinucleotide context
    trinuc_counts = Counter()
    pentanuc_counts = Counter()
    variant_contexts = []

    with open(args.fasta, "rb") as fasta_fh:
        for v in cbe_snvs:
            chrom = v["chr"]
            fasta_chrom = chrom.replace("chr", "") if strip_chr else chrom
            pos = int(v["pos"])  # 1-based
            ref = v["ref"]
            alt = v["alt"]
            sub = v["substitution"]

            # Get flanking bases (1bp each side)
            pos_0 = pos - 1  # convert to 0-based
            base_5p = fetch_base(fasta_fh, index, fasta_chrom, pos_0 - 1)
            base_ref = fetch_base(fasta_fh, index, fasta_chrom, pos_0)
            base_3p = fetch_base(fasta_fh, index, fasta_chrom, pos_0 + 1)

            trinuc_ref = base_5p + base_ref + base_3p

            # For pentanucleotide context
            base_5p2 = fetch_base(fasta_fh, index, fasta_chrom, pos_0 - 2)
            base_3p2 = fetch_base(fasta_fh, index, fasta_chrom, pos_0 + 2)
            pentanuc_ref = base_5p2 + trinuc_ref + base_3p2

            # Normalize to C>T strand
            if sub == "G>A":
                trinuc_ref = reverse_complement(trinuc_ref)
                pentanuc_ref = reverse_complement(pentanuc_ref)

            # The mutated trinuc
            trinuc_mut = trinuc_ref[0] + "T" + trinuc_ref[2]

            trinuc_counts[trinuc_ref] += 1
            pentanuc_counts[pentanuc_ref] += 1

            variant_contexts.append({
                "chr": chrom,
                "pos": str(pos),
                "ref": ref,
                "alt": alt,
                "variant_key": v["variant_key"],
                "tier": v["tier"],
                "trinuc_ref": trinuc_ref,
                "trinuc_mut": trinuc_mut,
                "pentanuc_ref": pentanuc_ref,
            })

    # Write output
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    # Write per-variant context (useful for downstream plotting)
    out_cols = ["chr", "pos", "ref", "alt", "variant_key", "tier",
                "trinuc_ref", "trinuc_mut", "pentanuc_ref"]
    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(variant_contexts)

    # Write trinucleotide summary
    summary_path = str(args.out).replace(".tsv", "_summary.tsv")
    # All possible NCC trinucs (C is the edited base, always in middle)
    bases = "ACGT"
    all_trinucs = sorted([b5 + "C" + b3 for b5 in bases for b3 in bases])

    with open(summary_path, "w") as f:
        f.write("pair\ttrinuc_ref\tcount\tfraction\n")
        total = sum(trinuc_counts.values())
        for tri in all_trinucs:
            c = trinuc_counts.get(tri, 0)
            frac = c / total if total > 0 else 0
            f.write(f"{args.pair}\t{tri}\t{c}\t{frac:.6f}\n")

    # Print summary
    print(f"\n=== Trinucleotide Context: {args.pair} ===", file=sys.stderr)
    print(f"  Total CBE-like SNVs analyzed: {len(cbe_snvs)}", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  Top 10 trinucleotide contexts (5'-N[C>T]N-3'):", file=sys.stderr)
    for tri, count in trinuc_counts.most_common(10):
        pct = 100 * count / len(cbe_snvs) if cbe_snvs else 0
        mut = tri[0] + "T" + tri[2]
        print(f"    {tri}>{mut}: {count:>5} ({pct:5.1f}%)", file=sys.stderr)
    print(f"", file=sys.stderr)

    # Check for TCW motif (APOBEC signature)
    tcw_count = sum(c for tri, c in trinuc_counts.items()
                    if tri[0] == "T" and tri[2] in ("A", "T"))
    tcw_pct = 100 * tcw_count / len(cbe_snvs) if cbe_snvs else 0
    print(f"  TCW motif (APOBEC): {tcw_count} ({tcw_pct:.1f}%)", file=sys.stderr)

    # Check for CCN motif (CBE-specific)
    ccn_count = sum(c for tri, c in trinuc_counts.items() if tri[0] == "C")
    ccn_pct = 100 * ccn_count / len(cbe_snvs) if cbe_snvs else 0
    print(f"  5'-CC motif (CBE):  {ccn_count} ({ccn_pct:.1f}%)", file=sys.stderr)

    print(f"", file=sys.stderr)
    print(f"  Output:  {args.out}", file=sys.stderr)
    print(f"  Summary: {summary_path}", file=sys.stderr)


if __name__ == "__main__":
    main()
