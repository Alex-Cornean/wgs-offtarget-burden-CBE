#!/usr/bin/env python3
"""
Orthogonal prediction-free check: test whether HIGH-impact somatic variants
show partial homology to guide RNA sequences, independent of Cas-OFFinder
predictions.

For each HIGH-impact variant, extracts ±25bp flanking sequence from GRCh38
and slides a 20-mer window to find the best match against each guide sequence.

Usage:
    python scripts/check_guide_homology.py \
        --coding-variants analysis/tables/O2-ko_vs_wt.coding_variants.tsv \
                          analysis/tables/O2T2-dko_vs_wt.coding_variants.tsv \
        --guides g1:CATAGTCCCAGGCCACCTTC g3:AACCCTGCAAGATAGACGGG \
        --reference /path/to/Homo_sapiens.GRCh38.dna.primary_assembly.fa \
        --out analysis/sensitivity/guide_homology_check.tsv
"""

import argparse
import csv
import subprocess
import sys
from pathlib import Path


def revcomp(seq):
    """Reverse complement a DNA sequence."""
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    return seq.translate(comp)[::-1]


def count_mismatches(s1, s2):
    """Count mismatches between two equal-length sequences (case-insensitive)."""
    return sum(a.upper() != b.upper() for a, b in zip(s1, s2))


def fetch_sequence(reference, chrom, start, end):
    """Fetch sequence from reference using samtools faidx.

    Coordinates are 1-based, inclusive (samtools convention).
    Handles chr-prefix stripping for Ensembl references.
    """
    # Try with chr prefix first, then without
    for c in [chrom, chrom.replace("chr", "")]:
        region = f"{c}:{start}-{end}"
        result = subprocess.run(
            ["samtools", "faidx", reference, region],
            capture_output=True, text=True
        )
        if result.returncode == 0 and result.stdout.strip():
            lines = result.stdout.strip().split("\n")
            # Skip header line (>chr:start-end)
            seq = "".join(lines[1:]).upper()
            if seq:
                return seq
    return None


def find_best_guide_match(flanking_seq, guide_seq):
    """Slide a window across flanking sequence to find best match to guide.

    Returns (min_mismatches, best_alignment_position, best_window_seq).
    Checks both forward and reverse complement of the guide.
    """
    guide_len = len(guide_seq)
    if len(flanking_seq) < guide_len:
        return (guide_len, -1, "")

    best_mm = guide_len
    best_pos = -1
    best_window = ""
    best_strand = "+"

    for strand_label, gseq in [("+", guide_seq), ("-", revcomp(guide_seq))]:
        for i in range(len(flanking_seq) - guide_len + 1):
            window = flanking_seq[i:i + guide_len]
            mm = count_mismatches(window, gseq)
            if mm < best_mm:
                best_mm = mm
                best_pos = i
                best_window = window
                best_strand = strand_label

    return (best_mm, best_pos, best_window, best_strand)


def main():
    ap = argparse.ArgumentParser(description="Check HIGH-impact variants for guide sequence homology")
    ap.add_argument("--coding-variants", nargs="+", required=True,
                    help="One or more coding_variants.tsv files")
    ap.add_argument("--guides", nargs="+", required=True,
                    help="Guide sequences as name:sequence pairs (e.g., g1:CATAGTCCCAGGCCACCTTC)")
    ap.add_argument("--reference", required=True,
                    help="Path to GRCh38 reference FASTA (with .fai index)")
    ap.add_argument("--flank", type=int, default=25,
                    help="Flanking bases to extract on each side (default: 25)")
    ap.add_argument("--max-mm-report", type=int, default=20,
                    help="Report all variants (max mismatches to show, default: 20)")
    ap.add_argument("--out", required=True,
                    help="Output TSV path")
    args = ap.parse_args()

    # Parse guides
    guides = {}
    for g in args.guides:
        name, seq = g.split(":", 1)
        guides[name] = seq.upper()
        print(f"  Guide {name}: {seq} ({len(seq)}bp)", file=sys.stderr)

    # Read all HIGH-impact variants
    variants = []
    for fpath in args.coding_variants:
        clone = Path(fpath).stem.replace(".coding_variants", "")
        with open(fpath) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                if row.get("IMPACT") == "HIGH":
                    variants.append({
                        "clone": clone,
                        "chr": row["CHROM"],
                        "pos": int(row["POS"]),
                        "ref": row["REF"],
                        "alt": row["ALT"],
                        "gene": row.get("SYMBOL", "."),
                        "consequence": row.get("Consequence", "."),
                        "impact": row.get("IMPACT", "."),
                        "clinvar": row.get("ClinVar_CLNSIG", "."),
                    })

    print(f"\n  Total HIGH-impact variants to check: {len(variants)}", file=sys.stderr)

    # Check each variant
    results = []
    for v in variants:
        pos = v["pos"]
        start = max(1, pos - args.flank)
        end = pos + args.flank

        flanking = fetch_sequence(args.reference, v["chr"], start, end)
        if flanking is None:
            print(f"  WARNING: Could not fetch {v['chr']}:{start}-{end}", file=sys.stderr)
            results.append({**v, "closest_guide": ".", "min_mismatches": ".",
                           "match_strand": ".", "flanking_match": ".", "flanking_seq": "."})
            continue

        # Find best match across all guides
        best_guide = "."
        best_mm = len(list(guides.values())[0])
        best_window = ""
        best_strand = "."

        for gname, gseq in guides.items():
            mm, pos_in_flank, window, strand = find_best_guide_match(flanking, gseq)
            if mm < best_mm:
                best_mm = mm
                best_guide = gname
                best_window = window
                best_strand = strand

        results.append({
            **v,
            "closest_guide": best_guide,
            "min_mismatches": best_mm,
            "match_strand": best_strand,
            "flanking_match": best_window,
            "flanking_seq": flanking,
        })

    # Sort by min_mismatches
    results.sort(key=lambda x: (x["min_mismatches"] if isinstance(x["min_mismatches"], int) else 999))

    # Write output
    outpath = Path(args.out)
    outpath.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["clone", "chr", "pos", "ref", "alt", "gene", "consequence",
                  "impact", "clinvar", "closest_guide", "min_mismatches",
                  "match_strand", "flanking_match"]
    with open(outpath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        for r in results:
            writer.writerow(r)

    # Summary
    print(f"\n  Results written to: {outpath}", file=sys.stderr)
    n_close = sum(1 for r in results if isinstance(r["min_mismatches"], int) and r["min_mismatches"] <= 5)
    print(f"  Variants with ≤5 mismatches to a guide: {n_close}", file=sys.stderr)
    if n_close > 0:
        print("  ⚠ These may represent off-target sites missed by Cas-OFFinder!", file=sys.stderr)
    else:
        print("  ✓ No HIGH-impact variants show guide homology (all >5 mismatches)", file=sys.stderr)

    # Print top 5 closest matches
    print("\n  Top 5 closest matches:", file=sys.stderr)
    for r in results[:5]:
        print(f"    {r['chr']}:{r['pos']} {r['gene']} {r['consequence']} "
              f"→ {r['closest_guide']} {r['min_mismatches']}MM ({r['match_strand']})", file=sys.stderr)


if __name__ == "__main__":
    main()
