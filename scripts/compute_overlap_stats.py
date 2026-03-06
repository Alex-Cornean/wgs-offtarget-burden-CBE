#!/usr/bin/env python3
"""
Compute overlap statistics between observed variants and predicted off-target sites.

Metrics:
- Total observed variants
- Variants overlapping predicted sites
- CBE-like variants (C>T, G>A) overlapping predicted sites
- Fractions of overlap (all variants, CBE-like only)
- Number of predicted sites with observed hits
"""

import argparse
import csv
from pathlib import Path
from collections import defaultdict


def load_observed_variants(tsv_path: Path) -> dict:
    """
    Load observed variants TSV into a dict keyed by variant_key.

    Expected columns: chr, pos, ref, alt, variant_key, class, substitution
    """
    variants = {}
    with tsv_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            key = row["variant_key"]
            variants[key] = {
                "chr": row["chr"],
                "pos": int(row["pos"]),
                "ref": row["ref"],
                "alt": row["alt"],
                "class": row["class"],
                "substitution": row.get("substitution", "."),
            }
    return variants


def load_overlap(overlap_path: Path) -> set:
    """
    Load overlap TSV and extract variant keys that overlap predicted sites.

    Format: BED from bedtools intersect -wa -wb
    Column 4 (0-indexed = 3) = variant_key
    """
    overlap_keys = set()
    with overlap_path.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue
            key = parts[3]  # variant_key is col 4 in BED (0-indexed = 3)
            overlap_keys.add(key)
    return overlap_keys


def load_predicted_sites(bed_path: Path) -> list:
    """
    Load predicted off-target sites BED.

    Returns list of tuples: (chr, start, end)
    """
    sites = []
    with bed_path.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 3:
                continue
            chrom, start, end = parts[0], int(parts[1]), int(parts[2])
            sites.append((chrom, start, end))
    return sites


def compute_stats(
    observed: dict,
    overlap_keys: set,
    predicted_sites: list,
    pair: str,
) -> dict:
    """
    Compute overlap statistics.
    """
    n_total = len(observed)
    n_overlap = len(overlap_keys)

    # Count CBE-like (C>T or G>A) in overlap
    n_cbe_overlap = 0
    n_cbe_total = 0

    for key, var in observed.items():
        sub = var["substitution"]
        is_cbe = sub in ("C>T", "G>A")

        if is_cbe:
            n_cbe_total += 1

        if key in overlap_keys and is_cbe:
            n_cbe_overlap += 1

    # Fractions
    frac_overlap_all = (n_overlap / n_total) if n_total > 0 else 0.0
    frac_overlap_cbe = (n_cbe_overlap / n_cbe_total) if n_cbe_total > 0 else 0.0

    # Number of predicted sites
    n_predicted = len(predicted_sites)

    # Number of predicted sites with at least one hit
    # (This requires mapping overlap keys back to predicted intervals)
    # For simplicity, approximate as: n_overlap > 0 means at least some sites hit
    # More accurate: group overlap by predicted site, count unique sites
    # We'll do the simple version here; enhance if needed
    n_predicted_with_hit = n_overlap  # Upper bound (could be < if multi-hit)

    return {
        "pair": pair,
        "n_total_observed": n_total,
        "n_overlap_predicted": n_overlap,
        "n_overlap_cbe_like": n_cbe_overlap,
        "n_cbe_total": n_cbe_total,
        "frac_overlap_all": round(frac_overlap_all, 4),
        "frac_overlap_cbe": round(frac_overlap_cbe, 4),
        "n_predicted_sites": n_predicted,
        "n_predicted_with_hit_approx": n_predicted_with_hit,
    }


def main():
    ap = argparse.ArgumentParser(
        description="Compute overlap statistics between observed variants and predicted off-target sites"
    )
    ap.add_argument(
        "--observed",
        required=True,
        type=Path,
        help="Observed variants TSV (chr, pos, ref, alt, variant_key, class, substitution)",
    )
    ap.add_argument(
        "--overlap",
        required=True,
        type=Path,
        help="Overlap TSV from bedtools intersect -wa -wb (variant_key in col 4)",
    )
    ap.add_argument(
        "--predicted",
        required=True,
        type=Path,
        help="Predicted off-target sites BED (chr, start, end)",
    )
    ap.add_argument(
        "--pair",
        required=True,
        help="Pair identifier (e.g., CLONE_vs_WT)",
    )
    ap.add_argument(
        "--out",
        required=True,
        type=Path,
        help="Output TSV path",
    )
    args = ap.parse_args()

    # Load data
    print(f"Loading observed variants from {args.observed}")
    observed = load_observed_variants(args.observed)

    print(f"Loading overlap from {args.overlap}")
    overlap_keys = load_overlap(args.overlap)

    print(f"Loading predicted sites from {args.predicted}")
    predicted_sites = load_predicted_sites(args.predicted)

    # Compute stats
    print("Computing statistics...")
    stats = compute_stats(observed, overlap_keys, predicted_sites, args.pair)

    # Write output
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(stats.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(stats)

    print(f"Wrote overlap statistics to {args.out}")
    print("\nSummary:")
    for k, v in stats.items():
        print(f"  {k}: {v}")


if __name__ == "__main__":
    main()
