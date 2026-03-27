#!/usr/bin/env python3
"""
Compare variant classification results between 3MM and 4MM Cas-OFFinder
predictions to assess sensitivity of the mismatch cutoff.

Usage:
    python scripts/compare_sensitivity.py \
        --classified-3mm analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
                         analysis/circos/O2T2-dko_vs_wt.classified_variants.tsv \
        --classified-4mm analysis/sensitivity/O2-ko_vs_wt.classified_4mm.tsv \
                         analysis/sensitivity/O2T2-dko_vs_wt.classified_4mm.tsv \
        --predicted-3mm analysis/circos/predict_off_3mm_unmerged.bed \
        --predicted-4mm analysis/sensitivity/predict_off_4mm_unmerged.bed \
        --out analysis/sensitivity/sensitivity_comparison.tsv
"""

import argparse
import csv
import sys
from pathlib import Path
from collections import Counter


def count_bed_lines(path):
    """Count non-empty, non-comment lines in a BED file."""
    n = 0
    with open(path) as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                n += 1
    return n


def load_classified(path):
    """Load classified variants TSV, return list of dicts."""
    rows = []
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def tier_counts(rows):
    """Count variants by tier."""
    counts = Counter()
    for r in rows:
        counts[r.get("tier", ".")] += 1
    return counts


def main():
    ap = argparse.ArgumentParser(description="Compare 3MM vs 4MM sensitivity")
    ap.add_argument("--classified-3mm", nargs="+", required=True)
    ap.add_argument("--classified-4mm", nargs="+", required=True)
    ap.add_argument("--predicted-3mm", required=True)
    ap.add_argument("--predicted-4mm", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # Count predicted sites
    n_pred_3mm = count_bed_lines(args.predicted_3mm)
    n_pred_4mm = count_bed_lines(args.predicted_4mm)

    print(f"  Predicted sites: 3MM={n_pred_3mm}, 4MM={n_pred_4mm} "
          f"(+{n_pred_4mm - n_pred_3mm})", file=sys.stderr)

    # Compare tier counts for each pair
    results = []
    for f3, f4 in zip(args.classified_3mm, args.classified_4mm):
        clone_3mm = Path(f3).stem.replace(".classified_variants", "")
        clone_4mm = Path(f4).stem.replace(".classified_4mm", "")
        clone = clone_3mm  # should be the same

        rows_3mm = load_classified(f3)
        rows_4mm = load_classified(f4)

        tc_3mm = tier_counts(rows_3mm)
        tc_4mm = tier_counts(rows_4mm)

        print(f"\n  {clone}:", file=sys.stderr)
        for tier in ["1", "2", "3", "4"]:
            c3 = tc_3mm.get(tier, 0)
            c4 = tc_4mm.get(tier, 0)
            delta = c4 - c3
            print(f"    Tier {tier}: 3MM={c3}, 4MM={c4} (delta={delta:+d})", file=sys.stderr)

        # Find new Tier 1/2 variants at 4MM
        keys_t12_3mm = {r["variant_key"] for r in rows_3mm if r.get("tier") in ("1", "2")}
        keys_t12_4mm = {r["variant_key"] for r in rows_4mm if r.get("tier") in ("1", "2")}
        new_t12 = keys_t12_4mm - keys_t12_3mm

        if new_t12:
            print(f"    ⚠ New Tier 1/2 variants at 4MM: {len(new_t12)}", file=sys.stderr)
            for key in sorted(new_t12):
                row = next(r for r in rows_4mm if r["variant_key"] == key)
                print(f"      {key} tier={row['tier']} guide={row.get('predicted_guide','.')} "
                      f"mm={row.get('predicted_mismatches','.')}", file=sys.stderr)
        else:
            print(f"    ✓ No new Tier 1/2 variants at 4MM", file=sys.stderr)

        results.append({
            "clone": clone,
            "predicted_sites_3mm": n_pred_3mm,
            "predicted_sites_4mm": n_pred_4mm,
            "tier1_3mm": tc_3mm.get("1", 0),
            "tier1_4mm": tc_4mm.get("1", 0),
            "tier2_3mm": tc_3mm.get("2", 0),
            "tier2_4mm": tc_4mm.get("2", 0),
            "tier3_3mm": tc_3mm.get("3", 0),
            "tier3_4mm": tc_4mm.get("3", 0),
            "tier4_3mm": tc_3mm.get("4", 0),
            "tier4_4mm": tc_4mm.get("4", 0),
            "new_tier1_count": sum(1 for k in new_t12
                                  if next(r for r in rows_4mm if r["variant_key"] == k).get("tier") == "1"),
            "new_tier2_count": sum(1 for k in new_t12
                                  if next(r for r in rows_4mm if r["variant_key"] == k).get("tier") == "2"),
            "new_tier12_keys": ";".join(sorted(new_t12)) if new_t12 else "none",
        })

    # Write output
    outpath = Path(args.out)
    outpath.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["clone", "predicted_sites_3mm", "predicted_sites_4mm",
                  "tier1_3mm", "tier1_4mm", "tier2_3mm", "tier2_4mm",
                  "tier3_3mm", "tier3_4mm", "tier4_3mm", "tier4_4mm",
                  "new_tier1_count", "new_tier2_count", "new_tier12_keys"]

    with open(outpath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in results:
            writer.writerow(row)

    print(f"\n  Comparison written to: {outpath}", file=sys.stderr)


if __name__ == "__main__":
    main()
