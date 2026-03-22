#!/usr/bin/env python3
"""
Classify observed somatic variants into tiers based on CBE off-target likelihood.

Tier 1: C>T/G>A at a predicted off-target site, edited C within the CBE editing
        window (positions 3-10 from PAM-distal end for evoBE4max).
Tier 2: C>T/G>A at a predicted off-target site, but outside the editing window
        (or indel at predicted site).
Tier 3: C>T/G>A not at any predicted off-target site (background somatic).
Tier 4: Non-CBE substitution (not C>T/G>A) — background somatic.

Usage:
    python scripts/classify_variants.py \
        --obs-variants analysis/circos/O2-ko_vs_wt.obs_variants.tsv \
        --predicted-unmerged analysis/circos/predict_off_3mm_unmerged.bed \
        --editing-window 3,10 \
        --pair O2-ko_vs_wt \
        --out analysis/circos/O2-ko_vs_wt.classified_variants.tsv
"""

import argparse
import csv
import sys
from pathlib import Path


def read_predicted_sites(path):
    """Read unmerged predicted off-target BED with guide, mismatch, strand info.

    Format: chr, start, end, guide, mismatches, strand
    Returns list of dicts.
    """
    sites = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            sites.append({
                "chr": parts[0],
                "start": int(parts[1]),
                "end": int(parts[2]),
                "guide": parts[3] if len(parts) > 3 else ".",
                "mismatches": int(parts[4]) if len(parts) > 4 else 0,
                "strand": parts[5] if len(parts) > 5 else ".",
            })
    return sites


def variant_in_editing_window(var_pos, site, window_start, window_end):
    """Check if the variant position falls within the CBE editing window.

    The editing window is defined as positions window_start to window_end
    (1-based) from the PAM-distal end of the protospacer.

    For a + strand site: PAM is at the 3' end, so position 1 is at site.start.
    For a - strand site: PAM is at the 5' end, so position 1 is at site.end.

    Args:
        var_pos: 1-based variant position in the genome
        site: predicted site dict with start (0-based), end, strand
        window_start: start of editing window (e.g., 3)
        window_end: end of editing window (e.g., 10)

    Returns:
        (bool, int or None): (in_window, position_in_protospacer)
    """
    if site["strand"] == "+":
        # Position 1 is at site.start (0-based), so 1-based position in
        # protospacer = var_pos - site.start
        pos_in_proto = var_pos - site["start"]
    elif site["strand"] == "-":
        # Position 1 is at site.end (the PAM-distal end on - strand)
        # so 1-based position = site.end - var_pos + 1
        pos_in_proto = site["end"] - var_pos + 1
    else:
        # Unknown strand — can't determine window, assume could be in window
        site_len = site["end"] - site["start"]
        pos_from_start = var_pos - site["start"]
        pos_from_end = site["end"] - var_pos + 1
        # Check both orientations
        if window_start <= pos_from_start <= window_end:
            return True, pos_from_start
        if window_start <= pos_from_end <= window_end:
            return True, pos_from_end
        return False, None

    if pos_in_proto < 1 or pos_in_proto > (site["end"] - site["start"]):
        return False, pos_in_proto

    in_window = window_start <= pos_in_proto <= window_end
    return in_window, pos_in_proto


def find_overlapping_sites(var_chr, var_pos, predicted_sites):
    """Find all predicted sites overlapping a variant position.

    Args:
        var_chr: chromosome
        var_pos: 1-based position
        predicted_sites: list of site dicts

    Returns:
        list of matching site dicts
    """
    matches = []
    var_pos_0 = var_pos - 1  # convert to 0-based for BED comparison
    for site in predicted_sites:
        if site["chr"] == var_chr and site["start"] <= var_pos_0 < site["end"]:
            matches.append(site)
    return matches


def main():
    ap = argparse.ArgumentParser(
        description="Classify observed variants into CBE off-target tiers."
    )
    ap.add_argument("--obs-variants", required=True,
                    help="Observed variants TSV (Kim-filtered)")
    ap.add_argument("--predicted-unmerged", required=True,
                    help="Unmerged predicted off-target BED (with guide, mm, strand)")
    ap.add_argument("--editing-window", default="3,10",
                    help="CBE editing window as START,END (1-based from PAM-distal). "
                         "Default: 3,10 for evoBE4max")
    ap.add_argument("--pair", required=True, help="Pair identifier")
    ap.add_argument("--out", required=True, help="Output classified variants TSV")
    args = ap.parse_args()

    win_start, win_end = [int(x) for x in args.editing_window.split(",")]

    # Read predicted sites
    predicted = read_predicted_sites(args.predicted_unmerged)
    print(f"  Predicted off-target sites: {len(predicted)}", file=sys.stderr)

    # Read observed variants
    with open(args.obs_variants) as f:
        reader = csv.DictReader(f, delimiter="\t")
        obs_rows = list(reader)
    print(f"  Observed variants: {len(obs_rows)}", file=sys.stderr)

    # Classify each variant
    out_cols = [
        "chr", "pos", "ref", "alt", "variant_key", "class", "substitution",
        "tier", "tier_label",
        "at_predicted_site", "predicted_guide", "predicted_mismatches",
        "predicted_strand", "pos_in_protospacer", "in_editing_window",
    ]

    classified = []
    tier_counts = {1: 0, 2: 0, 3: 0, 4: 0}

    for row in obs_rows:
        var_chr = row["chr"]
        var_pos = int(row["pos"])
        ref = row["ref"]
        alt = row["alt"]
        subst = row.get("substitution", ".")
        var_class = row.get("class", ".")

        is_cbe = subst in ("C>T", "G>A")

        # Find overlapping predicted sites
        matches = find_overlapping_sites(var_chr, var_pos, predicted)

        at_predicted = len(matches) > 0
        best_guide = "."
        best_mm = "."
        best_strand = "."
        best_pos_in_proto = "."
        best_in_window = False

        if at_predicted:
            # Check editing window for each matching site, pick best (lowest mm)
            matches_sorted = sorted(matches, key=lambda s: s["mismatches"])
            for site in matches_sorted:
                in_win, pos_proto = variant_in_editing_window(
                    var_pos, site, win_start, win_end
                )
                if in_win or best_guide == ".":
                    best_guide = site["guide"]
                    best_mm = str(site["mismatches"])
                    best_strand = site["strand"]
                    best_pos_in_proto = str(pos_proto) if pos_proto is not None else "."
                    best_in_window = in_win
                    if in_win:
                        break  # found a window match, no need to continue

        # Assign tier
        if at_predicted and is_cbe and best_in_window:
            tier = 1
            tier_label = "CBE_off_target_in_window"
        elif at_predicted and (is_cbe or var_class == "INDEL"):
            tier = 2
            tier_label = "at_predicted_site"
        elif is_cbe:
            tier = 3
            tier_label = "CBE_like_background"
        else:
            tier = 4
            tier_label = "non_CBE_background"

        tier_counts[tier] += 1

        out_row = {
            "chr": var_chr,
            "pos": str(var_pos),
            "ref": ref,
            "alt": alt,
            "variant_key": row.get("variant_key", "."),
            "class": var_class,
            "substitution": subst,
            "tier": str(tier),
            "tier_label": tier_label,
            "at_predicted_site": str(at_predicted),
            "predicted_guide": best_guide,
            "predicted_mismatches": best_mm,
            "predicted_strand": best_strand,
            "pos_in_protospacer": best_pos_in_proto,
            "in_editing_window": str(best_in_window),
        }
        classified.append(out_row)

    # Write output
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_cols, delimiter="\t")
        writer.writeheader()
        writer.writerows(classified)

    # Summary
    print(f"\n=== Variant Classification: {args.pair} ===", file=sys.stderr)
    print(f"  Editing window: C{win_start}-{win_end}", file=sys.stderr)
    print(f"  Tier 1 (CBE off-target, in window):  {tier_counts[1]}", file=sys.stderr)
    print(f"  Tier 2 (at predicted site, outside):  {tier_counts[2]}", file=sys.stderr)
    print(f"  Tier 3 (CBE-like, no predicted site): {tier_counts[3]}", file=sys.stderr)
    print(f"  Tier 4 (non-CBE background):          {tier_counts[4]}", file=sys.stderr)
    print(f"  Output: {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
