#!/usr/bin/env python3
"""
Compute C-to-T mutation odds ratio for CBE-edited clones.

Calculates the enrichment of C>T (and G>A on reverse strand) mutations
relative to what would be expected from random somatic mutagenesis.

Under random mutagenesis, each of the 6 substitution classes (when normalized
to pyrimidine reference: C>A, C>G, C>T, T>A, T>C, T>G) would occur at
roughly equal rates (~16.7% each), adjusted for base composition.

The odds ratio is computed as:
  OR = (C>T_obs / non_C>T_obs) / (C>T_exp / non_C>T_exp)

Where expected proportions come from the equal-probability null model.

Usage:
    python scripts/compute_odds_ratio.py \
        --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
                      analysis/circos/O2T2-dko_vs_wt.classified_variants.tsv \
        --labels "O2-ko" "O2T2-dko"
"""

import argparse
import csv
import sys
import math
from collections import Counter

COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def normalize_sub(ref, alt):
    if ref in ("C", "T"):
        return f"{ref}>{alt}"
    return f"{COMP[ref]}>{COMP[alt]}"


def main():
    ap = argparse.ArgumentParser(description="Compute C>T odds ratio.")
    ap.add_argument("--classified", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True)
    ap.add_argument("--out", default=None, help="Output TSV (optional)")
    args = ap.parse_args()

    print("=" * 70, file=sys.stderr)
    print("C-to-T Mutation Odds Ratio Analysis", file=sys.stderr)
    print("=" * 70, file=sys.stderr)

    results = []

    for path, label in zip(args.classified, args.labels):
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            variants = list(reader)

        # Count SNVs only
        spectrum = Counter()
        for v in variants:
            ref, alt = v["ref"], v["alt"]
            if len(ref) == 1 and len(alt) == 1 and ref != alt:
                sub = normalize_sub(ref, alt)
                spectrum[sub] += 1

        total_snvs = sum(spectrum.values())
        ct_count = spectrum.get("C>T", 0)
        non_ct = total_snvs - ct_count

        # Under null model (equal probability for 6 sub types)
        exp_fraction = 1 / 6
        exp_ct = total_snvs * exp_fraction
        exp_non_ct = total_snvs * (1 - exp_fraction)

        # Odds ratio
        if non_ct > 0 and exp_non_ct > 0:
            obs_odds = ct_count / non_ct
            exp_odds = exp_ct / exp_non_ct
            odds_ratio = obs_odds / exp_odds
            # 95% CI using log method
            se_log_or = math.sqrt(1/ct_count + 1/non_ct + 1/exp_ct + 1/exp_non_ct)
            ci_lower = math.exp(math.log(odds_ratio) - 1.96 * se_log_or)
            ci_upper = math.exp(math.log(odds_ratio) + 1.96 * se_log_or)
        else:
            odds_ratio = float("inf")
            ci_lower = ci_upper = float("nan")

        # Also compute raw C>T fraction
        ct_frac = ct_count / total_snvs * 100 if total_snvs > 0 else 0

        # CBE-like (C>T + G>A on original strand = all C>T after normalization)
        # But we also want the original-strand breakdown
        orig_ct = sum(1 for v in variants if v.get("substitution") == "C>T"
                      and len(v["ref"]) == 1 and len(v["alt"]) == 1)
        orig_ga = sum(1 for v in variants if v.get("substitution") == "G>A"
                      and len(v["ref"]) == 1 and len(v["alt"]) == 1)

        print(f"\n--- {label} ---", file=sys.stderr)
        print(f"  Total SNVs: {total_snvs}", file=sys.stderr)
        print(f"  C>T (pyrimidine-normalized): {ct_count} ({ct_frac:.1f}%)", file=sys.stderr)
        print(f"    Original C>T: {orig_ct}", file=sys.stderr)
        print(f"    Original G>A: {orig_ga}", file=sys.stderr)
        print(f"  Non-C>T: {non_ct} ({100-ct_frac:.1f}%)", file=sys.stderr)
        print(f"  Expected C>T (null 1/6): {exp_ct:.0f} ({100/6:.1f}%)", file=sys.stderr)
        print(f"  Odds ratio: {odds_ratio:.1f} (95% CI: {ci_lower:.1f}-{ci_upper:.1f})",
              file=sys.stderr)
        print(f"  Fold enrichment: {ct_frac / (100/6):.1f}x", file=sys.stderr)

        # Per-substitution breakdown
        print(f"\n  Full spectrum:", file=sys.stderr)
        for sub in ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]:
            c = spectrum.get(sub, 0)
            pct = 100 * c / total_snvs if total_snvs else 0
            print(f"    {sub}: {c:>6} ({pct:5.1f}%)", file=sys.stderr)

        results.append({
            "label": label,
            "total_snvs": total_snvs,
            "ct_count": ct_count,
            "ct_fraction": f"{ct_frac:.1f}",
            "odds_ratio": f"{odds_ratio:.1f}",
            "ci_lower": f"{ci_lower:.1f}",
            "ci_upper": f"{ci_upper:.1f}",
            "fold_enrichment": f"{ct_frac / (100/6):.1f}",
        })

    if args.out:
        from pathlib import Path
        Path(args.out).parent.mkdir(parents=True, exist_ok=True)
        with open(args.out, "w", newline="") as f:
            cols = ["label", "total_snvs", "ct_count", "ct_fraction",
                    "odds_ratio", "ci_lower", "ci_upper", "fold_enrichment"]
            writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
            writer.writeheader()
            writer.writerows(results)
        print(f"\nSaved: {args.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
