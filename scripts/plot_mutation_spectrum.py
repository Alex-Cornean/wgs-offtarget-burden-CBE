#!/usr/bin/env python3
"""
Generate mutation spectrum and trinucleotide context plots for CBE analysis.

Produces:
  1. Mutation spectrum bar chart (6 substitution types, stacked by clone)
  2. Trinucleotide context bar chart (16 NCC contexts, side-by-side for clones)
  3. Combined figure for manuscript

Usage:
    python scripts/plot_mutation_spectrum.py \
        --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
                      analysis/circos/O2T2-dko_vs_wt.classified_variants.tsv \
        --trinuc-summary analysis/tables/O2-ko_vs_wt.trinuc_context_summary.tsv \
                         analysis/tables/O2T2-dko_vs_wt.trinuc_context_summary.tsv \
        --labels "O2-ko" "O2T2-dko" \
        --out analysis/figures/mutation_spectrum.pdf
"""

import argparse
import csv
import sys
from pathlib import Path
from collections import Counter

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np


# Standard 6-class substitution types (pyrimidine context)
SUB_TYPES = ["C>A", "C>G", "C>T", "T>A", "T>C", "T>G"]
SUB_COLORS = {
    "C>A": "#1EBFF0",  # light blue
    "C>G": "#050708",  # black
    "C>T": "#E62725",  # red
    "T>A": "#CBCACB",  # grey
    "T>C": "#A1CF64",  # green
    "T>G": "#EDC8C5",  # pink
}

# Complement map for normalizing to pyrimidine reference
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def normalize_sub(ref, alt):
    """Normalize substitution to pyrimidine reference base."""
    if ref in ("C", "T"):
        return f"{ref}>{alt}"
    else:
        return f"{COMP[ref]}>{COMP[alt]}"


def load_classified(path):
    """Load classified variants TSV, return list of dicts."""
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        return list(reader)


def count_spectrum(variants):
    """Count 6-class substitution spectrum from classified variants (SNVs only)."""
    counts = Counter()
    for v in variants:
        ref = v["ref"]
        alt = v["alt"]
        if len(ref) == 1 and len(alt) == 1 and ref != alt:
            sub = normalize_sub(ref, alt)
            counts[sub] += 1
    return counts


def load_trinuc_summary(path):
    """Load trinucleotide summary TSV."""
    data = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            data[row["trinuc_ref"]] = {
                "count": int(row["count"]),
                "fraction": float(row["fraction"]),
            }
    return data


def main():
    ap = argparse.ArgumentParser(description="Plot mutation spectrum and trinucleotide context.")
    ap.add_argument("--classified", nargs="+", required=True, help="Classified variants TSV(s)")
    ap.add_argument("--trinuc-summary", nargs="+", required=True, help="Trinucleotide summary TSV(s)")
    ap.add_argument("--labels", nargs="+", required=True, help="Sample labels")
    ap.add_argument("--out", required=True, help="Output PDF path")
    args = ap.parse_args()

    n_samples = len(args.classified)
    assert len(args.trinuc_summary) == n_samples
    assert len(args.labels) == n_samples

    # Load data
    spectra = []
    trinuc_data = []
    for i in range(n_samples):
        variants = load_classified(args.classified[i])
        spectra.append(count_spectrum(variants))
        trinuc_data.append(load_trinuc_summary(args.trinuc_summary[i]))

    # Create figure with 2 panels
    fig, axes = plt.subplots(2, 1, figsize=(12, 8), gridspec_kw={"height_ratios": [1, 1.2]})

    # --- Panel A: 6-class mutation spectrum ---
    ax1 = axes[0]
    x = np.arange(len(SUB_TYPES))
    width = 0.35
    bar_colors = ["#2c7bb6", "#d7191c"]

    for i, (spec, label) in enumerate(zip(spectra, args.labels)):
        total = sum(spec.values())
        fracs = [spec.get(s, 0) / total * 100 if total > 0 else 0 for s in SUB_TYPES]
        offset = (i - (n_samples - 1) / 2) * width
        bars = ax1.bar(x + offset, fracs, width, label=label, color=bar_colors[i % len(bar_colors)],
                       edgecolor="white", linewidth=0.5)

    ax1.set_xticks(x)
    ax1.set_xticklabels(SUB_TYPES, fontsize=11, fontweight="bold")
    ax1.set_ylabel("Fraction of SNVs (%)", fontsize=11)
    ax1.set_title("A. Mutation Spectrum (6-class)", fontsize=13, fontweight="bold", loc="left")
    ax1.legend(fontsize=10, frameon=False)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.set_ylim(0, max(60, ax1.get_ylim()[1] * 1.1))

    # Add color patches behind x-axis labels
    for j, sub in enumerate(SUB_TYPES):
        ax1.annotate("", xy=(j, -0.5), xytext=(j, -2),
                     annotation_clip=False)
        rect = mpatches.FancyBboxPatch((j - 0.4, -4), 0.8, 2.5,
                                        boxstyle="round,pad=0.1",
                                        facecolor=SUB_COLORS[sub], alpha=0.3,
                                        transform=ax1.transData, clip_on=False)
        ax1.add_patch(rect)

    # --- Panel B: Trinucleotide context (16 NCC trinucs) ---
    ax2 = axes[1]
    bases = "ACGT"
    all_trinucs = sorted([b5 + "C" + b3 for b5 in bases for b3 in bases])

    x2 = np.arange(len(all_trinucs))
    width2 = 0.35

    for i, (tdata, label) in enumerate(zip(trinuc_data, args.labels)):
        fracs = [tdata.get(tri, {}).get("fraction", 0) * 100 for tri in all_trinucs]
        offset = (i - (n_samples - 1) / 2) * width2
        ax2.bar(x2 + offset, fracs, width2, label=label, color=bar_colors[i % len(bar_colors)],
                edgecolor="white", linewidth=0.5)

    # Group labels by 5' base
    ax2.set_xticks(x2)
    trinuc_labels = [f"{tri[0]}[C>T]{tri[2]}" for tri in all_trinucs]
    ax2.set_xticklabels(trinuc_labels, fontsize=8, rotation=45, ha="right")
    ax2.set_ylabel("Fraction of C>T SNVs (%)", fontsize=11)
    ax2.set_title("B. Trinucleotide Context (5'-N[C>T]N-3')", fontsize=13, fontweight="bold", loc="left")
    ax2.legend(fontsize=10, frameon=False)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Add 5' base group brackets
    for g, b5 in enumerate(bases):
        x_start = g * 4 - 0.5
        x_end = g * 4 + 3.5
        ax2.axvspan(x_start, x_end, alpha=0.05 if g % 2 == 0 else 0.1, color="grey")
        ax2.text((x_start + x_end) / 2, ax2.get_ylim()[1] * 0.95,
                 f"5'-{b5}C", ha="center", fontsize=9, fontweight="bold", color="dimgray")

    plt.tight_layout()
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(args.out, dpi=300, bbox_inches="tight")
    print(f"Saved: {args.out}", file=sys.stderr)

    # Also save PNG
    png_path = str(args.out).replace(".pdf", ".png")
    fig.savefig(png_path, dpi=300, bbox_inches="tight")
    print(f"Saved: {png_path}", file=sys.stderr)
    plt.close()


if __name__ == "__main__":
    main()
