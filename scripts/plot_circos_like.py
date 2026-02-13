#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

CANONICAL = [f"chr{i}" for i in range(1,23)] + ["chrX","chrY"]

def load_chrom_sizes(path: str):
    sizes = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, length = line.strip().split()[:2]
            sizes[chrom] = int(length)
    # keep canonical order if possible
    ordered = [(c, sizes[c]) for c in CANONICAL if c in sizes]
    if ordered:
        return ordered
    return list(sizes.items())

def build_offsets(chrom_sizes):
    offsets = {}
    cur = 0
    for chrom, length in chrom_sizes:
        offsets[chrom] = cur
        cur += length
    return offsets, cur

def bed_midpoints(bed_path: str):
    rows = []
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split()
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2]) if len(parts) > 2 else start + 1
            mid = (start + end) // 2
            rows.append((chrom, mid))
    return rows

def main():
    ap = argparse.ArgumentParser(description="Circos-like circular plot (chromosomes + observed variants + optional predicted sites).")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--chrom-sizes", required=True, help="resources/GRCh38.chrom.sizes")
    ap.add_argument("--out", default="analysis/plots/circos_like_observed.png")
    ap.add_argument("--pair", default=None, help="If set, plot only this pair; otherwise plot all pairs as separate tracks")
    ap.add_argument("--pred-bed", default=None, help="Optional BED of predicted off-targets (Cas-OFFinder), chrom start end ...")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    if args.pair:
        df = df[df["pair"] == args.pair].copy()
        if df.empty:
            raise SystemExit(f"No variants for pair={args.pair}")

    chrom_sizes = load_chrom_sizes(args.chrom_sizes)
    offsets, genome_len = build_offsets(chrom_sizes)

    # Keep only variants on chroms present in chrom sizes
    df = df[df["chrom"].isin(offsets.keys())].copy()
    if df.empty:
        raise SystemExit("No variants remaining after filtering to chrom sizes contigs.")

    # Convert genomic coordinate to angle
    gpos = df["chrom"].map(offsets).astype(int) + df["pos"].astype(int)
    theta = 2 * np.pi * (gpos / genome_len)

    # Track assignment: one radial ring per pair (or one ring if pair specified)
    pairs = sorted(df["pair"].unique())
    track_r = {}
    base_r = 1.0
    step = 0.08
    for i, p in enumerate(pairs):
        track_r[p] = base_r - (i+1)*step  # inside the chromosome ring

    fig = plt.figure(figsize=(10,10))
    ax = plt.subplot(111, polar=True)
    ax.set_axis_off()

    # Chromosome ring
    start = 0
    for chrom, length in chrom_sizes:
        end = start + length
        th0 = 2*np.pi*(start/genome_len)
        th1 = 2*np.pi*(end/genome_len)
        ax.plot([th0, th1], [base_r, base_r], linewidth=6)  # uses default color cycle
        # label roughly mid
        mid = (th0 + th1)/2
        ax.text(mid, base_r + 0.05, chrom, fontsize=8, ha="center", va="center")
        start = end

    # Optional predicted track
    if args.pred_bed:
        preds = bed_midpoints(args.pred_bed)
        pts = [(c, p) for c, p in preds if c in offsets]
        if pts:
            pred_gpos = np.array([offsets[c] + p for c, p in pts], dtype=float)
            pred_th = 2*np.pi*(pred_gpos/genome_len)
            ax.scatter(pred_th, np.full_like(pred_th, base_r-0.02), s=6, marker="|")

    # Observed variants: SNVs vs indels markers
    for p in pairs:
        sub = df[df["pair"] == p].copy()
        gpos = sub["chrom"].map(offsets).astype(int) + sub["pos"].astype(int)
        th = 2*np.pi*(gpos/genome_len)
        r = np.full_like(th, track_r[p], dtype=float)

        snv = sub["is_snv"] == True
        indel = sub["is_indel"] == True

        if snv.any():
            ax.scatter(th[snv], r[snv], s=10, marker="o", label=f"{p} SNVs")
        if indel.any():
            ax.scatter(th[indel], r[indel], s=14, marker="^", label=f"{p} indels")

    # Legend (can be large)
    ax.legend(loc="lower left", bbox_to_anchor=(1.02, 0.1), fontsize=7)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Wrote circos-like plot: {out}")

if __name__ == "__main__":
    main()