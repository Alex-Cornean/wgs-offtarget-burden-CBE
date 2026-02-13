#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser(description="Plot substitution spectrum (6-class) from variants table.")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--outdir", default="analysis/plots")
    ap.add_argument("--by", choices=["pair", "tumor_simple", "tumor_sample"], default="pair")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # SNVs only + single-ALT only for clean spectrum
    df = df[df["is_snv"] == True].copy()
    if df.empty:
        raise SystemExit("No SNVs found (is_snv == True).")

    df["alt_list"] = df["alt"].astype(str).str.split(",")
    df = df[df["alt_list"].apply(lambda x: len(x) == 1)].copy()
    df["alt1"] = df["alt_list"].apply(lambda x: x[0])

    # Collapse to pyrimidine convention (optional). For now: just ref>alt directly.
    df["sub"] = df["ref"].astype(str) + ">" + df["alt1"].astype(str)

    wanted = ["C>A","C>G","C>T","T>A","T>C","T>G"]
    for key, subdf in df.groupby(args.by):
        counts = subdf["sub"].value_counts().reindex(wanted, fill_value=0)

        plt.figure()
        plt.bar(range(len(wanted)), counts.values)
        plt.xticks(range(len(wanted)), wanted)
        plt.ylabel("Count")
        plt.title(f"Substitution spectrum: {key}")
        plt.tight_layout()
        safe = str(key).replace("/", "_")
        plt.savefig(outdir / f"sub_spectrum_{args.by}_{safe}.png", dpi=200)
        plt.close()

    print(f"Wrote substitution spectrum plots to: {outdir}")

if __name__ == "__main__":
    main()
