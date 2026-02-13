#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser(description="Plot VAF distributions from mutect2_variants_filtered.csv")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--outdir", default="analysis/plots")
    ap.add_argument("--by", choices=["pair", "tumor_simple", "tumor_sample"], default="pair",
                    help="Group VAF histogram by this column")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # drop rows without AD
    df = df.dropna(subset=["tumor_ad_ref", "tumor_ad_alt"])
    if df.empty:
        raise SystemExit("No AD fields found (tumor_ad_ref/tumor_ad_alt are NA). Cannot plot VAF.")

    df["vaf"] = df["tumor_ad_alt"] / (df["tumor_ad_ref"] + df["tumor_ad_alt"])

    for key, sub in df.groupby(args.by):
        plt.figure()
        plt.hist(sub["vaf"], bins=30)
        plt.xlabel("VAF (ALT / (REF+ALT))")
        plt.ylabel("Variant count")
        plt.title(f"VAF distribution: {key}")
        plt.tight_layout()
        safe = str(key).replace("/", "_")
        plt.savefig(outdir / f"vaf_hist_{args.by}_{safe}.png", dpi=200)
        plt.close()

    print(f"Wrote VAF plots to: {outdir}")

if __name__ == "__main__":
    main()
