#!/usr/bin/env python3
import argparse, pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--pair", required=True, help="e.g. 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt")
    ap.add_argument("--out", required=True)
    ap.add_argument("--color", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.csv)
    df = df[df["pair"] == args.pair].copy()

    # Convert to 0-based half-open for Circos tiles
    # pos in VCF-derived tables is 1-based
    df["start0"] = df["pos"] - 1
    df["end0"] = df["pos"]

    # For indels, give them a slightly wider interval if possible
    is_indel = df["is_indel"].astype(bool)
    df.loc[is_indel, "end0"] = df.loc[is_indel, "start0"] + df.loc[is_indel, "ref"].str.len().clip(lower=1)

    with open(args.out, "w") as out:
        for r in df.itertuples(index=False):
            out.write(f"{r.chrom}\t{int(r.start0)}\t{int(r.end0)}\tfill_color={args.color}\n")

if __name__ == "__main__":
    main()
