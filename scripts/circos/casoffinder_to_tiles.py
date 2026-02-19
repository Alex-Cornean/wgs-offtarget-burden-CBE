#!/usr/bin/env python3
import argparse

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--infile", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--color", default="black")
    args = ap.parse_args()

    # Cas-OFFinder output columns commonly include:
    # chrom, pos(1-based), ..., strand, mismatches, bulge, seq, etc (varies by version)
    # We'll be defensive: take first two columns as chrom + position.
    with open(args.infile) as fin, open(args.outfile, "w") as fout:
        for line in fin:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split()
            chrom = parts[0]
            pos1 = int(parts[1])          # assume 1-based
            start = pos1 - 1
            end = pos1                    # single-base tile
            fout.write(f"{chrom}\t{start}\t{end}\t1\tcolor={args.color}\n")

if __name__ == "__main__":
    main()
