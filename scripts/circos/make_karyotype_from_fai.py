#!/usr/bin/env python3
import re, argparse

CANON = {f"chr{i}" for i in range(1,23)} | {"chrX","chrY"}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.out, "w") as out:
        with open(args.fai) as f:
            for line in f:
                contig, length = line.split("\t", 2)[:2]
                if contig not in CANON:
                    continue
                length = int(length)
                # chr - id label start end color
                out.write(f"chr - {contig} {contig} 0 {length} {contig}\n")

if __name__ == "__main__":
    main()