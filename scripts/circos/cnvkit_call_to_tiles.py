#!/usr/bin/env python3
import argparse
import pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cns", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--loss_color", default="black")
    ap.add_argument("--gain_color", default="black")
    ap.add_argument("--only_loss", action="store_true")
    ap.add_argument("--only_gain", action="store_true")
    args = ap.parse_args()

    df = pd.read_csv(args.cns, sep="\t")
    # CNVKit call.cns usually has columns: chromosome, start, end, log2, cn, call ...
    col_chr = "chromosome" if "chromosome" in df.columns else df.columns[0]
    col_start = "start"
    col_end = "end"
    col_call = "call" if "call" in df.columns else None

    with open(args.outfile, "w") as fout:
        for _, r in df.iterrows():
            chrom = str(r[col_chr])
            start = int(r[col_start])
            end = int(r[col_end])

            call = None
            if col_call:
                call = r[col_call]  # often -1, 0, +1

            if args.only_loss and call is not None and int(call) >= 0:
                continue
            if args.only_gain and call is not None and int(call) <= 0:
                continue

            color = args.loss_color if (call is not None and int(call) < 0) else args.gain_color
            fout.write(f"{chrom}\t{start}\t{end}\t1\tcolor={color}\n")

if __name__ == "__main__":
    main()