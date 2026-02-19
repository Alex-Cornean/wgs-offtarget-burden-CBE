#!/usr/bin/env python3
import argparse
from cyvcf2 import VCF

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--color", default="grey")
    ap.add_argument("--pass_only", action="store_true")
    args = ap.parse_args()

    v = VCF(args.vcf)

    with open(args.outfile, "w") as fout:
        for var in v:
            if args.pass_only and var.FILTER not in (None, "PASS"):
                continue

            chrom1 = var.CHROM
            pos1 = var.POS

            # Try to resolve mate breakend for BND; else use END for intra-chrom SV
            info = var.INFO
            end = info.get("END")

            if end is not None:
                chrom2 = chrom1
                pos2 = int(end)
            else:
                # BND: parse ALT like N]chr2:12345]
                alt = var.ALT[0]
                chrom2, pos2 = None, None
                for sep in ["]", "["]:
                    if sep in alt and ":" in alt:
                        # crude parse: split on sep, find token with chr:pos
                        toks = [t for t in alt.replace("[", "]").split("]") if ":" in t]
                        if toks:
                            chrom2, pos2 = toks[0].split(":")[0], int(toks[0].split(":")[1])
                            break
                if chrom2 is None:
                    continue

            # Circos links use: chr1 start1 end1 chr2 start2 end2 [options]
            s1, e1 = pos1 - 1, pos1
            s2, e2 = pos2 - 1, pos2
            fout.write(f"{chrom1}\t{s1}\t{e1}\t{chrom2}\t{s2}\t{e2}\tcolor={args.color}\n")

if __name__ == "__main__":
    main()