#!/usr/bin/env python3
"""Extract SV links from Manta VCF for circlize plotting (no external dependencies)."""
import argparse
import gzip
import re


def parse_info(info_str):
    """Parse VCF INFO field into a dict."""
    d = {}
    for item in info_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            d[k] = v
        else:
            d[item] = True
    return d


def parse_bnd_alt(alt):
    """Parse BND ALT field like N]chr2:12345] to (chr2, 12345)."""
    m = re.search(r'[\[\]]([\w.]+):(\d+)[\[\]]', alt)
    if m:
        return m.group(1), int(m.group(2))
    return None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--color", default="grey")
    ap.add_argument("--pass_only", action="store_true")
    args = ap.parse_args()

    opener = gzip.open if args.vcf.endswith(".gz") else open

    with opener(args.vcf, "rt") as fin, open(args.outfile, "w") as fout:
        fout.write("chr1\tpos1\tchr2\tpos2\tsv_type\n")

        for line in fin:
            if line.startswith("#"):
                continue

            fields = line.rstrip("\n").split("\t")
            chrom1 = fields[0]
            pos1 = int(fields[1])
            filt = fields[6]
            alt = fields[4]
            info = parse_info(fields[7])

            if args.pass_only and filt not in (".", "PASS"):
                continue

            sv_type = info.get("SVTYPE", "UNKNOWN")
            end = info.get("END")

            if end is not None:
                chrom2 = chrom1
                pos2 = int(end)
            else:
                chrom2, pos2 = parse_bnd_alt(alt)
                if chrom2 is None:
                    continue

            fout.write(f"{chrom1}\t{pos1}\t{chrom2}\t{pos2}\t{sv_type}\n")


if __name__ == "__main__":
    main()
