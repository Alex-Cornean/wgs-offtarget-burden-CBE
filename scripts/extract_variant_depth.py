#!/usr/bin/env python3
"""
Extract read depth (DP, AD) from Mutect2 VCFs and merge with classified variants.

For each classified variant, extracts:
  - tumor_DP: total depth at the site in the tumor sample
  - tumor_ref_AD: reference allele depth in tumor
  - tumor_alt_AD: alt allele depth in tumor
  - tumor_AF: variant allele fraction in tumor
  - normal_DP: total depth in the normal sample
  - normal_ref_AD: reference allele depth in normal
  - normal_alt_AD: alt allele depth in normal

Usage:
    python scripts/extract_variant_depth.py \
        --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
        --vcf results_full/variant_calling/mutect2/O2-ko_vs_wt/O2-ko_vs_wt.mutect2.filtered.vcf.gz \
        --out analysis/tables/O2-ko_vs_wt.classified_with_depth.tsv
"""

import argparse
import csv
import gzip
import sys
from pathlib import Path


def parse_vcf_depths(vcf_path):
    """Parse VCF and extract per-variant depth info.

    Returns dict: (chr, pos, ref, alt) -> {tumor_DP, tumor_AD, normal_DP, normal_AD, ...}
    """
    opener = gzip.open if str(vcf_path).endswith(".gz") else open

    depths = {}
    sample_names = []

    with opener(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                parts = line.strip().split("\t")
                # Samples are after FORMAT column (index 9+)
                sample_names = parts[9:]
                # In Mutect2 tumor/normal mode, tumor is first, normal is second
                print(f"  VCF samples: {sample_names}", file=sys.stderr)
                continue

            parts = line.strip().split("\t")
            chrom = parts[0]
            pos = parts[1]
            ref = parts[3]
            alts = parts[4].split(",")
            fmt_fields = parts[8].split(":")

            for alt in alts:
                key = (chrom, pos, ref, alt)
                alt_idx = alts.index(alt)

                info = {}
                for si, sample in enumerate(sample_names):
                    sample_data = parts[9 + si].split(":")
                    sample_dict = {}
                    for fi, field in enumerate(fmt_fields):
                        if fi < len(sample_data):
                            sample_dict[field] = sample_data[fi]

                    prefix = "tumor" if si == 0 else "normal"

                    # DP
                    dp = sample_dict.get("DP", ".")
                    info[f"{prefix}_DP"] = dp

                    # AD (ref,alt1,alt2,...)
                    ad = sample_dict.get("AD", ".")
                    if ad != "." and "," in ad:
                        ad_vals = ad.split(",")
                        info[f"{prefix}_ref_AD"] = ad_vals[0]
                        if alt_idx + 1 < len(ad_vals):
                            info[f"{prefix}_alt_AD"] = ad_vals[alt_idx + 1]
                        else:
                            info[f"{prefix}_alt_AD"] = "0"
                    else:
                        info[f"{prefix}_ref_AD"] = "."
                        info[f"{prefix}_alt_AD"] = "."

                    # AF
                    af = sample_dict.get("AF", ".")
                    info[f"{prefix}_AF"] = af

                depths[key] = info

    return depths


def main():
    ap = argparse.ArgumentParser(description="Extract variant depth from VCF.")
    ap.add_argument("--classified", required=True, help="Classified variants TSV")
    ap.add_argument("--vcf", required=True, help="Mutect2 filtered VCF (.vcf.gz)")
    ap.add_argument("--out", required=True, help="Output TSV with depth columns")
    args = ap.parse_args()

    # Parse VCF
    print(f"Parsing VCF: {args.vcf}", file=sys.stderr)
    depths = parse_vcf_depths(args.vcf)
    print(f"  Variants in VCF: {len(depths)}", file=sys.stderr)

    # Read classified variants
    with open(args.classified) as f:
        reader = csv.DictReader(f, delimiter="\t")
        in_cols = reader.fieldnames
        variants = list(reader)
    print(f"  Classified variants: {len(variants)}", file=sys.stderr)

    # Add depth columns
    depth_cols = ["tumor_DP", "tumor_ref_AD", "tumor_alt_AD", "tumor_AF",
                  "normal_DP", "normal_ref_AD", "normal_alt_AD", "normal_AF"]
    out_cols = in_cols + depth_cols

    matched = 0
    for v in variants:
        key = (v["chr"], v["pos"], v["ref"], v["alt"])
        if key in depths:
            v.update(depths[key])
            matched += 1
        else:
            for col in depth_cols:
                v[col] = "."

    print(f"  Matched: {matched}/{len(variants)} ({100*matched/len(variants):.1f}%)",
          file=sys.stderr)

    # Write output
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_cols, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(variants)

    print(f"  Output: {args.out}", file=sys.stderr)

    # Print depth stats for Tier 1+2 variants
    tier12 = [v for v in variants if v.get("tier") in ("1", "2")]
    if tier12:
        print(f"\n  Tier 1+2 variants depth:", file=sys.stderr)
        for v in tier12:
            print(f"    {v['chr']}:{v['pos']} {v['ref']}>{v['alt']} "
                  f"Tier={v['tier']} "
                  f"tumor_DP={v.get('tumor_DP','.')} "
                  f"tumor_AD={v.get('tumor_ref_AD','.')},{v.get('tumor_alt_AD','.')} "
                  f"tumor_AF={v.get('tumor_AF','.')} "
                  f"normal_DP={v.get('normal_DP','.')}",
                  file=sys.stderr)


if __name__ == "__main__":
    main()
