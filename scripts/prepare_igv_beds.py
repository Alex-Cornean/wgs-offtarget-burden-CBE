#!/usr/bin/env python3
"""
Prepare BED files for IGV visualization of CBE off-target analysis.

Creates BED files for:
  1. Tier 1+2 variants (high-confidence CBE off-targets / on-targets)
  2. All predicted off-target windows
  3. On-target sites
  4. Regions of interest for IGV session (loci to visit)

Usage:
    python scripts/prepare_igv_beds.py \
        --classified analysis/circos/O2-ko_vs_wt.classified_variants.tsv \
                      analysis/circos/O2T2-dko_vs_wt.classified_variants.tsv \
        --labels "O2-ko" "O2T2-dko" \
        --depth analysis/tables/O2-ko_vs_wt.classified_with_depth.tsv \
               analysis/tables/O2T2-dko_vs_wt.classified_with_depth.tsv \
        --predicted analysis/circos/predict_off_3mm_unmerged.bed \
        --on-target analysis/circos/on_target.bed \
        --outdir analysis/igv/
"""

import argparse
import csv
import sys
from pathlib import Path


def main():
    ap = argparse.ArgumentParser(description="Prepare BED files for IGV.")
    ap.add_argument("--classified", nargs="+", required=True)
    ap.add_argument("--labels", nargs="+", required=True)
    ap.add_argument("--depth", nargs="+", default=None, help="Classified with depth TSVs")
    ap.add_argument("--predicted", required=True, help="Predicted off-target BED")
    ap.add_argument("--on-target", required=True, help="On-target sites BED")
    ap.add_argument("--outdir", required=True, help="Output directory")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # Use depth files if provided, otherwise use classified
    input_files = args.depth if args.depth else args.classified

    # Collect Tier 1+2 variants from all clones
    tier12_all = []
    for path, label in zip(input_files, args.labels):
        with open(path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for v in reader:
                if v.get("tier") in ("1", "2"):
                    v["_label"] = label
                    tier12_all.append(v)

    # Write Tier 1+2 BED with annotations
    tier12_bed = outdir / "tier1_tier2_variants.bed"
    with open(tier12_bed, "w") as f:
        f.write(f'track name="Tier1+2 Variants" description="CBE off-target candidates" '
                f'itemRgb="On"\n')
        for v in tier12_all:
            chrom = v["chr"]
            pos = int(v["pos"])
            start = pos - 1
            end = pos + max(len(v["ref"]), 1) - 1
            tier = v["tier"]
            color = "255,0,0" if tier == "1" else "255,165,0"  # red / orange
            guide = v.get("predicted_guide", ".")
            mm = v.get("predicted_mismatches", ".")
            dp = v.get("tumor_DP", ".")
            af = v.get("tumor_AF", ".")
            name = f"{v['_label']}|T{tier}|{v['ref']}>{v['alt']}|{guide}|{mm}mm|DP{dp}|AF{af}"
            f.write(f"{chrom}\t{start}\t{end}\t{name}\t0\t.\t{start}\t{end}\t{color}\n")

    print(f"Tier 1+2 BED: {tier12_bed} ({len(tier12_all)} variants)", file=sys.stderr)

    # Write regions-of-interest BED for quick navigation
    roi_bed = outdir / "regions_of_interest.bed"
    regions = []

    # On-target regions (padded)
    with open(args.on_target) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) >= 4:
                chrom, start, end, guide = parts[0], int(parts[1]), int(parts[2]), parts[3]
                # Pad by 200bp for context
                pad_start = max(0, start - 200)
                pad_end = end + 200
                regions.append((chrom, pad_start, pad_end, f"ON-TARGET|{guide}",
                               "0,128,0"))  # green

    # Tier 1+2 variant regions (padded)
    for v in tier12_all:
        chrom = v["chr"]
        pos = int(v["pos"])
        tier = v["tier"]
        # Skip on-target variants (already covered)
        if v.get("predicted_mismatches") == "0":
            continue
        regions.append((chrom, max(0, pos - 200), pos + 200,
                       f"OFF-TARGET|T{tier}|{v['_label']}|{v['ref']}>{v['alt']}",
                       "255,0,0" if tier == "1" else "255,165,0"))

    with open(roi_bed, "w") as f:
        f.write(f'track name="Regions of Interest" description="Key loci for IGV review" '
                f'itemRgb="On"\n')
        for chrom, start, end, name, color in regions:
            f.write(f"{chrom}\t{start}\t{end}\t{name}\t0\t.\t{start}\t{end}\t{color}\n")

    print(f"ROI BED: {roi_bed} ({len(regions)} regions)", file=sys.stderr)

    # Write a locus list for easy IGV navigation
    locus_file = outdir / "igv_loci.txt"
    with open(locus_file, "w") as f:
        f.write("# Key loci for IGV review\n")
        f.write("# Copy-paste these coordinates into IGV search bar\n\n")
        f.write("## On-target sites\n")
        with open(args.on_target) as ot:
            for line in ot:
                parts = line.strip().split("\t")
                if len(parts) >= 4:
                    chrom, start, end = parts[0], int(parts[1]), int(parts[2])
                    mid = (start + end) // 2
                    f.write(f"{chrom}:{max(0,mid-500)}-{mid+500}\t# {parts[3]} on-target\n")

        f.write("\n## Tier 1 off-target variants\n")
        for v in tier12_all:
            if v["tier"] == "1" and v.get("predicted_mismatches", "0") != "0":
                pos = int(v["pos"])
                f.write(f"{v['chr']}:{max(0,pos-500)}-{pos+500}\t"
                       f"# {v['_label']} T1 {v['ref']}>{v['alt']} "
                       f"{v.get('predicted_guide','.')} {v.get('predicted_mismatches','.')}mm\n")

        f.write("\n## Tier 2 off-target variants (non-on-target)\n")
        for v in tier12_all:
            if v["tier"] == "2" and v.get("predicted_mismatches", "0") != "0":
                pos = int(v["pos"])
                f.write(f"{v['chr']}:{max(0,pos-500)}-{pos+500}\t"
                       f"# {v['_label']} T2 {v['ref']}>{v['alt']} "
                       f"{v.get('predicted_guide','.')} {v.get('predicted_mismatches','.')}mm\n")

    print(f"Locus list: {locus_file}", file=sys.stderr)
    print("\nFor IGV web app (https://igv.org/app/):", file=sys.stderr)
    print("  1. Select genome: hg38", file=sys.stderr)
    print("  2. Tracks > Local File > load BED files from analysis/igv/", file=sys.stderr)
    print("  3. Navigate to loci listed in igv_loci.txt", file=sys.stderr)


if __name__ == "__main__":
    main()
