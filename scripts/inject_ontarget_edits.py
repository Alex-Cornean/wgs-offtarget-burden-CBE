#!/usr/bin/env python3
"""
Inject on-target editing edits into the classified tables, relaxing the Kim
biallelic filter ONLY at the three known on-target loci.

Rationale: a genuine on-target knockout edit can be multiallelic (e.g. a
compound-biallelic CBE edit), which the biallelic-only Kim filter drops. Those
edits are real intended knockouts and should appear in the variant landscape.
This script restores them at the three on-target loci (and only there).

For each pair, for each on-target locus: if no Kim-filtered variant already
falls in the window, query the raw Mutect2 VCF; if an edit is present, append a
row to <pair>.classified_with_depth.tsv (Tier 2, at predicted on-target site)
and to <pair>.variant_level.with_af.tsv (SYMBOL + IMPACT) so downstream figures
pick up the gene label.

Usage:
  python scripts/inject_ontarget_edits.py --pair <PAIR> --vcf <mutect2.vcf.gz> \
      --classified-with-depth <tsv> --variant-level <tsv>
"""

import argparse
import csv
import os
import subprocess

# (gene, guide, chrom, start, end, impact) — editing-window-padded on-target loci
LOCI = [
    ("TMEM63B", "g1", "chr6", 44135019, 44135058, "HIGH"),
    ("TPCN1",   "g2", "chr12", 113266340, 113266360, "HIGH"),
    ("TPCN2",   "g3", "chr11", 69057535, 69057580, "HIGH"),
]


def bcftools_region(vcf, region):
    fmt = "%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t[%AF]\t[%AD]\t[%DP]\n"
    out = subprocess.run(["bcftools", "query", "-r", region, "-f", fmt, vcf],
                         capture_output=True, text=True).stdout
    return [l.split("\t") for l in out.strip().splitlines() if l]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pair", required=True)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--classified-with-depth", required=True)
    ap.add_argument("--variant-level", required=True)
    args = ap.parse_args()

    cwd = list(csv.DictReader(open(args.classified_with_depth), delimiter="\t"))
    cwd_header = list(cwd[0].keys()) if cwd else None
    existing = {(r["chr"], r["pos"]) for r in cwd}

    vl_rows = list(csv.DictReader(open(args.variant_level), delimiter="\t"))
    vl_header = list(vl_rows[0].keys()) if vl_rows else None
    vl_keys = {r["VARIANT_KEY"] for r in vl_rows}

    new_cwd, new_vl = [], []
    for gene, guide, chrom, start, end, impact in LOCI:
        # already covered by a Kim-filtered variant in this window?
        if any(r["chr"] == chrom and start <= int(r["pos"]) <= end for r in cwd):
            continue
        recs = bcftools_region(args.vcf, f"{chrom}:{start}-{end}")
        # tumor sample is the FIRST sample column; take its AF/AD (first value)
        for chrm, pos, ref, alt, filt, af, ad, dp in recs:
            af1 = af.split(",")[0].split(":")[0] if af else "."
            # tumor AD: "ref,alt1,alt2..."; ref reads = first, alt = sum of rest
            ad_t = ad.split(":")[0] if ad else ""
            parts = [int(x) for x in ad_t.split(",") if x.isdigit()]
            ref_ad = parts[0] if parts else "."
            alt_ad = sum(parts[1:]) if len(parts) > 1 else "."
            dp_t = dp.split(":")[0] if dp else "."
            key = f"{chrm}:{pos}:{ref}:{alt}"
            cls = "SNV" if (len(ref) == 1 and len(alt) == 1) else "MNV/INDEL"
            row = {h: "." for h in cwd_header}
            row.update({"chr": chrm, "pos": pos, "ref": ref, "alt": alt,
                        "variant_key": key, "class": cls, "substitution": ".",
                        "tier": "2", "tier_label": "at_predicted_site",
                        "at_predicted_site": "True", "predicted_guide": guide,
                        "predicted_mismatches": "0", "in_editing_window": "True",
                        "tumor_DP": dp_t, "tumor_ref_AD": ref_ad,
                        "tumor_alt_AD": alt_ad, "tumor_AF": af1})
            new_cwd.append(row)
            if key not in vl_keys:
                vr = {h: "." for h in vl_header}
                vr.update({"VARIANT_KEY": key, "CHROM": chrm, "POS": pos,
                           "REF": ref, "ALT": alt, "IMPACT": impact, "SYMBOL": gene})
                new_vl.append(vr)
            print(f"  injected on-target {gene} ({guide}) {key} AF={af1} -> Tier 2")

    if new_cwd:
        with open(args.classified_with_depth, "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cwd_header, delimiter="\t")
            for r in new_cwd:
                w.writerow(r)
    if new_vl:
        with open(args.variant_level, "a", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=vl_header, delimiter="\t")
            for r in new_vl:
                w.writerow(r)
    if not new_cwd:
        print(f"  {args.pair}: no missing on-target edits (all already present)")


if __name__ == "__main__":
    main()
