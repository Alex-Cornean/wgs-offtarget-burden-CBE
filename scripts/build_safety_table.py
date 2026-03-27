#!/usr/bin/env python3
"""
Build a consolidated safety table of all HIGH-impact and ClinVar pathogenic
variants across all clones, with tier classification, allele fraction, and
guide homology data.

Usage:
    python scripts/build_safety_table.py \
        --coding-variants analysis/tables/O2-ko_vs_wt.coding_variants.tsv \
                          analysis/tables/O2T2-dko_vs_wt.coding_variants.tsv \
        --depth-tables analysis/tables/O2-ko_vs_wt.classified_with_depth.tsv \
                       analysis/tables/O2T2-dko_vs_wt.classified_with_depth.tsv \
        --homology analysis/sensitivity/guide_homology_check.tsv \
        --out analysis/sensitivity/safety_variants.tsv
"""

import argparse
import csv
import sys
from pathlib import Path


def load_depth_table(path):
    """Load classified_with_depth.tsv into a dict keyed by variant_key."""
    data = {}
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            key = row.get("variant_key", "")
            if key:
                data[key] = row
    return data


def load_homology(path):
    """Load guide homology check results into a dict keyed by chr:pos."""
    data = {}
    if not path or not Path(path).exists():
        return data
    with open(path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            key = f"{row['clone']}:{row['chr']}:{row['pos']}"
            data[key] = row
    return data


def main():
    ap = argparse.ArgumentParser(description="Build safety variant table")
    ap.add_argument("--coding-variants", nargs="+", required=True)
    ap.add_argument("--depth-tables", nargs="+", required=True)
    ap.add_argument("--homology", default=None,
                    help="Guide homology check TSV (optional)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    # Load depth/classification data
    depth_data = {}  # clone_name -> {variant_key -> row}
    for dpath in args.depth_tables:
        clone = Path(dpath).stem.replace(".classified_with_depth", "")
        depth_data[clone] = load_depth_table(dpath)
        print(f"  Loaded depth table: {clone} ({len(depth_data[clone])} variants)", file=sys.stderr)

    # Load homology data
    homology = load_homology(args.homology)
    print(f"  Loaded homology data: {len(homology)} entries", file=sys.stderr)

    # Process coding variants
    safety_rows = []
    for fpath in args.coding_variants:
        clone = Path(fpath).stem.replace(".coding_variants", "")
        with open(fpath) as f:
            reader = csv.DictReader(f, delimiter="\t")
            for row in reader:
                impact = row.get("IMPACT", "")
                clinvar = row.get("ClinVar_CLNSIG", ".")

                # Filter: HIGH impact OR ClinVar pathogenic/likely_pathogenic
                is_high = impact == "HIGH"
                is_pathogenic = any(term in str(clinvar).lower()
                                   for term in ["pathogenic", "likely_pathogenic"])

                if not (is_high or is_pathogenic):
                    continue

                variant_key = row.get("VARIANT_KEY", "")

                # Look up tier and AF from depth table
                depth_row = depth_data.get(clone, {}).get(variant_key, {})
                tier = depth_row.get("tier", ".")
                tumor_af = depth_row.get("tumor_AF", ".")
                tumor_dp = depth_row.get("tumor_DP", ".")

                # Classify clonality
                try:
                    af_val = float(tumor_af)
                    clonal_status = "clonal" if af_val >= 0.4 else "subclonal"
                except (ValueError, TypeError):
                    clonal_status = "."

                # Look up homology
                hom_key = f"{clone}:{row['CHROM']}:{row['POS']}"
                hom_row = homology.get(hom_key, {})
                guide_homology_mm = hom_row.get("min_mismatches", ".")
                closest_guide = hom_row.get("closest_guide", ".")

                # Determine verdict
                if tier in ("1", "2"):
                    verdict = "guide-directed"
                elif tier == ".":
                    verdict = "below-somatic-filters"
                elif clonal_status == "clonal":
                    verdict = "stochastic-clonal"
                elif clonal_status == "subclonal":
                    verdict = "stochastic-subclonal"
                else:
                    verdict = "unknown"

                safety_rows.append({
                    "clone": clone,
                    "chr": row["CHROM"],
                    "pos": row["POS"],
                    "ref": row["REF"],
                    "alt": row["ALT"],
                    "gene": row.get("SYMBOL", "."),
                    "consequence": row.get("Consequence", "."),
                    "IMPACT": impact,
                    "tier": tier,
                    "tumor_DP": tumor_dp,
                    "tumor_AF": tumor_af,
                    "clonal_status": clonal_status,
                    "ClinVar_CLNSIG": clinvar if clinvar else ".",
                    "closest_guide": closest_guide,
                    "guide_homology_mm": guide_homology_mm,
                    "verdict": verdict,
                    "selection_reason": "HIGH" if is_high else "ClinVar_pathogenic",
                })

    # Sort: guide-directed first, then by impact, then by clone
    tier_order = {"1": 0, "2": 1, "3": 2, "4": 3, ".": 4}
    safety_rows.sort(key=lambda r: (tier_order.get(r["tier"], 4), r["clone"], r["chr"], int(r["pos"])))

    # Write output
    outpath = Path(args.out)
    outpath.parent.mkdir(parents=True, exist_ok=True)

    fieldnames = ["clone", "chr", "pos", "ref", "alt", "gene", "consequence",
                  "IMPACT", "tier", "tumor_DP", "tumor_AF", "clonal_status",
                  "ClinVar_CLNSIG", "closest_guide", "guide_homology_mm",
                  "verdict", "selection_reason"]

    with open(outpath, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in safety_rows:
            writer.writerow(row)

    # Summary
    print(f"\n  Safety table written to: {outpath}", file=sys.stderr)
    print(f"  Total safety variants: {len(safety_rows)}", file=sys.stderr)

    # Breakdown
    n_high = sum(1 for r in safety_rows if r["selection_reason"] == "HIGH")
    n_clinvar = sum(1 for r in safety_rows if r["selection_reason"] == "ClinVar_pathogenic")
    n_guided = sum(1 for r in safety_rows if r["verdict"] == "guide-directed")
    n_clonal = sum(1 for r in safety_rows if r["verdict"] == "stochastic-clonal")
    n_subclonal = sum(1 for r in safety_rows if r["verdict"] == "stochastic-subclonal")
    n_below = sum(1 for r in safety_rows if r["verdict"] == "below-somatic-filters")

    print(f"\n  Breakdown:", file=sys.stderr)
    print(f"    HIGH impact: {n_high}", file=sys.stderr)
    print(f"    ClinVar pathogenic: {n_clinvar}", file=sys.stderr)
    print(f"    Guide-directed (Tier 1+2): {n_guided}", file=sys.stderr)
    print(f"    Stochastic clonal (AF≥0.4): {n_clonal}", file=sys.stderr)
    print(f"    Stochastic subclonal (AF<0.4): {n_subclonal}", file=sys.stderr)
    print(f"    Below somatic filters: {n_below}", file=sys.stderr)

    # Flag any with close guide homology
    close_hom = [r for r in safety_rows
                 if r["guide_homology_mm"] != "." and int(r["guide_homology_mm"]) <= 5]
    if close_hom:
        print(f"\n  ⚠ {len(close_hom)} variants with guide homology ≤5MM:", file=sys.stderr)
        for r in close_hom:
            print(f"    {r['chr']}:{r['pos']} {r['gene']} {r['consequence']} "
                  f"→ {r['closest_guide']} {r['guide_homology_mm']}MM", file=sys.stderr)
    else:
        print(f"\n  ✓ No safety variants show guide homology ≤5MM", file=sys.stderr)


if __name__ == "__main__":
    main()
