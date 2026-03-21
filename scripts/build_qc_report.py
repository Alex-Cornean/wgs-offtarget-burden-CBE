#!/usr/bin/env python3
"""
Generate a QC summary report for CBE off-target burden analysis.

Produces two outputs:
  1. A one-row QC summary TSV with mutation counts, signature fractions,
     impact breakdowns, ClinVar hits, and overlap with predicted off-target sites.
  2. A coding variants table (HIGH/MODERATE impact, PASS filter).
"""

import argparse
import csv
import sys
from pathlib import Path


def parse_float(x):
    """Safely parse a float, returning None for missing/placeholder values."""
    try:
        if x in (None, "", ".", "NA"):
            return None
        return float(x)
    except Exception:
        return None


def read_tsv(path, has_header=True):
    """Read a TSV file and return (header, rows) where rows are list of dicts."""
    rows = []
    header = None
    with open(path, "r") as fh:
        reader = csv.reader(fh, delimiter="\t")
        if has_header:
            header = next(reader)
            for line in reader:
                if len(line) < len(header):
                    line += [""] * (len(header) - len(line))
                rows.append(dict(zip(header, line)))
        else:
            for line in reader:
                rows.append(line)
    return header, rows


def read_bed(path):
    """Read a BED file (no header) and return list of field lists."""
    rows = []
    with open(path, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            rows.append(line.split("\t"))
    return rows


def classify_substitution_type(ref, alt):
    """Return 'SNV' if single-base substitution, else 'INDEL'."""
    if len(ref) == 1 and len(alt) == 1 and ref != alt:
        return "SNV"
    return "INDEL"


def is_cbe_like(ref, alt):
    """Check if variant matches CBE signature (C>T or G>A on either strand)."""
    if len(ref) != 1 or len(alt) != 1:
        return False
    return (ref == "C" and alt == "T") or (ref == "G" and alt == "A")


def consequence_contains(value, term):
    """Check whether any of the ampersand-separated consequence terms matches."""
    if not value:
        return False
    return term in value.split("&")


def consequence_contains_any(value, terms):
    """Check whether any of the ampersand-separated consequence terms matches any of the given terms."""
    if not value:
        return False
    parts = value.split("&")
    return any(t in parts for t in terms)


def main():
    ap = argparse.ArgumentParser(
        description="Generate QC summary for CBE off-target burden analysis."
    )
    ap.add_argument(
        "--pair", required=True,
        help="Pair identifier (e.g. O2-ko_vs_wt)"
    )
    ap.add_argument(
        "--variant-table", required=True,
        help="Path to variant_level.with_af.tsv (all variants, not just PASS)"
    )
    ap.add_argument(
        "--obs-variants", required=True,
        help="Path to obs_variants.tsv (Kim-filtered somatic variants)"
    )
    ap.add_argument(
        "--overlap-tsv", required=True,
        help="Path to overlap with predicted off-target sites TSV"
    )
    ap.add_argument(
        "--predicted-bed", required=True,
        help="Path to predicted off-target sites BED"
    )
    ap.add_argument(
        "--on-target-bed", required=True,
        help="Path to on-target sites BED (chr, start, end, guide, mismatches, strand)"
    )
    ap.add_argument(
        "--genome-fasta", required=False, default=None,
        help="Path to reference genome FASTA (optional, for future PAM site checking)"
    )
    ap.add_argument(
        "--out-summary", required=True,
        help="Output path for QC summary TSV"
    )
    ap.add_argument(
        "--out-coding", required=True,
        help="Output path for coding variants table"
    )
    args = ap.parse_args()

    # ----------------------------------------------------------------
    # 1. Read obs_variants (Kim-filtered somatic variants)
    # ----------------------------------------------------------------
    _, obs_rows = read_tsv(args.obs_variants, has_header=True)
    total_somatic_snv = sum(1 for r in obs_rows if r.get("class") == "SNV")
    total_somatic_indel = sum(1 for r in obs_rows if r.get("class") == "INDEL")

    cbe_signature_count = 0
    for r in obs_rows:
        if r.get("class") != "SNV":
            continue
        sub = r.get("substitution", "")
        if sub in ("C>T", "G>A"):
            cbe_signature_count += 1

    cbe_signature_fraction = (
        cbe_signature_count / total_somatic_snv if total_somatic_snv > 0 else 0.0
    )

    # ----------------------------------------------------------------
    # 2. Read variant table (all variants incl. non-PASS)
    # ----------------------------------------------------------------
    vt_header, vt_rows = read_tsv(args.variant_table, has_header=True)

    pass_rows = [r for r in vt_rows if r.get("FILTER") == "PASS"]

    n_missense = sum(
        1 for r in pass_rows
        if consequence_contains(r.get("Consequence", ""), "missense_variant")
    )
    n_stop_gained = sum(
        1 for r in pass_rows
        if consequence_contains(r.get("Consequence", ""), "stop_gained")
    )
    n_frameshift = sum(
        1 for r in pass_rows
        if consequence_contains_any(
            r.get("Consequence", ""),
            ["frameshift_variant"]
        )
    )
    n_splice = sum(
        1 for r in pass_rows
        if consequence_contains_any(
            r.get("Consequence", ""),
            ["splice_donor_variant", "splice_acceptor_variant"]
        )
    )
    n_high_impact = sum(
        1 for r in pass_rows if r.get("IMPACT") == "HIGH"
    )
    n_moderate_impact = sum(
        1 for r in pass_rows if r.get("IMPACT") == "MODERATE"
    )
    n_clinvar_pathogenic = sum(
        1 for r in pass_rows
        if "pathogenic" in r.get("ClinVar_CLNSIG", "").lower()
    )

    # ----------------------------------------------------------------
    # 3. Read overlap and predicted sites
    # ----------------------------------------------------------------
    overlap_path = Path(args.overlap_tsv)
    if overlap_path.stat().st_size == 0:
        overlap_rows = []
    else:
        # Overlap file has no header: try to detect
        with open(args.overlap_tsv, "r") as fh:
            first_line = fh.readline().strip()
        # The overlap file is headerless BED-intersect output
        overlap_rows = read_bed(args.overlap_tsv)

    n_overlap_predicted = len(overlap_rows)

    # Count unique predicted sites that have at least one variant hit.
    # The overlap TSV has the predicted BED region in later columns.
    # Format: obs_chr obs_start obs_end obs_key class sub pred_chr pred_start pred_end pred_name
    predicted_sites_with_hits = set()
    for row in overlap_rows:
        # The predicted site is identified by its coordinates (cols 6-8: chr, start, end)
        if len(row) >= 10:
            site_key = (row[6], row[7], row[8])
            predicted_sites_with_hits.add(site_key)
        elif len(row) >= 9:
            site_key = (row[6], row[7], row[8])
            predicted_sites_with_hits.add(site_key)

    n_predicted_with_hits = len(predicted_sites_with_hits)

    predicted_bed_rows = read_bed(args.predicted_bed)
    n_predicted_sites = len(predicted_bed_rows)

    # ----------------------------------------------------------------
    # 4. Write QC summary
    # ----------------------------------------------------------------
    summary_fields = [
        "pair",
        "total_somatic_snv",
        "total_somatic_indel",
        "cbe_signature_count",
        "cbe_signature_fraction",
        "n_missense",
        "n_stop_gained",
        "n_frameshift",
        "n_splice",
        "n_high_impact",
        "n_moderate_impact",
        "n_clinvar_pathogenic",
        "n_overlap_predicted",
        "n_predicted_sites",
        "n_predicted_with_hits",
    ]

    summary_values = {
        "pair": args.pair,
        "total_somatic_snv": total_somatic_snv,
        "total_somatic_indel": total_somatic_indel,
        "cbe_signature_count": cbe_signature_count,
        "cbe_signature_fraction": f"{cbe_signature_fraction:.4f}",
        "n_missense": n_missense,
        "n_stop_gained": n_stop_gained,
        "n_frameshift": n_frameshift,
        "n_splice": n_splice,
        "n_high_impact": n_high_impact,
        "n_moderate_impact": n_moderate_impact,
        "n_clinvar_pathogenic": n_clinvar_pathogenic,
        "n_overlap_predicted": n_overlap_predicted,
        "n_predicted_sites": n_predicted_sites,
        "n_predicted_with_hits": n_predicted_with_hits,
    }

    out_summary = Path(args.out_summary)
    out_summary.parent.mkdir(parents=True, exist_ok=True)
    with open(out_summary, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(summary_fields)
        writer.writerow([summary_values[f] for f in summary_fields])

    # ----------------------------------------------------------------
    # 5. Build and write coding variants table
    # ----------------------------------------------------------------
    coding_out_cols = [
        "CHROM", "POS", "REF", "ALT", "VARIANT_KEY",
        "Consequence", "IMPACT", "SYMBOL", "Gene", "BIOTYPE",
        "HGVSc", "HGVSp", "ClinVar_CLNSIG",
        "CLONE_AF", "WT_AF",
        "substitution_type", "is_cbe_like",
    ]

    coding_rows = []
    for r in pass_rows:
        impact = r.get("IMPACT", "")
        if impact not in ("HIGH", "MODERATE"):
            continue
        ref = r.get("REF", "")
        alt = r.get("ALT", "")
        sub_type = classify_substitution_type(ref, alt)
        cbe_flag = is_cbe_like(ref, alt)

        row_out = {}
        for col in coding_out_cols:
            if col == "substitution_type":
                row_out[col] = sub_type
            elif col == "is_cbe_like":
                row_out[col] = str(cbe_flag)
            else:
                row_out[col] = r.get(col, "")
        coding_rows.append(row_out)

    out_coding = Path(args.out_coding)
    out_coding.parent.mkdir(parents=True, exist_ok=True)
    with open(out_coding, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(coding_out_cols)
        for row_out in coding_rows:
            writer.writerow([row_out[c] for c in coding_out_cols])

    # ----------------------------------------------------------------
    # 6. Print human-readable summary to stderr
    # ----------------------------------------------------------------
    print(f"=== QC Report: {args.pair} ===", file=sys.stderr)
    print(f"  Somatic SNVs:           {total_somatic_snv}", file=sys.stderr)
    print(f"  Somatic indels:         {total_somatic_indel}", file=sys.stderr)
    print(f"  CBE signature (C>T/G>A):{cbe_signature_count}  "
          f"({cbe_signature_fraction:.1%} of SNVs)", file=sys.stderr)
    print(f"  PASS missense:          {n_missense}", file=sys.stderr)
    print(f"  PASS stop_gained:       {n_stop_gained}", file=sys.stderr)
    print(f"  PASS frameshift:        {n_frameshift}", file=sys.stderr)
    print(f"  PASS splice:            {n_splice}", file=sys.stderr)
    print(f"  PASS HIGH impact:       {n_high_impact}", file=sys.stderr)
    print(f"  PASS MODERATE impact:   {n_moderate_impact}", file=sys.stderr)
    print(f"  PASS ClinVar pathogenic:{n_clinvar_pathogenic}", file=sys.stderr)
    print(f"  Overlap w/ predicted:   {n_overlap_predicted}", file=sys.stderr)
    print(f"  Predicted sites total:  {n_predicted_sites}", file=sys.stderr)
    print(f"  Predicted sites w/hits: {n_predicted_with_hits}", file=sys.stderr)
    print(f"  Coding variants written:{len(coding_rows)}", file=sys.stderr)
    print(f"  Summary -> {args.out_summary}", file=sys.stderr)
    print(f"  Coding  -> {args.out_coding}", file=sys.stderr)


if __name__ == "__main__":
    main()
