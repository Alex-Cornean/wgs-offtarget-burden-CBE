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
        "--classified-tsv", required=False, default=None,
        help="Path to classified_variants.tsv (tiered CBE attribution)"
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
    # 3b. Read classified variants (tiered CBE attribution)
    # ----------------------------------------------------------------
    tier_counts = {1: 0, 2: 0, 3: 0, 4: 0}
    n_tier1_coding = 0
    n_tier2_coding = 0
    if args.classified_tsv and Path(args.classified_tsv).exists():
        _, classified_rows = read_tsv(args.classified_tsv, has_header=True)
        for r in classified_rows:
            t = int(r.get("tier", 4))
            tier_counts[t] = tier_counts.get(t, 0) + 1

        # Cross-reference tier 1+2 variants with coding impact
        # Build set of variant keys from classified tier 1+2
        tier12_keys = set()
        for r in classified_rows:
            t = int(r.get("tier", 4))
            if t in (1, 2):
                tier12_keys.add(r.get("variant_key", ""))

        # Check coding impact for tier 1+2 variants
        for r in pass_rows:
            vkey = r.get("VARIANT_KEY", "")
            impact = r.get("IMPACT", "")
            if vkey in tier12_keys and impact in ("HIGH", "MODERATE"):
                t_for_key = None
                for cr in classified_rows:
                    if cr.get("variant_key") == vkey:
                        t_for_key = int(cr.get("tier", 4))
                        break
                if t_for_key == 1:
                    n_tier1_coding += 1
                elif t_for_key == 2:
                    n_tier2_coding += 1

    # ----------------------------------------------------------------
    # 3c. Determine go/no-go gates
    # ----------------------------------------------------------------
    flags = []
    decision = "GO"

    # Gate 1: Coding variants at predicted off-target sites (Tier 1+2)
    if n_tier1_coding > 0:
        flags.append(f"NO-GO: {n_tier1_coding} Tier-1 coding variant(s) at predicted off-target")
        decision = "NO-GO"
    if n_tier2_coding > 0:
        flags.append(f"CAUTION: {n_tier2_coding} Tier-2 coding variant(s) at predicted off-target")
        if decision == "GO":
            decision = "CAUTION"

    # Gate 2: ClinVar pathogenic variants
    if n_clinvar_pathogenic > 0:
        flags.append(f"CAUTION: {n_clinvar_pathogenic} ClinVar pathogenic variant(s)")
        if decision == "GO":
            decision = "CAUTION"

    # Gate 3: HIGH impact variant count (stop_gained, frameshift, splice)
    critical_high = n_stop_gained + n_frameshift + n_splice
    if critical_high > 10:
        flags.append(f"CAUTION: {critical_high} critical HIGH-impact variants (stop/fs/splice)")
        if decision == "GO":
            decision = "CAUTION"

    # Gate 4: Large SVs at predicted sites (check SV links overlap - future)
    # Gate 5: On-target fidelity (check for edits at on-target - informational)

    if not flags:
        flags.append("No flags raised")

    gate_summary = "; ".join(flags)

    # ----------------------------------------------------------------
    # 4. Write QC summary
    # ----------------------------------------------------------------
    summary_fields = [
        "pair",
        "total_somatic_snv",
        "total_somatic_indel",
        "cbe_signature_count",
        "cbe_signature_fraction",
        "tier1_cbe_offtarget",
        "tier2_at_predicted",
        "tier3_cbe_background",
        "tier4_non_cbe",
        "tier1_coding",
        "tier2_coding",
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
        "decision",
        "flags",
    ]

    summary_values = {
        "pair": args.pair,
        "total_somatic_snv": total_somatic_snv,
        "total_somatic_indel": total_somatic_indel,
        "cbe_signature_count": cbe_signature_count,
        "cbe_signature_fraction": f"{cbe_signature_fraction:.4f}",
        "tier1_cbe_offtarget": tier_counts.get(1, 0),
        "tier2_at_predicted": tier_counts.get(2, 0),
        "tier3_cbe_background": tier_counts.get(3, 0),
        "tier4_non_cbe": tier_counts.get(4, 0),
        "tier1_coding": n_tier1_coding,
        "tier2_coding": n_tier2_coding,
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
        "decision": decision,
        "flags": gate_summary,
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
    print(f"", file=sys.stderr)
    print(f"  Somatic SNVs:           {total_somatic_snv}", file=sys.stderr)
    print(f"  Somatic indels:         {total_somatic_indel}", file=sys.stderr)
    print(f"  CBE signature (C>T/G>A):{cbe_signature_count}  "
          f"({cbe_signature_fraction:.1%} of SNVs)", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  --- Tiered Classification ---", file=sys.stderr)
    print(f"  Tier 1 (CBE off-target, in window):  {tier_counts.get(1, 0)}", file=sys.stderr)
    print(f"  Tier 2 (at predicted site, outside):  {tier_counts.get(2, 0)}", file=sys.stderr)
    print(f"  Tier 3 (CBE-like background):         {tier_counts.get(3, 0)}", file=sys.stderr)
    print(f"  Tier 4 (non-CBE background):          {tier_counts.get(4, 0)}", file=sys.stderr)
    print(f"  Tier 1 coding (HIGH/MODERATE):        {n_tier1_coding}", file=sys.stderr)
    print(f"  Tier 2 coding (HIGH/MODERATE):        {n_tier2_coding}", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  --- Functional Impact (PASS) ---", file=sys.stderr)
    print(f"  Missense:               {n_missense}", file=sys.stderr)
    print(f"  Stop gained:            {n_stop_gained}", file=sys.stderr)
    print(f"  Frameshift:             {n_frameshift}", file=sys.stderr)
    print(f"  Splice site:            {n_splice}", file=sys.stderr)
    print(f"  HIGH impact total:      {n_high_impact}", file=sys.stderr)
    print(f"  MODERATE impact total:  {n_moderate_impact}", file=sys.stderr)
    print(f"  ClinVar pathogenic:     {n_clinvar_pathogenic}", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  --- Predicted Off-Target Overlap ---", file=sys.stderr)
    print(f"  Predicted sites:        {n_predicted_sites}", file=sys.stderr)
    print(f"  Variants at predicted:  {n_overlap_predicted}", file=sys.stderr)
    print(f"  Predicted with hits:    {n_predicted_with_hits}", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  *** DECISION: {decision} ***", file=sys.stderr)
    for flag in flags:
        print(f"    {flag}", file=sys.stderr)
    print(f"", file=sys.stderr)
    print(f"  Coding variants written:{len(coding_rows)}", file=sys.stderr)
    print(f"  Summary -> {args.out_summary}", file=sys.stderr)
    print(f"  Coding  -> {args.out_coding}", file=sys.stderr)


if __name__ == "__main__":
    main()
