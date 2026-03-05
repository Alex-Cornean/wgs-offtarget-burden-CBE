#!/usr/bin/env python3
import argparse
import csv
import math
import statistics
from pathlib import Path

def parse_float(x):
    try:
        if x in (None, "", ".", "NA"):
            return None
        return float(x)
    except Exception:
        return None

def quantile(vals, q):
    if not vals:
        return None
    vals = sorted(vals)
    if len(vals) == 1:
        return vals[0]
    pos = (len(vals)-1) * q
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return vals[int(pos)]
    return vals[lo] + (vals[hi]-vals[lo]) * (pos-lo)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-tsv", required=True, help="Variant-level TSV (one row per variant)")
    ap.add_argument("--pair", required=True)
    ap.add_argument("--callable-bases-tsv", required=False,
                    help="TSV with at least columns: pair,callable_bases OR sample,callable_bases")
    ap.add_argument("--clone-af-col", default="CLONE_AF", help="Column containing clone AF")
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    in_path = Path(args.in_tsv)

    rows = []
    with in_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            rows.append(r)

    n_total = len(rows)
    n_snv = 0
    n_indel = 0
    n_ct = 0
    n_ga = 0
    n_clinvar = 0
    n_cosmic = 0
    n_protein_altering = 0
    afs = []

    protein_terms = {
        "missense_variant", "frameshift_variant", "stop_gained",
        "stop_lost", "start_lost", "splice_acceptor_variant",
        "splice_donor_variant", "inframe_insertion", "inframe_deletion",
        "protein_altering_variant"
    }

    for r in rows:
        ref = r.get("REF", "")
        alt = r.get("ALT", "")
        csq = (r.get("Consequence") or "").strip()
        clin = (r.get("ClinVar_CLNSIG") or ".").strip()
        cosmic_gs = (r.get("COSMIC_GS_GENE") or ".").strip()
        cosmic_ts = (r.get("COSMIC_TS_GENE") or ".").strip()

        # Variant type
        if len(ref) == 1 and len(alt) == 1 and "," not in alt:
            n_snv += 1
            sub = f"{ref}>{alt}"
            if sub == "C>T":
                n_ct += 1
            if sub == "G>A":
                n_ga += 1
        else:
            n_indel += 1

        # ClinVar/COSMIC hit flags
        if clin not in ("", ".", "NA"):
            n_clinvar += 1
        if (cosmic_gs not in ("", ".", "NA")) or (cosmic_ts not in ("", ".", "NA")):
            n_cosmic += 1

        # Consequence may be ampersand-separated
        csq_terms = set([x for x in csq.replace(",", "&").split("&") if x])
        if csq_terms & protein_terms:
            n_protein_altering += 1

        # AF
        af = parse_float(r.get(args.clone_af_col))
        if af is not None:
            afs.append(af)

    n_cbe_signature = n_ct + n_ga
    frac_cbe_among_snv = (n_cbe_signature / n_snv) if n_snv else None

    callable_bases = None
    if args.callable_bases_tsv:
        with open(args.callable_bases_tsv) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for r in reader:
                key = r.get("pair") or r.get("sample")
                if key == args.pair:
                    try:
                        callable_bases = int(float(r["callable_bases"]))
                    except Exception:
                        callable_bases = None
                    break

    callable_gb = (callable_bases / 1e9) if callable_bases else None
    snv_per_gb = (n_snv / callable_gb) if callable_gb else None
    indel_per_gb = (n_indel / callable_gb) if callable_gb else None
    cbe_per_gb = (n_cbe_signature / callable_gb) if callable_gb else None

    out = {
        "pair": args.pair,
        "n_total": n_total,
        "n_snv": n_snv,
        "n_indel": n_indel,
        "n_ct": n_ct,
        "n_ga": n_ga,
        "n_cbe_signature": n_cbe_signature,
        "frac_cbe_among_snv": frac_cbe_among_snv if frac_cbe_among_snv is not None else ".",
        "n_clinvar_hit": n_clinvar,
        "n_cosmic_hit": n_cosmic,
        "n_protein_altering": n_protein_altering,
        "vaf_n_nonmissing": len(afs),
        "vaf_mean": (statistics.mean(afs) if afs else "."),
        "vaf_median": (statistics.median(afs) if afs else "."),
        "vaf_p10": (quantile(afs, 0.10) if afs else "."),
        "vaf_p90": (quantile(afs, 0.90) if afs else "."),
        "callable_bases": callable_bases if callable_bases is not None else ".",
        "callable_Gb": callable_gb if callable_gb is not None else ".",
        "snv_per_callable_Gb": snv_per_gb if snv_per_gb is not None else ".",
        "indel_per_callable_Gb": indel_per_gb if indel_per_gb is not None else ".",
        "cbe_signature_per_callable_Gb": cbe_per_gb if cbe_per_gb is not None else ".",
    }

    out_path = Path(args.out_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(out)

if __name__ == "__main__":
    main()