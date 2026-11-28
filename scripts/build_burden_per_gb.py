#!/usr/bin/env python3
"""
Build a per-callable-Gb burden supplementary table from Kim-filtered counts.

The manuscript's primary burden metric is the raw Kim-filtered count from each
pair's <PAIR>.qc_summary.tsv (total_somatic_snv, total_somatic_indel,
cbe_signature_count). This script normalizes those counts by the pair's callable
genome size (callable_bases_dp15.tsv) to produce a per-Gb supplementary table.

IMPORTANT: This deliberately uses the *Kim-filtered* counts from qc_summary.tsv,
NOT the unfiltered counts in <PAIR>.burden_summary.tsv (build_burden_summary.py
counts every row of the annotated table, which on full-depth data includes all
non-PASS / low-depth / germline-leak Mutect2 calls and is not a somatic burden).

Inputs:
  --qc-dir         Directory containing <PAIR>.qc_summary.tsv files (default: analysis/tables)
  --callable-tsv   Pair-keyed callable bases TSV (default: analysis/tables/callable_bases_dp15.tsv)
  --pairs          Optional explicit list of pairs; default = all *.qc_summary.tsv found
  --out            Output combined TSV

Output columns:
  pair, callable_Gb, snv, indel, cbe_signature,
  snv_per_Gb, indel_per_Gb, cbe_signature_per_Gb
"""

import argparse
import csv
from pathlib import Path


def read_tsv_rows(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_callable(path):
    """pair -> callable_bases (int)."""
    cb = {}
    for r in read_tsv_rows(path):
        try:
            cb[r["pair"]] = int(float(r["callable_bases"]))
        except (KeyError, ValueError, TypeError):
            continue
    return cb


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--qc-dir", default="analysis/tables")
    ap.add_argument("--callable-tsv", default="analysis/tables/callable_bases_dp15.tsv")
    ap.add_argument("--pairs", nargs="*", default=None,
                    help="Explicit pair list; default = all *.qc_summary.tsv in --qc-dir")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    qc_dir = Path(args.qc_dir)
    callable_bases = load_callable(args.callable_tsv)

    if args.pairs:
        qc_files = [(p, qc_dir / f"{p}.qc_summary.tsv") for p in args.pairs]
    else:
        qc_files = [(f.name[: -len(".qc_summary.tsv")], f)
                    for f in sorted(qc_dir.glob("*.qc_summary.tsv"))]

    out_rows = []
    for pair, qc_path in qc_files:
        if not qc_path.exists():
            print(f"WARNING: {qc_path} not found, skipping {pair}")
            continue
        qc = read_tsv_rows(qc_path)[0]
        snv = int(qc["total_somatic_snv"])
        indel = int(qc["total_somatic_indel"])
        cbe = int(qc["cbe_signature_count"])

        cb = callable_bases.get(pair)
        if not cb:
            print(f"WARNING: no callable_bases for {pair} "
                  f"(add it to {args.callable_tsv}); per-Gb left blank")
            gb = None
        else:
            gb = cb / 1e9

        def per_gb(n):
            return round(n / gb, 2) if gb else "."

        out_rows.append({
            "pair": pair,
            "callable_Gb": round(gb, 4) if gb else ".",
            "snv": snv,
            "indel": indel,
            "cbe_signature": cbe,
            "snv_per_Gb": per_gb(snv),
            "indel_per_Gb": per_gb(indel),
            "cbe_signature_per_Gb": per_gb(cbe),
        })

    cols = ["pair", "callable_Gb", "snv", "indel", "cbe_signature",
            "snv_per_Gb", "indel_per_Gb", "cbe_signature_per_Gb"]
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(out_rows)

    print(f"Wrote {len(out_rows)} pairs to {args.out}")
    for r in out_rows:
        print(f"  {r['pair']}: {r['snv']} SNV, {r['indel']} indel, "
              f"{r['cbe_signature']} CBE / {r['callable_Gb']} Gb "
              f"-> {r['snv_per_Gb']} SNV/Gb")


if __name__ == "__main__":
    main()
