#!/usr/bin/env python3
import argparse, glob, os, yaml
import pandas as pd
from cyvcf2 import VCF
import os
import re
from pathlib import Path

def split_pair(pair: str):
    """Split '<tumor>_vs_<normal>' into (tumor, normal)."""
    if "_vs_" not in pair:
        return None, None
    return pair.split("_vs_", 1)

def resolve_vcf_sample(vcf_samples, simple_name: str):
    """
    Map a 'simple' sample name (e.g. '240702-hiPSC-wt') to an actual VCF sample ID
    (e.g. 'P1_240702-hiPSC-wt').

    Strategy:
      - exact match
      - suffix match: *_<simple_name>
    """
    if simple_name in vcf_samples:
        return simple_name

    hits = [s for s in vcf_samples if s.endswith("_" + simple_name)]
    if len(hits) == 1:
        return hits[0]
    if len(hits) > 1:
        # pick the most specific (usually the longest)
        return sorted(hits, key=len, reverse=True)[0]

    return None

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf_glob", required=True, help='e.g. "results_smoke_mutect2/**/filtered*Mutect2*.vcf.gz"')
    ap.add_argument("--filters_yml", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.filters_yml))
    rows = []

    for path in sorted(glob.glob(args.vcf_glob, recursive=True)):
        v = VCF(path)

        # Pair name is typically the parent directory name
        pair = Path(path).parent.name
        tumor_simple, normal_simple = split_pair(pair)

        if tumor_simple is None or normal_simple is None:
            raise SystemExit(f"Expected pair name like '<tumor>_vs_<normal>', got: {pair}")

        # Resolve to actual VCF sample IDs
        tumor = resolve_vcf_sample(v.samples, tumor_simple)
        normal = resolve_vcf_sample(v.samples, normal_simple)

        if tumor is None:
            raise SystemExit(f"Could not resolve tumor sample for pair={pair}. VCF samples={v.samples}")
        if normal is None:
            raise SystemExit(f"Could not resolve normal sample for pair={pair}. VCF samples={v.samples}")

        # Indices
        t_idx = v.samples.index(tumor)
        n_idx = v.samples.index(normal)  # not used yet, but useful later

        for var in v:
            if cfg.get("require_filter") and var.FILTER not in (None, "PASS"):
                continue

            chrom, pos, ref = var.CHROM, var.POS, var.REF
            alts = var.ALT

            dp = var.format("DP")
            ad = var.format("AD")
            af = var.format("AF")

            t_dp = int(dp[t_idx][0]) if dp is not None else None
            t_ad_ref, t_ad_alt = None, None
            if ad is not None:
                t_ad_ref = int(ad[t_idx][0])
                t_ad_alt = int(ad[t_idx][1]) if ad[t_idx].shape[0] > 1 else None

            # apply thresholds if available
            if cfg.get("min_dp") and t_dp is not None and t_dp < cfg["min_dp"]:
                continue
            if cfg.get("min_alt_depth") and t_ad_alt is not None and t_ad_alt < cfg["min_alt_depth"]:
                continue

            is_snv = (len(ref) == 1 and all(len(a) == 1 for a in alts))
            is_indel = any(len(a) != len(ref) for a in alts)

            rows.append({
                "pair": pair,
                "tumor_simple": tumor_simple,
                "normal_simple": normal_simple,
                "tumor_sample": tumor,
                "normal_sample": normal,

                "chrom": chrom,
                "pos": pos,
                "ref": ref,
                "alt": ",".join(alts),
                "filter": var.FILTER or "PASS",

                "tumor_dp": t_dp,
                "tumor_ad_ref": t_ad_ref,
                "tumor_ad_alt": t_ad_alt,

                "is_snv": is_snv,
                "is_indel": is_indel,
            })

    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)

if __name__ == "__main__":
    main()