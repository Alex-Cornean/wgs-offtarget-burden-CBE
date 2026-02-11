#!/usr/bin/env python3
import argparse, glob, os, yaml
import pandas as pd
from cyvcf2 import VCF

def pick_tumor_sample(vcf):
    # For tumor/normal VCFs, you usually have 2 samples; tumor is often second, but don't assume blindly.
    # We'll pick the sample with higher median ALT depth on the fly later; for now pick last.
    return vcf.samples[-1]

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
        tumor = pick_tumor_sample(v)
        pair = os.path.basename(os.path.dirname(path))

        for var in v:
            if cfg.get("require_filter") and var.FILTER not in (None, "PASS"):
                continue

            # Basic fields
            chrom, pos, ref = var.CHROM, var.POS, var.REF
            alts = var.ALT

            # FORMAT fields (may be missing depending on settings)
            dp = var.format("DP")
            ad = var.format("AD")
            af = var.format("AF")

            # pick tumor index
            t_idx = v.samples.index(tumor)

            t_dp = int(dp[t_idx][0]) if dp is not None else None
            t_ad_ref, t_ad_alt = None, None
            if ad is not None:
                # AD usually is [ref, alt] (may be multi-ALT)
                t_ad_ref = int(ad[t_idx][0])
                t_ad_alt = int(ad[t_idx][1]) if ad[t_idx].shape[0] > 1 else None

            # apply depth thresholds if available
            if cfg.get("min_dp") and t_dp is not None and t_dp < cfg["min_dp"]:
                continue
            if cfg.get("min_alt_depth") and t_ad_alt is not None and t_ad_alt < cfg["min_alt_depth"]:
                continue

            # classify variant
            is_snv = (len(ref) == 1 and all(len(a) == 1 for a in alts))
            is_indel = any(len(a) != len(ref) for a in alts)

            rows.append({
                "pair": pair,
                "tumor_sample": tumor,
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