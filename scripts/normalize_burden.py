#!/usr/bin/env python3
import argparse
import pandas as pd
from pathlib import Path

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--burden", default="analysis/burden_summary.csv")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--callable", required=True)
    ap.add_argument("--sample-map", default=None, help="Optional CSV with columns tumor_sample,mosdepth_sample")
    ap.add_argument("--out", default="analysis/burden_summary_normalized.csv")
    args = ap.parse_args()

    burden = pd.read_csv(args.burden)
    variants = pd.read_csv(args.variants)
    callable_df = pd.read_csv(args.callable)

    # pair -> tumor sample (from variant table)
    tumor_map = (variants.groupby("pair")["tumor_sample"]
                 .agg(lambda s: s.value_counts().index[0])
                 .reset_index()
                 .rename(columns={"tumor_sample": "tumor_sample"}))

    # optional mapping tumor_sample -> mosdepth_sample
    if args.sample_map:
        smap = pd.read_csv(args.sample_map)
        tumor_map = tumor_map.merge(smap, on="tumor_sample", how="left")
        tumor_map["callable_sample"] = tumor_map["mosdepth_sample"].fillna(tumor_map["tumor_sample"])
    else:
        tumor_map["callable_sample"] = tumor_map["tumor_sample"]

    merged = burden.merge(tumor_map[["pair","tumor_sample","callable_sample"]], on="pair", how="left").merge(
        callable_df[["sample","callable_bases"]],
        left_on="callable_sample", right_on="sample", how="left"
    )

    if merged["callable_bases"].isna().any():
        missing = merged[merged["callable_bases"].isna()][["pair","tumor_sample","callable_sample"]]
        raise SystemExit(
            "Missing callable bases for some pairs.\n"
            "Fix by adding analysis/sample_map.csv.\n\n"
            f"{missing.to_string(index=False)}"
        )

    gb = merged["callable_bases"] / 1e9
    merged["total_per_Gb"] = merged["total_variants"] / gb
    merged["snvs_per_Gb"] = merged["snvs"] / gb
    merged["indels_per_Gb"] = merged["indels"] / gb
    merged["c_to_t_per_Gb"] = merged["c_to_t"] / gb

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.out, index=False)
    print(merged)

if __name__ == "__main__":
    main()
