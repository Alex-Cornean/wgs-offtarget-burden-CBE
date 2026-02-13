#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser(description="Plot burden summaries (counts or per-Gb).")
    ap.add_argument("--infile", required=True, help="CSV like analysis/burden_summary_normalized_dp1.csv or analysis/burden_summary.csv")
    ap.add_argument("--outdir", default="analysis/plots")
    ap.add_argument("--label-col", default="pair", help="Column to use for x-axis labels")
    ap.add_argument("--mode", choices=["per_gb", "counts"], default="per_gb",
                    help="Use per-Gb columns (per_gb) or raw count columns (counts)")
    args = ap.parse_args()

    df = pd.read_csv(args.infile)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    labels = df[args.label_col].astype(str).tolist()
    x = list(range(len(labels)))

    if args.mode == "per_gb":
        snv_col = "snvs_per_Gb"
        indel_col = "indels_per_Gb"
        ct_col = "c_to_t_per_Gb"
        ylab_burden = "Variants per callable Gb"
        ylab_ct = "C→T SNVs per callable Gb"
    else:
        snv_col = "snvs"
        indel_col = "indels"
        ct_col = "c_to_t"
        ylab_burden = "Variant counts"
        ylab_ct = "C→T SNV counts"

    # 1) Stacked SNVs + indels
    plt.figure()
    plt.bar(x, df[snv_col], label="SNVs")
    plt.bar(x, df[indel_col], bottom=df[snv_col], label="Indels")
    plt.xticks(x, labels, rotation=45, ha="right")
    plt.ylabel(ylab_burden)
    plt.title("Mutation burden")
    plt.legend()
    plt.tight_layout()
    plt.savefig(outdir / f"burden_stacked_{args.mode}.png", dpi=200)
    plt.close()

    # 2) C->T fraction of SNVs (works for both modes)
    if "c_to_t_fraction_of_snvs" in df.columns:
        plt.figure()
        plt.bar(x, df["c_to_t_fraction_of_snvs"])
        plt.xticks(x, labels, rotation=45, ha="right")
        plt.ylabel("C→T / SNVs")
        plt.title("C→T fraction among SNVs")
        plt.tight_layout()
        plt.savefig(outdir / "ct_fraction.png", dpi=200)
        plt.close()

    # 3) C->T burden (per_Gb or counts)
    if ct_col in df.columns:
        plt.figure()
        plt.bar(x, df[ct_col])
        plt.xticks(x, labels, rotation=45, ha="right")
        plt.ylabel(ylab_ct)
        plt.title("C→T burden")
        plt.tight_layout()
        plt.savefig(outdir / f"ct_burden_{args.mode}.png", dpi=200)
        plt.close()

    print(f"Wrote plots to: {outdir}")

if __name__ == "__main__":
    main()
