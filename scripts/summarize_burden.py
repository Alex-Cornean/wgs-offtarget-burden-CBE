#!/usr/bin/env python3
import pandas as pd

df = pd.read_csv("analysis/mutect2_variants_filtered.csv")

# explode multi-ALT for substitution counting
df2 = df.assign(alt=df["alt"].str.split(",")).explode("alt")

df2["sub"] = df2["ref"] + ">" + df2["alt"]
is_ct = (df2["sub"] == "C>T")

summary = (df2.groupby("pair")
           .agg(total_variants=("pos","count"),
                snvs=("is_snv","sum"),
                indels=("is_indel","sum"),
                c_to_t=("sub", lambda s: (s=="C>T").sum()))
           .reset_index())

summary["c_to_t_fraction_of_snvs"] = summary["c_to_t"] / summary["snvs"].replace(0, pd.NA)
summary.to_csv("analysis/burden_summary.csv", index=False)
print(summary)