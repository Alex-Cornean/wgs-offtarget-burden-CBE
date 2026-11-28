#!/usr/bin/env python3
"""
Build the cohort-level QC summary across all sequenced clones.

Reads the per-clone analysis tables and emits a single authoritative summary
(TSV + Markdown) using the manuscript clone labels.

Usage:
  python scripts/build_cohort_qc.py --outdir analysis/tables
"""
import argparse
import csv
import itertools
import os
import statistics as st
from collections import Counter

# manuscript label -> analysis pair directory/prefix
SAMPLES = {
    "DeamCtrl":   "DeamCtrl",
    "O2-sKO 1":   "O2-sKO_1",
    "O2-sKO 2":   "O2-sKO_2",
    "O2T2-dKO":   "O2T2-dKO",
    "O2T1T2-tKO": "O2T1T2-tKO",
}
ORDER = ["DeamCtrl", "O2-sKO 1", "O2-sKO 2", "O2T2-dKO", "O2T1T2-tKO"]
EDITOR = {
    "DeamCtrl": "evoBE4max (no on-target edit)",
    "O2-sKO 1": "evoBE4max",
    "O2-sKO 2": "evoBE4max",
    "O2T2-dKO": "evoBE4max",
    "O2T1T2-tKO": "CBE-T1.46",
}
GUIDES = {
    "DeamCtrl": "g1", "O2-sKO 1": "g1", "O2-sKO 2": "g1",
    "O2T2-dKO": "g1+g3", "O2T1T2-tKO": "g1+g2+g3",
}


def tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def key(r, c="chr"):
    return f"{r[c]}:{r['pos']}:{r['ref']}:{r['alt']}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", default="analysis/tables")
    ap.add_argument("--circlize", default="analysis/circlize_inputs")
    ap.add_argument("--outdir", default="analysis/tables")
    a = ap.parse_args()

    rows, varsets = {}, {}

    # per-clone C>T odds ratios (precomputed)
    orfile = os.path.join(a.tables, "odds_ratio_summary_all.tsv")
    ors = {r["label"]: r for r in tsv(orfile)} if os.path.exists(orfile) else {}
    ORKEY = {"DeamCtrl": "DeamCtrl", "O2-sKO 1": "O2-sKO_1", "O2-sKO 2": "O2-sKO_2",
             "O2T2-dKO": "O2T2-dKO", "O2T1T2-tKO": "O2T1T2-tKO"}

    # callable genome
    bg = {r["pair"]: r for r in tsv(os.path.join(a.tables, "burden_per_gb_all.tsv"))}

    for lab in ORDER:
        pair = SAMPLES[lab]
        cls = tsv(os.path.join(a.tables, f"{pair}.classified_with_depth.tsv"))
        varsets[lab] = {key(r) for r in cls}
        tiers = Counter(r["tier"] for r in cls)

        # clonality of the Tier 3 CBE background
        t3af = []
        for r in cls:
            if r["tier"] == "3":
                try:
                    t3af.append(float(r["tumor_AF"]))
                except (ValueError, KeyError):
                    pass
        clonal = 100 * sum(v >= 0.4 for v in t3af) / len(t3af) if t3af else float("nan")

        # functional impact from the coding table
        cod = tsv(os.path.join(a.tables, f"{pair}.coding_variants.tsv"))
        ik = next(c for c in cod[0] if c.upper() == "IMPACT")
        ck = next(c for c in cod[0] if c.upper() in ("CHROM", "CHR"))
        high = {f"{r[ck]}:{r['POS']}:{r['REF']}:{r['ALT']}"
                for r in cod if (r[ik] or "").upper() == "HIGH"}

        # trinucleotide composition of the C>T/G>A background
        tri = tsv(os.path.join(a.tables, f"{pair}.trinuc_context_summary.tsv"))
        tot = sum(int(r["count"]) for r in tri)
        agg = Counter()
        for r in tri:
            agg[r["trinuc_ref"][0]] += int(r["count"])

        # SV / CNV from the circlize inputs
        def count(fn, pred=lambda r: True):
            p = os.path.join(a.circlize, fn)
            return sum(1 for r in tsv(p) if pred(r)) if os.path.exists(p) else None

        sv = count(f"{pair}.sv_links.tsv")
        svx = count(f"{pair}.sv_links.tsv", lambda r: r["chr1"] != r["chr2"])
        cnv_auto = count(f"{pair}.cnv_segments.tsv",
                         lambda r: r["chr"] not in ("chrX", "chrY"))

        o = ors.get(ORKEY[lab], {})
        g = bg.get(pair, {})
        n_snv = int(o.get("total_snvs", 0))
        rows[lab] = {
            "clone": lab,
            "editor": EDITOR[lab],
            "guides_received": GUIDES[lab],
            "total_variants": len(cls),
            "snv": n_snv,
            "indel": len(cls) - n_snv,
            "ct_ga_pct_of_snv": o.get("ct_fraction", ""),
            "ct_odds_ratio": o.get("odds_ratio", ""),
            "ct_or_ci": f"{o.get('ci_lower','')}-{o.get('ci_upper','')}",
            "callable_Gb": g.get("callable_Gb", ""),
            "snv_per_callable_Gb": g.get("snv_per_Gb", ""),
            "tier1": tiers["1"], "tier2": tiers["2"],
            "tier3": tiers["3"], "tier4": tiers["4"],
            "high_impact": len(high),
            "tier3_clonal_pct": round(clonal, 1),
            "trinuc_TC_pct": round(100 * agg["T"] / tot, 1) if tot else "",
            "trinuc_CC_pct": round(100 * agg["C"] / tot, 1) if tot else "",
            "trinuc_AC_pct": round(100 * agg["A"] / tot, 1) if tot else "",
            "trinuc_GC_pct": round(100 * agg["G"] / tot, 1) if tot else "",
            "sv_links": sv, "sv_interchromosomal": svx,
            "cnv_autosomal_loss_segments": cnv_auto,
        }
        rows[lab]["_high"] = high

    # HIGH-impact unique per clone (within the full cohort)
    private = {}
    for lab in ORDER:
        others = set().union(*[rows[o]["_high"] for o in ORDER if o != lab])
        private[lab] = len(rows[lab]["_high"] - others)
    for lab in ORDER:
        rows[lab]["high_impact_clone_private"] = private[lab]
        del rows[lab]["_high"]

    os.makedirs(a.outdir, exist_ok=True)
    cols = list(rows[ORDER[0]].keys())
    out_tsv = os.path.join(a.outdir, "cohort_qc_summary.tsv")
    with open(out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for lab in ORDER:
            w.writerow(rows[lab])
    print(f"wrote {out_tsv}")

    # pairwise overlap matrix
    out_ov = os.path.join(a.outdir, "cohort_variant_overlap.tsv")
    with open(out_ov, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["clone_a", "clone_b", "shared_variants", "pct_of_smaller"])
        for x, y in itertools.combinations(ORDER, 2):
            s = len(varsets[x] & varsets[y])
            w.writerow([x, y, s, round(100 * s / min(len(varsets[x]), len(varsets[y])), 3)])
    print(f"wrote {out_ov}")

    # markdown rendering
    out_md = os.path.join(a.outdir, "cohort_qc_summary.md")
    with open(out_md, "w") as fh:
        fh.write("# Cohort QC summary\n\nAll five sequenced clones, each called against "
                 "the matched parental wild-type line.\n\n")
        fh.write("| " + " | ".join(cols) + " |\n")
        fh.write("|" + "---|" * len(cols) + "\n")
        for lab in ORDER:
            fh.write("| " + " | ".join(str(rows[lab][c]) for c in cols) + " |\n")
    print(f"wrote {out_md}")


if __name__ == "__main__":
    main()
