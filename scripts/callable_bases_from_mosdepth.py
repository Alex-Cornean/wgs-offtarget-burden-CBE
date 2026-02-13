#!/usr/bin/env python3
from pathlib import Path
import argparse
import pandas as pd
import re
from collections import defaultdict

CANONICAL = set([f"chr{i}" for i in range(1,23)] + ["chrX","chrY"])
CANONICAL_NOCHR = set([str(i) for i in range(1,23)] + ["X","Y"])

def load_chrom_sizes(path: Path) -> dict:
    sizes = {}
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            chrom, length = re.split(r"\s+", line)[:2]
            sizes[chrom] = int(length)
    if not sizes:
        raise SystemExit(f"No chrom sizes read from {path}")
    return sizes

def parse_name(path: Path):
    # <sample>.(recal|md).mosdepth.global.dist.txt
    m = re.match(r"^(?P<sample>.+)\.(?P<stage>recal|md)\.mosdepth\.global\.dist\.txt$", path.name)
    if not m:
        return None, None
    return m.group("sample"), m.group("stage")

def callable_from_fraction_dist(dist_path: Path, chrom_sizes: dict, min_depth: int, canonical_only: bool=True):
    # Expected format: chrom  depth  fraction
    # fraction = proportion of bases with depth >= depth (cumulative)
    frac_at = defaultdict(dict)  # chrom -> depth -> frac

    with dist_path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = re.split(r"\s+", line)
            if len(parts) < 3:
                continue
            chrom = parts[0]
            if not parts[1].isdigit():
                continue
            depth = int(parts[1])
            try:
                frac = float(parts[2])
            except ValueError:
                continue
            frac_at[chrom][depth] = frac

    # Decide canonical matching with/without chr prefix
    def is_canonical(ch):
        if ch in CANONICAL: return True
        if ch in CANONICAL_NOCHR: return True
        return False

    total_bases = 0
    callable_bases = 0

    for chrom, length in chrom_sizes.items():
        if canonical_only and not is_canonical(chrom):
            continue

        # Try exact chrom name match first, then try adding/removing 'chr'
        dmap = frac_at.get(chrom)
        if dmap is None:
            alt = chrom[3:] if chrom.startswith("chr") else "chr" + chrom
            dmap = frac_at.get(alt, {})

        frac = dmap.get(min_depth, 0.0)  # if min_depth not present, treat as 0
        total_bases += length
        callable_bases += int(round(frac * length))

    callable_fraction = (callable_bases / total_bases) if total_bases else None
    return callable_bases, total_bases, callable_fraction

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--chrom-sizes", required=True, help="TSV: chrom<TAB>length (e.g. resources/GRCh38.chrom.sizes)")
    ap.add_argument("--min-depth", type=int, default=15)
    ap.add_argument("--prefer", choices=["recal", "md"], default="recal")
    ap.add_argument("--canonical-only", action="store_true", default=True)
    ap.add_argument("--all-contigs", dest="canonical_only", action="store_false")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    chrom_sizes = load_chrom_sizes(Path(args.chrom_sizes))

    files = sorted(outdir.rglob("*.mosdepth.global.dist.txt"))
    if not files:
        raise SystemExit(f"No *.mosdepth.global.dist.txt found under {outdir}")

    by_sample = defaultdict(dict)
    for p in files:
        sample, stage = parse_name(p)
        if sample and stage:
            by_sample[sample][stage] = p

    rows = []
    for sample, stages in sorted(by_sample.items()):
        stage = args.prefer if args.prefer in stages else ("md" if "md" in stages else next(iter(stages)))
        path = stages[stage]
        callable_bases, total_bases, callable_fraction = callable_from_fraction_dist(
            path, chrom_sizes, args.min_depth, canonical_only=args.canonical_only
        )
        rows.append({
            "sample": sample,
            "stage": stage,
            "min_depth": args.min_depth,
            "callable_bases": callable_bases,
            "total_bases": total_bases,
            "callable_fraction": callable_fraction,
            "source": str(path),
        })

    df = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(df)

if __name__ == "__main__":
    main()
