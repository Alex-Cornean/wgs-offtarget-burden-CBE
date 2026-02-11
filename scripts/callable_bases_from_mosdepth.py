#!/usr/bin/env python3
from pathlib import Path
import argparse
import pandas as pd
import re
from collections import defaultdict

def sum_callable_from_dist(path: Path, min_depth: int) -> tuple[int, int]:
    callable_bases = 0
    total_bases = 0
    with path.open() as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            depth_str, bases_str = re.split(r"\s+", line)[:2]
            depth = int(depth_str)
            bases = int(bases_str)
            total_bases += bases
            if depth >= min_depth:
                callable_bases += bases
    return callable_bases, total_bases

def parse_name(path: Path):
    # Expect: <sample>.(recal|md).mosdepth.global.dist.txt
    m = re.match(r"^(?P<sample>.+)\.(?P<stage>recal|md)\.mosdepth\.global\.dist\.txt$", path.name)
    if not m:
        return None, None
    return m.group("sample"), m.group("stage")

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--min-depth", type=int, default=15)
    ap.add_argument("--prefer", choices=["recal", "md"], default="recal",
                    help="Which mosdepth stage to use when both exist (default: recal)")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    files = sorted(outdir.rglob("*.mosdepth.global.dist.txt"))
    if not files:
        raise SystemExit(f"No *.mosdepth.global.dist.txt found under {outdir}")

    # Group by biological sample, choose preferred stage
    by_sample = defaultdict(dict)  # sample -> {stage: path}
    for p in files:
        sample, stage = parse_name(p)
        if sample and stage:
            by_sample[sample][stage] = p

    if not by_sample:
        raise SystemExit("Found mosdepth dist files, but none matched expected naming with .md or .recal.")

    rows = []
    for sample, stages in sorted(by_sample.items()):
        stage = args.prefer if args.prefer in stages else ("md" if "md" in stages else next(iter(stages)))
        path = stages[stage]
        callable_bases, total_bases = sum_callable_from_dist(path, args.min_depth)
        rows.append({
            "sample": sample,
            "stage": stage,
            "min_depth": args.min_depth,
            "callable_bases": callable_bases,
            "total_bases": total_bases,
            "callable_fraction": (callable_bases / total_bases) if total_bases else None,
            "source": str(path),
        })

    df = pd.DataFrame(rows)
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)
    print(df)

if __name__ == "__main__":
    main()
