#!/usr/bin/env python3
"""
Extract CNV segments from CNVKit *.call.cns files for circlize plotting.

CNVKit .cns format:
chromosome  start  end  gene  log2  depth  probes  weight  [cn  [call]]

Output format (TSV):
chr  start  end  call  log2  gene
"""

import argparse
import csv
from pathlib import Path


def parse_cns(cns_path: Path, call_threshold: float, loss_only: bool) -> list:
    """
    Parse CNVKit .cns file and filter segments.

    Args:
        cns_path: Path to .call.cns file
        call_threshold: log2 ratio threshold (e.g., -0.5 for loss, +0.5 for gain)
        loss_only: If True, only keep losses (log2 < call_threshold)

    Returns:
        List of dicts with keys: chr, start, end, call, log2, gene
    """
    segments = []

    with cns_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for row in reader:
            chrom = row["chromosome"]
            start = int(row["start"])
            end = int(row["end"])
            gene = row.get("gene", ".")
            log2_val = float(row["log2"])

            # Determine call
            # If 'call' column exists, use it; otherwise infer from log2
            if "call" in row and row["call"]:
                call_str = row["call"]
            else:
                # Infer from log2 threshold
                if log2_val < -abs(call_threshold):
                    call_str = "loss"
                elif log2_val > abs(call_threshold):
                    call_str = "gain"
                else:
                    call_str = "neutral"

            # Filter based on loss_only
            if loss_only:
                if call_str != "loss" and log2_val >= -abs(call_threshold):
                    continue
            else:
                # Keep all non-neutral
                if call_str == "neutral":
                    continue

            segments.append({
                "chr": chrom,
                "start": start,
                "end": end,
                "call": call_str,
                "log2": round(log2_val, 4),
                "gene": gene,
            })

    return segments


def main():
    ap = argparse.ArgumentParser(
        description="Extract CNV segments from CNVKit .call.cns for circlize plotting"
    )
    ap.add_argument(
        "--cns",
        required=True,
        type=Path,
        help="CNVKit .call.cns file",
    )
    ap.add_argument(
        "--out",
        required=True,
        type=Path,
        help="Output TSV path",
    )
    ap.add_argument(
        "--call-threshold",
        type=float,
        default=0.5,
        help="log2 ratio threshold for calling loss/gain (default: 0.5)",
    )
    ap.add_argument(
        "--loss-only",
        action="store_true",
        help="Only output loss segments (ignore gains)",
    )
    args = ap.parse_args()

    if not args.cns.exists():
        raise FileNotFoundError(f"CNS file not found: {args.cns}")

    print(f"Parsing CNVKit segments from {args.cns}")
    segments = parse_cns(args.cns, args.call_threshold, args.loss_only)

    print(f"Found {len(segments)} segments")
    if args.loss_only:
        print("  (loss only)")
    else:
        print("  (loss + gain)")

    # Write output
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as fh:
        fieldnames = ["chr", "start", "end", "call", "log2", "gene"]
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(segments)

    print(f"Wrote {len(segments)} segments to {args.out}")


if __name__ == "__main__":
    main()
