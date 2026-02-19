#!/usr/bin/env python3
import argparse
import sys
import re
from pathlib import Path

CANON_CHR = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
CANON_NOCHR = {str(i) for i in range(1, 23)} | {"X", "Y"}
VALID_BULGE_TYPES = {"X", "DNA", "RNA"}

def to_intish(x: str):
    """Accept '3', '3.0', '3.00' -> 3; else None."""
    try:
        fx = float(str(x))
        if abs(fx - round(fx)) < 1e-9:
            return int(round(fx))
        return None
    except Exception:
        return None

def normalize_chr(chrom: str, add_chr: str) -> str:
    chrom = chrom.strip()
    if add_chr == "never":
        return chrom
    if add_chr == "always":
        return chrom if chrom.startswith("chr") else "chr" + chrom
    # auto
    if chrom.startswith("chr"):
        return chrom
    if chrom in CANON_NOCHR:
        return "chr" + chrom
    return chrom

def parse_set(s: str):
    return {x.strip() for x in s.split(",") if x.strip()}

def detect_header(line: str):
    # Your header looks like "#Bulge type\tcrRNA\tDNA\tChromosome\tPosition..."
    l = line.lstrip("#").strip()
    cols = l.split("\t")
    cols_norm = [c.strip().lower() for c in cols]
    needed = {"bulge type", "crrna", "chromosome", "position", "direction", "mismatches", "bulge size"}
    if needed.issubset(set(cols_norm)):
        return {cols_norm[i]: i for i in range(len(cols_norm))}
    return None

def main():
    ap = argparse.ArgumentParser(description="Convert Cas-OFFinder output to BED (0-based). Supports bulge/mismatch filters.")
    ap.add_argument("--in", dest="infile", required=True)
    ap.add_argument("--out", dest="outfile", required=True)
    ap.add_argument("--label", default=None, help="BED name (col4). Default: use guide label if provided, else '.'")
    ap.add_argument("--site-len", type=int, default=None,
                    help="Interval length. Default: infer from crRNA length without '-' (often 23).")
    ap.add_argument("--pos-is-one-based", action="store_true",
                    help="If set, subtract 1 from Position before BED (only if your output is 1-based).")

    ap.add_argument("--add-chr", choices=["auto", "always", "never"], default="auto")
    ap.add_argument("--canonical-only", action="store_true")

    ap.add_argument("--max-mismatches", type=int, default=None)
    ap.add_argument("--min-mismatches", type=int, default=None)

    ap.add_argument("--bulge-types", default=None,
                    help="Comma-separated allowed bulge types: X,DNA,RNA. Example: 'X,DNA' excludes RNA bulges.")
    ap.add_argument("--max-bulge-size", type=int, default=None)
    ap.add_argument("--min-bulge-size", type=int, default=None)

    ap.add_argument("--debug-n", type=int, default=0, help="Print first N parsed records to stderr.")
    args = ap.parse_args()

    allowed_bulge_types = None
    if args.bulge_types is not None:
        allowed_bulge_types = parse_set(args.bulge_types)
        bad = allowed_bulge_types - VALID_BULGE_TYPES
        if bad:
            raise SystemExit(f"Invalid --bulge-types values: {bad}. Allowed: {sorted(VALID_BULGE_TYPES)}")

    infile = Path(args.infile)
    outfile = Path(args.outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    n_parsed = 0
    n_written = 0
    debug_left = args.debug_n

    header_map = None
    first_data_seen = False

    with infile.open() as fin, outfile.open("w") as fout:
        for raw in fin:
            line = raw.rstrip("\n")
            if not line.strip():
                continue

            # Detect header if present (even if it starts with '#')
            if header_map is None:
                hm = detect_header(line)
                if hm is not None:
                    header_map = hm
                    continue  # move on to data
            # Skip other comment lines
            if line.startswith("#"):
                continue

            parts = line.split("\t")
            # also allow whitespace-separated just in case
            if len(parts) == 1:
                parts = re.split(r"\s+", line)

            # ---- Parse record (header-aware first) ----
            if header_map is not None:
                try:
                    bulge_type = parts[header_map["bulge type"]]
                    crrna = parts[header_map["crrna"]]
                    chrom = parts[header_map["chromosome"]]
                    pos = parts[header_map["position"]]
                    strand = parts[header_map["direction"]]
                    mismatches = parts[header_map["mismatches"]]
                    bulge_size = parts[header_map["bulge size"]]
                except Exception:
                    continue
            else:
                # Fallback for non-headered files (best effort)
                # Try: bulge_type at col1, chrom at col4, pos at col5 etc (classic layout)
                if len(parts) < 6:
                    continue
                bulge_type = parts[1] if len(parts) > 1 else "X"
                crrna = parts[2] if len(parts) > 2 else ""
                chrom = parts[4]
                pos = parts[5]
                strand = parts[6] if len(parts) > 6 else "."
                mismatches = parts[7] if len(parts) > 7 else "0"
                bulge_size = parts[8] if len(parts) > 8 else "0"

            n_parsed += 1

            chrom = normalize_chr(chrom, args.add_chr)
            if args.canonical_only:
                if args.add_chr in ("auto", "always"):
                    if chrom not in CANON_CHR:
                        continue
                else:
                    if chrom not in CANON_CHR and chrom not in CANON_NOCHR:
                        continue

            # mismatch + bulge_size parsing (integer-ish)
            mm = to_intish(mismatches)
            bs = to_intish(bulge_size)

            # If user requested filters but we can't parse values, drop
            if (args.max_mismatches is not None or args.min_mismatches is not None) and mm is None:
                continue
            if (args.max_bulge_size is not None or args.min_bulge_size is not None) and bs is None:
                continue

            if mm is not None:
                if args.min_mismatches is not None and mm < args.min_mismatches:
                    continue
                if args.max_mismatches is not None and mm > args.max_mismatches:
                    continue

            if allowed_bulge_types is not None:
                if bulge_type not in allowed_bulge_types:
                    continue

            if bs is not None:
                if args.min_bulge_size is not None and bs < args.min_bulge_size:
                    continue
                if args.max_bulge_size is not None and bs > args.max_bulge_size:
                    continue

            pos_i = to_intish(pos)
            if pos_i is None:
                continue

            start = pos_i - 1 if args.pos_is_one_based else pos_i
            if start < 0:
                continue

            if args.site_len is not None:
                length = args.site_len
            else:
                # infer from crRNA; remove '-' bulge placeholders
                length = len((crrna or "").replace("-", "")) if crrna else 23
                if length <= 0:
                    length = 23
            end = start + max(1, length)

            name = args.label if args.label is not None else "."
            score = str(mm if mm is not None else 0)
            strand_out = strand if strand in ("+", "-") else "."

            fout.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand_out}\n")
            n_written += 1

            if debug_left > 0:
                print(f"DEBUG: {chrom}:{start}-{end} bulge={bulge_type} bs={bs} mm={mm} strand={strand_out}", file=sys.stderr)
                debug_left -= 1

    print(f"[casoffinder_to_bed] parsed {n_parsed} wrote {n_written} -> {outfile}", file=sys.stderr)

if __name__ == "__main__":
    main()
