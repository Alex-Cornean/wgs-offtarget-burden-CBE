# WGS off-target burden workflow (CBE-focused)

This repository provides a reproducible wrapper around the nf-core/sarek pipeline to compare somatic-like SNVs/indels between genome-edited clones (tumor) and matched control (normal), with downstream summaries focused on C→T mutations and small indels.

## Pipeline version (pinned)
This workflow uses **nf-core/sarek v3.7.1** (pinned via `-r 3.7.1`) -> Mutect2 tumor/normal

## Requirements
- Nextflow
- Docker (local) OR Apptainer/Singularity (HPC)
- Java (required by Nextflow)

## Repository structure
- `samplesheets/` Sample sheet templates/examples (do not commit sensitive real sample sheets in public repos)
- `params/` Parameter files passed via `-params-file`
- `conf/` Nextflow config files for compute/resources (passed via `-c`)
- `scripts/` Post-processing scripts (mutation burden, spectra, plots)
- `resources/` Optional resource files (e.g., Cas-OFFinder inputs, masks)
- `tests/` Min


## Running --tools that are relevant for the C->T and indel analysis of KO clones vs controls
#### We care about:
- somatic-ish SNVs/indels between clone and control (especially C→T)
- maybe indels
- optionally CNVs/SVs if you want to be thorough

From Sarek’s own tool categories, the relevant ones are: Mutect2 / Strelka (small variants), Manta (SVs + indel candidates), CNVKit (CNVs), VEP (annotation).

#### Explainers on the tools:
- mutect2 (core SNVs + small indels)
- vep (optional but useful for tables/plots)
- manta (SVs and indel support; also useful if you later want Circos-ish plots)
- joint_mutect2 (Sarek supports running Mutect2 in a joint mode across multiple tumor samples from the same patient (with a single normal). That can help with consistent calls across clones)
- cnvkit (only if you actually care about CNVs)

--tools mutect2,manta,cnvkit,vep, joint_mutect2



# WGS off-target burden workflow (base editing focused)

This repository contains a reproducible wrapper around `nf-core/sarek` for comparing genome-edited clones against matched control samples using a tumor/normal somatic calling setup (Mutect2). The downstream goal is to quantify unwanted edits (e.g., C→T for CBEs and small indels) and produce publication-ready summary tables/plots.

This repo is designed to:
- Run quickly on a **downsampled** dataset for workflow development and plotting
- Scale to full WGS and multiple samples on an HPC cluster later

## Pipeline version (pinned)

This workflow pins:
- **nf-core/sarek v3.7.1** (run with `-r 3.7.1`)

Pinning the pipeline version is required for reproducibility.

---

## Repository structure

- `samplesheets/`  
  Templates + example samplesheets. **Do not commit real sample sheets** with sensitive IDs or local file paths in public repos.

- `params/`  
  YAML param files passed via `-params-file`.

- `conf/`  
  Nextflow config for local resource limits and concurrency.

- `scripts/`  
  Downstream analysis scripts (VCF → tables, burden summary, plots).

- `resources/`  
  External resources (e.g., gnomAD AF-only VCF, PoN VCF). **Not committed.**

- `analysis/`  
  Derived tables and figures produced from pipeline outputs. (Small outputs may be committed.)

- `results_*` and `work/`  
  Nextflow outputs and intermediate files. **Not committed.**

---

## Requirements (local Mac)

### Core
- Nextflow
- Docker Desktop (for `-profile docker`)
- Java (required by Nextflow)

### Handy shell tools used during setup
Installed via Homebrew:

```bash
brew install seqtk htslib bcftools
```

## Notes:
- seqtk is used for FASTQ downsampling
- htslib provides bgzip and tabix (required to compress/index VCFs)
- bcftools is used for quick VCF sanity checks (optional but recommended)
- Docker Desktop recommended settings (macOS):
* CPUs: as many as available (up to 16 logical on an 8-core i9)
* Memory: 20–28 GB (leave some for macOS)


## External files to download (Mutect2 best practice)
Mutect2 can run without these, but filtering quality is improved with:
1. germline resource VCF (AF-only gnomAD, hg38)
2. panel of normals (PoN, hg38)

Recommended download location: GATK best-practices public bucket (hg38 somatic resources).

Download with curl into resources/gatk_somatic_hg38/:

```bash

mkdir -p resources/gatk_somatic_hg38
cd resources/gatk_somatic_hg38

# Germline resource (AF-only gnomAD, hg38)
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz.tbi

# Public PoN (hg38)
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz.tbi
```


Important: VCFs MUST be .vcf.gz + .tbi
Sarek validates these file names and will fail if you pass plain .vcf.
If macOS Finder “helpfully” unzipped the file and you only have .vcf, re-compress + index:
```bash
brew install htslib

bgzip -f af-only-gnomad.hg38.vcf
tabix -f -p vcf af-only-gnomad.hg38.vcf.gz

bgzip -f 1000g_pon.hg38.vcf
tabix -f -p vcf 1000g_pon.hg38.vcf.gz
```


## Configuration used for local runs
conf/base.config (laptop-friendly limits)

Example config used on a 16-thread Mac laptop to avoid over-requesting CPUs:

```groovy
process {
  executor = 'local'
  maxForks = 2

  resourceLimits = [
    cpus: 16,
    memory: 20.GB,
    time: 240.h
  ]

  // Avoid BWA requesting 24 threads on a 16-thread laptop
  withName: /.*BWAMEM1_MEM.*/ {
    cpus = 16
  }
}
```

## Samplesheets
Sarek expects a CSV with (at minimum): patient,sex,status,sample,lane,fastq_1,fastq_2.
- status=0 = normal/control
- status=1 = tumor/edited clone

Example (tumor/normal Mutect2 run):
```csv 
patient,sex,status,sample,lane,fastq_1,fastq_2
P1,XX,0,CONTROL,L1,/abs/path/CONTROL_R1.fastq.gz,/abs/path/CONTROL_R2.fastq.gz
P1,XX,1,CLONE1,L1,/abs/path/CLONE1_R1.fastq.gz,/abs/path/CLONE1_R2.fastq.gz
```


# Stage 0: sanity check that Sarek runs at all (test profile)
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile test,docker --outdir results_test
```

# Stage 1: smoke test on downsampled real data (mpileup)
This stage was used for quick “plumbing validation” (read QC + alignment + basic variant calling).
We do NOT commit mpileup results in this repo.

### 1. Downsample FASTQs with seqtk
Example: 2,000,000 read pairs (adjust as needed):
```bash
mkdir -p scratch/subsampled

seqtk sample -s100 /path/to/CONTROL_R1.fastq.gz 2000000 | gzip > scratch/subsampled/CONTROL_R1.sub.fastq.gz
seqtk sample -s100 /path/to/CONTROL_R2.fastq.gz 2000000 | gzip > scratch/subsampled/CONTROL_R2.sub.fastq.gz

seqtk sample -s100 /path/to/CLONE1_R1.fastq.gz 2000000 | gzip > scratch/subsampled/CLONE1_R1.sub.fastq.gz
seqtk sample -s100 /path/to/CLONE1_R2.fastq.gz 2000000 | gzip > scratch/subsampled/CLONE1_R2.sub.fastq.gz
```
### 2. Create a smoke samplesheet
samplesheets/smoke.csv:
```csv
patient,sex,status,sample,lane,fastq_1,fastq_2
P1,XX,0,CONTROL,L1,/ABS/PATH/scratch/subsampled/CONTROL_R1.sub.fastq.gz,/ABS/PATH/scratch/subsampled/CONTROL_R2.sub.fastq.gz
P1,XX,1,CLONE1,L1,/ABS/PATH/scratch/subsampled/CLONE1_R1.sub.fastq.gz,/ABS/PATH/scratch/subsampled/CLONE1_R2.sub.fastq.gz
```

### 3. Minimal params for mpileup smoke test
params/sarek_smoke_mpileup.yml:

```yaml
input: "samplesheets/smoke.csv"
outdir: "results_smoke_mpileup"
genome: "GATK.GRCh38"
tools: "mpileup"
```

### 4. Run
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_smoke_mpileup.yml \
  -resume
```


# Stage 2: Mutect2 tumor-normal run (Kim et al.-style)
Kim et al. 2025, Experimental and Molecular Medicine
https://doi.org/10.1038/s12276-025-01422-3 

This is the main workflow stage used for clone vs control somatic-like calls.

### Params file
params/sarek_smoke_mutect2.yml:
```yaml
input: "samplesheets/smoke.csv"
outdir: "results_smoke_mutect2"
genome: "GATK.GRCh38"
tools: "mutect2"

# Mutect2 best-practice resources (recommended)
germline_resource: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz"
germline_resource_tbi: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz.tbi"

pon: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz"
pon_tbi: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz.tbi"
```

### Run
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_smoke_mutect2.yml \
  -resume
```


# Stage 3: Mutect2 tumor-normal + Manta + CNVkit run (Kim et al.-style)
Kim et al. 2025, Experimental and Molecular Medicine
https://doi.org/10.1038/s12276-025-01422-3 

### Params file
`params/sarek_smoke_kim_circos.yml`:

```yaml
input: "samplesheets/smoke.csv"
outdir: "results_smoke_kim"
genome: "GATK.GRCh38"

# Core callers needed for Kim-like Circos layers
tools: "mutect2,manta,cnvkit"

# Recommended Mutect2 resources
germline_resource: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz"
germline_resource_tbi: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz.tbi"
pon: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz"
pon_tbi: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz.tbi"
```

Notes:
- **Manta** outputs SV VCFs (somatic + diploid).
- **CNVKit** outputs segments like `*.call.cns` which we’ll convert to a Circos track.
- CNVKit is configurable and often benefits from a background reference (especially for capture data). Sarek explains the rationale.

### Run
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_smoke_kim_circos.yml \
  -resume
```


# Stage 4: downstream analysis (local) - ongoing
### Find filtered Mutect2 VCFs 
```bash
OUTDIR="results_smoke_mutect2"
find "$OUTDIR" -type f -name "*filtered*.vcf.gz" | sort
```

### Optional quick sanity checks (requires bcftools)
Set VCF to one of the filtered VCF paths:
```bash
VCF="/path/to/filtered.vcf.gz"

# Total PASS variants
bcftools view -f PASS -H "$VCF" | wc -l

# PASS SNVs
bcftools view -f PASS -v snps -H "$VCF" | wc -l

# PASS indels
bcftools view -f PASS -v indels -H "$VCF" | wc -l
```

### Mutect2 deliverables
- markduplicates.csv / markduplicates_no_table.csv:
Paths to BAM/CRAM + metrics after duplicate marking. Useful for QC and if you want to resume pipeline steps later. Not your main downstream input.

- recalibrated.csv:
Paths to recalibrated BAM/CRAM (after BQSR). Also QC/resume-friendly.

- variantcalled.csv: ✅
This is the money. It lists the variant calling outputs and where they live. This is what you use to locate Mutect2 VCFs without guessing.

--> Inspect variantcalled.csv

Run:
```bash
OUTDIR="results_smoke_mutect2"
column -t -s, "$OUTDIR/csv/variantcalled.csv" | sed -n '1,80p'
```
Should print something like this: results_smoke_mutect2/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered.vcf.gz


### Create an “analysis” layer in your repo (clean separation)
Add these folders (and commit them):
```bash
mkdir -p analysis data_external envs
touch analysis/.gitkeep data_external/.gitkeep
```

Concept:
- results_* = pipeline outputs (NOT tracked by git)
- analysis/ = derived tables/plots you can track (small)
- data_external/ = where you store references/resources (gnomAD AF-only, PoN, etc.), also NOT tracked by git

Update .gitignore to exclude the big stuff:
```bash
results*/
work/
data_external/
```

### Install the minimum tooling for downstream (local)
You’ll want one reliable way to parse VCFs and make plots.

Option A: Homebrew tools (simple)
```bash
brew install bcftools htslib
```

Option B: Python-only (portable, good for plotting)
Make a conda env (envs/analysis.yml) and commit it:
``` yaml
name: wgs-offtarget
channels: [conda-forge, bioconda]
dependencies:
  - python=3.11
  - pandas
  - pyyaml
  - cyvcf2
  - matplotlib
```

Then:
```bash
conda install -n base -c conda-forge mamba
```

```bash
mamba env create -f envs/analysis.yml
eval "$(mamba shell hook --shell zsh)"
mamba activate wgs-offtarget
```

(Using cyvcf2 avoids depending on bcftools for basic parsing.)


## 1. Define your “paper filters” in a config file (don’t hardcode)

Create analysis/filters.yml (commit this):
``` yaml
# high-confidence subset (your paper-style thresholds)
require_filter: "PASS"
min_dp: 15
min_alt_depth: 5

# what you care about
count_substitutions: ["C>T"]
count_indels: true
```

## 2. Generate a clean per-variant table from Mutect2 VCFs

Create scripts/mutect2_vcf_to_table.py (commit). This will:
- read each filtered Mutect2 VCF
- pull tumor sample FORMAT fields (DP, AD, AF if present)
- output a TSV/CSV per pair and a combined table

Skeleton you can actually use:
```python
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
```

Run it:
```bash
python scripts/mutect2_vcf_to_table.py \
  --vcf_glob "results_smoke_mutect2/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.vcf.gz" \
  --filters_yml analysis/filters.yml \
  --out analysis/mutect2_variants_filtered.csv
```
Note: replace results_smoke_mutect2/** etc. with correct path.
or try this `--vcf_glob "results_smoke_mutect2/**/filtered*Mutect2*.vcf.gz" \`


## 3. Make the key summary table you actually care about
Now compute per-pair metrics:
- total PASS variants (after your DP/ALT filters)
- SNVs
- indels
- C→T SNVs
- C→T fraction

Add scripts/summarize_burden.py:
```python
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
```

Run:
```bash
python scripts/summarize_burden.py
```

## 4. Normalize by callable genome

***What “callable” should mean:***
For off-target burden, the defensible definition is:
- **callable bases in the edited clone** with depth ≥ your threshold (paper used DP≥15)
- optionally also require the control to have some minimum depth (to avoid “somatic” calls that are just “control had no coverage”)

For now, do the simple/standard version:
- callable = bases in tumor/edited sample with depth ≥ 15

***Where to get callable bases from Sarek output***
Sarek runs `mosdepth`, and mosdepth produces a file like:
- `*.mosdepth.global.dist.txt`

That file is a depth histogram: **depth → number of bases** at that depth. Summing bases at depth ≥ 15 gives callable bases.

### Locate the mosdepth dist files
```bash
OUTDIR="results_smoke_mutect2"
find "$OUTDIR" -type f -name "*.mosdepth.global.dist.txt" | sort
```
=> Use `recal.mosdepth.global.dist.txt` by default, because it corresponds to the BAM/CRAM that variant calling is typically run on (post-BQSR). It also keeps your bookkeeping consistent with recalibrated.csv.

### Create a chromosome sizes file (once)
First, try to find an existing `.fai` (FASTA index) from your run:
```bash
find . -name "*.fai" | grep -E "GRCh38|assembly38|Homo_sapiens" | head -n 20
```

If you find something like Homo_sapiens_assembly38.fasta.fai, create chrom sizes:
```bash
mkdir -p resources
cut -f1,2 /path/to/Homo_sapiens_assembly38.fasta.fai > resources/GRCh38.chrom.sizes
```

### Add a script to compute callable bases
Create `scripts/callable_bases_from_mosdepth.py`:

```python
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
```

Run it (recommended: use recal) with --min-depth 15 (DP ≥ 15) for real data / paper thresholds:
```bash
python scripts/callable_bases_from_mosdepth.py \
  --outdir results_smoke_mutect2 \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --min-depth 15 \
  --prefer recal \
  --out analysis/callable_bases_dp15.csv
```

Run it (recommended: use recal) with --min-depth 1 (DP ≥ 1) for development/testing:
```bash
python scripts/callable_bases_from_mosdepth.py \
  --outdir results_smoke_mutect2 \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --min-depth 1 \
  --prefer recal \
  --out analysis/callable_bases_dp1.csv
```

### Make sure sample names match
Your burden table uses pair and tumor_sample (from the VCF). The callable table uses the ***mosdepth prefix sample name***. Those may not be identical.

Quick check:
```bash
python - <<'PY'
import pandas as pd
v = pd.read_csv("analysis/mutect2_variants_filtered.csv")
c = pd.read_csv("analysis/callable_bases_dp1.csv")
print("\nTumor sample names from VCF:")
print(sorted(v["tumor_sample"].dropna().unique()))
print("\nMosdepth sample names:")
print(sorted(c["sample"].dropna().unique()))
PY
```

If they match exactly, great. If not, we do a tiny mapping file once and stop wasting time.

### If names don’t match: create a one-time mapping file
Create `analysis/sample_map.csv`:
```csv
tumor_sample,mosdepth_sample
P1_240702-hiPSC-O2ko-O8,240702-hiPSC-O2ko-O8.0008
```
(Use the real names printed by the check above.)


### Normalize burden per callable Gb

Create `scripts/normalize_burden.py` (this version supports optional sample mapping):
```python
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
```

Run it using dp1 callable (for dev plots):
```bash
python scripts/normalize_burden.py \
  --callable analysis/callable_bases_dp1.csv \
  --sample-map analysis/sample_map.csv \
  --out analysis/burden_summary_normalized_dp1.csv
```

## 5. Plotting (minimal, effective)

### 5A: Basic burden plots
Create `scripts/plot_burden.py`
```python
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
```

**Run it**:
For development (your downsampled run), use dp1-normalized:
```bash
python scripts/plot_burden.py \
  --infile analysis/burden_summary_normalized_dp1.csv \
  --outdir analysis/plots \
  --mode per_gb
```

Also generate raw-count plots:
```bash
python scripts/plot_burden.py \
  --infile analysis/burden_summary.csv \
  --outdir analysis/plots \
  --mode counts
```

Outputs:
- `analysis/plots/burden_stacked_per_gb.png`
- `analysis/plots/burden_stacked_counts.png`
- `analysis/plots/ct_fraction.png`
- `analysis/plots/ct_burden_per_gb.png` (and/or _counts)

### 5B: VAF distribution
Your per-variant table currently contains `tumor_ad_ref` and `tumor_ad_alt`, so we can compute an approximate VAF:

`VAF = ALT / (REF + ALT)`

**Create `scripts/plot_vaf.py`**
```python
#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser(description="Plot VAF distributions from mutect2_variants_filtered.csv")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--outdir", default="analysis/plots")
    ap.add_argument("--by", choices=["pair", "tumor_simple", "tumor_sample"], default="pair",
                    help="Group VAF histogram by this column")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # drop rows without AD
    df = df.dropna(subset=["tumor_ad_ref", "tumor_ad_alt"])
    if df.empty:
        raise SystemExit("No AD fields found (tumor_ad_ref/tumor_ad_alt are NA). Cannot plot VAF.")

    df["vaf"] = df["tumor_ad_alt"] / (df["tumor_ad_ref"] + df["tumor_ad_alt"])

    for key, sub in df.groupby(args.by):
        plt.figure()
        plt.hist(sub["vaf"], bins=30)
        plt.xlabel("VAF (ALT / (REF+ALT))")
        plt.ylabel("Variant count")
        plt.title(f"VAF distribution: {key}")
        plt.tight_layout()
        safe = str(key).replace("/", "_")
        plt.savefig(outdir / f"vaf_hist_{args.by}_{safe}.png", dpi=200)
        plt.close()

    print(f"Wrote VAF plots to: {outdir}")

if __name__ == "__main__":
    main()
```

**Run it:**
```bash
python scripts/plot_vaf.py \
  --variants analysis/mutect2_variants_filtered.csv \
  --outdir analysis/plots \
  --by pair
```

### 5C: Substitution spectrum (simple 6-class SNV plot)
For base editors you often want to see the substitution mix. This is a simple “C>A / C>G / C>T / T>A / T>C / T>G” plot (not context-aware, but very useful early on).

Create `scripts/plot_substitution_spectrum.py`
```python
#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

def main():
    ap = argparse.ArgumentParser(description="Plot substitution spectrum (6-class) from variants table.")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--outdir", default="analysis/plots")
    ap.add_argument("--by", choices=["pair", "tumor_simple", "tumor_sample"], default="pair")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    # SNVs only + single-ALT only for clean spectrum
    df = df[df["is_snv"] == True].copy()
    if df.empty:
        raise SystemExit("No SNVs found (is_snv == True).")

    df["alt_list"] = df["alt"].astype(str).str.split(",")
    df = df[df["alt_list"].apply(lambda x: len(x) == 1)].copy()
    df["alt1"] = df["alt_list"].apply(lambda x: x[0])

    # Collapse to pyrimidine convention (optional). For now: just ref>alt directly.
    df["sub"] = df["ref"].astype(str) + ">" + df["alt1"].astype(str)

    wanted = ["C>A","C>G","C>T","T>A","T>C","T>G"]
    for key, subdf in df.groupby(args.by):
        counts = subdf["sub"].value_counts().reindex(wanted, fill_value=0)

        plt.figure()
        plt.bar(range(len(wanted)), counts.values)
        plt.xticks(range(len(wanted)), wanted)
        plt.ylabel("Count")
        plt.title(f"Substitution spectrum: {key}")
        plt.tight_layout()
        safe = str(key).replace("/", "_")
        plt.savefig(outdir / f"sub_spectrum_{args.by}_{safe}.png", dpi=200)
        plt.close()

    print(f"Wrote substitution spectrum plots to: {outdir}")

if __name__ == "__main__":
    main()
```

**Run it:**
```bash
python scripts/plot_substitution_spectrum.py \
  --variants analysis/mutect2_variants_filtered.csv \
  --outdir analysis/plots \
  --by pair
```

### 5D: Circos-like plot (quick “Kim-style” circular overview, without adopting Perl)
Kim’s figure has multiple layers. You can already do a useful version with:
- outer ring: chromosomes
- inner marks: observed SNVs/indels from Mutect2
- optional: predicted off-target sites from Cas-OFFinder (as BED)

This script uses only matplotlib (no extra packages).

**Create `scripts/plot_circos_like.py`:**
```python
#!/usr/bin/env python3
import argparse
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

CANONICAL = [f"chr{i}" for i in range(1,23)] + ["chrX","chrY"]

def load_chrom_sizes(path: str):
    sizes = {}
    with open(path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, length = line.strip().split()[:2]
            sizes[chrom] = int(length)
    # keep canonical order if possible
    ordered = [(c, sizes[c]) for c in CANONICAL if c in sizes]
    if ordered:
        return ordered
    return list(sizes.items())

def build_offsets(chrom_sizes):
    offsets = {}
    cur = 0
    for chrom, length in chrom_sizes:
        offsets[chrom] = cur
        cur += length
    return offsets, cur

def bed_midpoints(bed_path: str):
    rows = []
    with open(bed_path) as f:
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.strip().split()
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2]) if len(parts) > 2 else start + 1
            mid = (start + end) // 2
            rows.append((chrom, mid))
    return rows

def main():
    ap = argparse.ArgumentParser(description="Circos-like circular plot (chromosomes + observed variants + optional predicted sites).")
    ap.add_argument("--variants", default="analysis/mutect2_variants_filtered.csv")
    ap.add_argument("--chrom-sizes", required=True, help="resources/GRCh38.chrom.sizes")
    ap.add_argument("--out", default="analysis/plots/circos_like_observed.png")
    ap.add_argument("--pair", default=None, help="If set, plot only this pair; otherwise plot all pairs as separate tracks")
    ap.add_argument("--pred-bed", default=None, help="Optional BED of predicted off-targets (Cas-OFFinder), chrom start end ...")
    args = ap.parse_args()

    df = pd.read_csv(args.variants)
    if args.pair:
        df = df[df["pair"] == args.pair].copy()
        if df.empty:
            raise SystemExit(f"No variants for pair={args.pair}")

    chrom_sizes = load_chrom_sizes(args.chrom_sizes)
    offsets, genome_len = build_offsets(chrom_sizes)

    # Keep only variants on chroms present in chrom sizes
    df = df[df["chrom"].isin(offsets.keys())].copy()
    if df.empty:
        raise SystemExit("No variants remaining after filtering to chrom sizes contigs.")

    # Convert genomic coordinate to angle
    gpos = df["chrom"].map(offsets).astype(int) + df["pos"].astype(int)
    theta = 2 * np.pi * (gpos / genome_len)

    # Track assignment: one radial ring per pair (or one ring if pair specified)
    pairs = sorted(df["pair"].unique())
    track_r = {}
    base_r = 1.0
    step = 0.08
    for i, p in enumerate(pairs):
        track_r[p] = base_r - (i+1)*step  # inside the chromosome ring

    fig = plt.figure(figsize=(10,10))
    ax = plt.subplot(111, polar=True)
    ax.set_axis_off()

    # Chromosome ring
    start = 0
    for chrom, length in chrom_sizes:
        end = start + length
        th0 = 2*np.pi*(start/genome_len)
        th1 = 2*np.pi*(end/genome_len)
        ax.plot([th0, th1], [base_r, base_r], linewidth=6)  # uses default color cycle
        # label roughly mid
        mid = (th0 + th1)/2
        ax.text(mid, base_r + 0.05, chrom, fontsize=8, ha="center", va="center")
        start = end

    # Optional predicted track
    if args.pred_bed:
        preds = bed_midpoints(args.pred_bed)
        pts = [(c, p) for c, p in preds if c in offsets]
        if pts:
            pred_gpos = np.array([offsets[c] + p for c, p in pts], dtype=float)
            pred_th = 2*np.pi*(pred_gpos/genome_len)
            ax.scatter(pred_th, np.full_like(pred_th, base_r-0.02), s=6, marker="|")

    # Observed variants: SNVs vs indels markers
    for p in pairs:
        sub = df[df["pair"] == p].copy()
        gpos = sub["chrom"].map(offsets).astype(int) + sub["pos"].astype(int)
        th = 2*np.pi*(gpos/genome_len)
        r = np.full_like(th, track_r[p], dtype=float)

        snv = sub["is_snv"] == True
        indel = sub["is_indel"] == True

        if snv.any():
            ax.scatter(th[snv], r[snv], s=10, marker="o", label=f"{p} SNVs")
        if indel.any():
            ax.scatter(th[indel], r[indel], s=14, marker="^", label=f"{p} indels")

    # Legend (can be large)
    ax.legend(loc="lower left", bbox_to_anchor=(1.02, 0.1), fontsize=7)
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    plt.tight_layout()
    plt.savefig(out, dpi=200, bbox_inches="tight")
    plt.close()
    print(f"Wrote circos-like plot: {out}")

if __name__ == "__main__":
    main()
```


**Run it (observed-only):**
```bash
python scripts/plot_circos_like.py \
  --variants analysis/mutect2_variants_filtered.csv \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --out analysis/plots/circos_like_observed.png
```

**Run it with predicted off-targets (later)**
Once you have Cas-OFFinder predictions as BED:
```bash
python scripts/plot_circos_like.py \
  --variants analysis/mutect2_variants_filtered.csv \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --pred-bed analysis/cas_offinder_predictions.bed \
  --out analysis/plots/circos_like_pred_plus_obs.png
```
This gives you a Kim-like visual scaffold without needing CNV/SV layers yet.


### Install/pin Circos in a reproducible way
recommended Option A -> Docker: Circos via container

Bioconda explicitly suggests using a Biocontainers image.

First get the image
as of 13/02/2026 this is the latest
```bash
docker pull quay.io/biocontainers/circos:0.69.2--0
```

Create a script: `scripts/run_circos.sh`
```bash
#!/usr/bin/env bash
set -euo pipefail

# Run from repo root
docker run --rm -u "$(id -u)":"$(id -g)" \
  -v "$PWD":"$PWD" -w "$PWD" \
  quay.io/biocontainers/circos:<TAG> \
  circos -conf circos/circos.conf
```
Pinning “exactly” means: replace <TAG> with a specific biocontainers tag you actually pulled and record it in the README.

### Install/pin Cas-OFFinder (for Predict Off)
Install/pin `Cas-OFFinder` (for Predict Off)
```bash
conda create -n casoff -c conda-forge -c bioconda cas-offinder=2.4.1
conda activate casoff
cas-offinder  # should print help
```

** well alternatively, it's likely easier to simply use the webtool, if there are only one or two target sites to check out: 

Cas-OFFinder runs as:
`cas-offinder <input> {C|G|A} <output> and expects an input file like below. https://github.com/snugel/cas-offinder 

Cas-Offinder settings:
so basically Chen et al. 2022, Nat Chem Biol https://doi.org/10.1038/s41589-022-01163-8 recommend these settings: 
- 20 bp DNA input sequence
- up to 3 nucleotide mismatches 
- DNA buldge up to 1 nucleotide 

while, Zhang et al. 2023, Nat Comm (https://doi.org/10.1038/s41467-023-41004-3) recommended the following settings: 
- 20 bp DNA input sequence
- up to 3 nucleotide mismatches 
- DNA buldge up to 1 nucleotide 
- RNA buldge up to 1 nucleotide 

and we will stick to the Zhang et al. settings. 

### Repo structure for “Kim-style Circos”

create 
```text
circos/
  circos.conf
  karyotype/
    hg38.karyotype.txt
  data/
    predict_off.txt
    obs_off_A7.txt
    obs_off_B2.txt
    obs_sv_A7.txt
    obs_sv_B2.txt
    cnv_B2_loss.txt
scripts/
  circos/
    make_karyotype_from_fai.py
    casoffinder_to_tiles.py
    mutect2_csv_to_tiles.py
    manta_to_tiles.py
    cnvkit_to_tiles.py
```




# Ongoing

## 6. Add a single “make everything” command
Your future self will thank you.

Create a Makefile:
```make
all: analysis/burden_summary.csv

analysis/mutect2_variants_filtered.csv:
	python scripts/mutect2_vcf_to_table.py \
	  --vcf_glob "results_smoke_mutect2/**/filtered*Mutect2*.vcf.gz" \
	  --filters_yml analysis/filters.yml \
	  --out analysis/mutect2_variants_filtered.csv

analysis/burden_summary.csv: analysis/mutect2_variants_filtered.csv
	python scripts/summarize_burden.py
```

Then you run:
```bash
make
```

## 7. When you move to the cluster later

You keep everything above identical. Only two things change:
- the OUTDIR you point your analysis scripts at
- the compute profile/config used to generate that outdir
That’s the whole point of separating pipeline vs analysis.


### Planned downstream outputs (to be implemented in scripts/)
- Apply publication filters (e.g., DP≥15, ALT depth≥5)
- Summarize mutation burden per clone vs control
- Specifically quantify C→T frequency (CBE signature)
- Produce plots for manuscript figures


### Notes on storage (work/ directory)
Nextflow’s work/ directory can become very large (intermediate files + caching).
Keep it while iterating and using -resume. After verifying outputs, you can clean:
Notes on storage (work/ directory)
```bash
nextflow clean -n   # dry run
nextflow clean -f   # delete cached work dirs
```