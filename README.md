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

# Stage 3: downstream analysis (local) - ongoing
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
```

Run it:
```bash
python scripts/mutect2_vcf_to_table.py \
  --vcf_glob "results_smoke_mutect2/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.vcf.gz" \
  --filters_yml analysis/filters.yml \
  --out analysis/mutect2_variants_filtered.csv
```
Note: replace results_smoke_mutect2/** etc. with correct path.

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

### Add a script to compute callable bases
Create `scripts/callable_bases_from_mosdepth.py`:

```python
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
```

Run it (recommended: use recal):
```bash
python scripts/callable_bases_from_mosdepth.py \
  --outdir results_smoke_mutect2 \
  --min-depth 15 \
  --prefer recal \
  --out analysis/callable_bases.csv
```

## 5. Plotting (minimal, effective)
Start with three plots that immediately communicate your story:
1. Burden barplot: total SNVs, indels per clone vs control
2. C→T fraction per clone (CBE signature sanity check)
3. VAF distribution (are calls clonal-ish ~0.5/1.0 or low-frequency noise?)

A quick matplotlib script is enough for now (commit it), then later you can switch to R/ggplot if you want publication aesthetics.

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