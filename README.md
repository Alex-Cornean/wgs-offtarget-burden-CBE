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