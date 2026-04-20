# WGS Off-Target Burden Analysis Protocol
# Cytosine Base Editing (CBE) Focus

**Pipeline Version:** nf-core/sarek v3.7.1
**Reference Genome:** GRCh38 (GATK bundle)
**Last Updated:** 2026-03-06

---

## Table of Contents

1. [Overview](#overview)
2. [Requirements](#requirements)
3. [Resource Preparation](#resource-preparation)
4. [Pipeline Stages](#pipeline-stages)
5. [Variant Annotation](#variant-annotation)
6. [Post-Processing](#post-processing)
7. [Cluster Deployment (Helix)](#cluster-deployment-helix)
8. [Remaining Tasks](#remaining-tasks)
9. [Troubleshooting](#troubleshooting)

---

## Overview

### Goal
Quantify unwanted off-target edits in stable/isogenic human cell lines after cytosine base editing (CBE) using whole-genome sequencing (WGS).

### Primary Endpoints
- **SNVs** (especially C→T, optionally G→A as strand complement)
- **Small indels**

### Optional Endpoints
- **Structural variants** (Manta)
- **Copy number variants** (CNVKit)

### Reference Workflow
Based on Kim et al. 2025 (Experimental and Molecular Medicine):
- Clone vs. WT comparison (somatic-style calling with Mutect2)
- Annotate with VEP + ClinVar + COSMIC
- Predict off-targets via Cas-OFFinder
- Visualize with circlize-based circular plots

---

## Requirements

### Core Software
- **Nextflow** (≥22.10.0)
- **Docker** (for local development) OR **Apptainer/Singularity** (for HPC)
- **Java** (required by Nextflow)

### Local Development Tools
```bash
# macOS (via Homebrew)
brew install seqtk htslib bcftools bedtools

# seqtk: FASTQ downsampling
# htslib: bgzip, tabix (VCF compression/indexing)
# bcftools: VCF manipulation, +split-vep plugin
# bedtools: interval operations
```

### Python Environment
```bash
# Create analysis environment
conda env create -f envs/analysis.yml
conda activate wgs-offtarget
```

**envs/analysis.yml:**
```yaml
name: wgs-offtarget
channels:
  - conda-forge
  - bioconda
dependencies:
  - python=3.11
  - pandas
  - pyyaml
  - cyvcf2
  - matplotlib
  - numpy
```

---

## Resource Preparation

### 1. Mutect2 Best-Practice Resources

Download gnomAD AF-only VCF and 1000 Genomes PoN:

```bash
mkdir -p resources/gatk_somatic_hg38
cd resources/gatk_somatic_hg38

# Germline resource (AF-only gnomAD, hg38)
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/af-only-gnomad.hg38.vcf.gz.tbi

# Panel of normals (hg38)
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz
curl -L -O https://storage.googleapis.com/gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz.tbi
```

**Important:** Files must be `.vcf.gz` + `.tbi`. If macOS Finder unzips automatically:
```bash
bgzip -f af-only-gnomad.hg38.vcf
tabix -f -p vcf af-only-gnomad.hg38.vcf.gz

bgzip -f 1000g_pon.hg38.vcf
tabix -f -p vcf 1000g_pon.hg38.vcf.gz
```

### 2. ClinVar (GRCh38)

```bash
mkdir -p resources/annotation/clinvar

# Download ClinVar VCF
curl -L -o resources/annotation/clinvar/clinvar.vcf.gz \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz

curl -L -o resources/annotation/clinvar/clinvar.vcf.gz.tbi \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi || \
  tabix -p vcf resources/annotation/clinvar/clinvar.vcf.gz
```

### 3. COSMIC v103 (Requires Login)

**Download from:** https://cancer.sanger.ac.uk/cosmic/download

You need:
- `Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.vcf.gz`
- `Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.vcf.gz`
- (Optional) `Cosmic_NonCodingVariants_Normal_v103_GRCh38.vcf.gz`

**CRITICAL: COSMIC uses numeric contigs (1, 2, ..., 22) but Mutect2/Sarek outputs use chr-prefixed (chr1, chr2, ...). You MUST rename contigs.**

#### Create Contig Rename Map

```bash
mkdir -p resources/annotation/cosmic

cat > resources/annotation/cosmic/rename_chr.map <<'MAP'
1	chr1
2	chr2
3	chr3
4	chr4
5	chr5
6	chr6
7	chr7
8	chr8
9	chr9
10	chr10
11	chr11
12	chr12
13	chr13
14	chr14
15	chr15
16	chr16
17	chr17
18	chr18
19	chr19
20	chr20
21	chr21
22	chr22
X	chrX
Y	chrY
MT	chrM
M	chrM
MAP
```

#### Rename COSMIC Contigs

```bash
# GenomeScreens
IN="resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.vcf.gz"
OUT="resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz"
bcftools annotate --rename-chrs resources/annotation/cosmic/rename_chr.map -Oz -o "$OUT" "$IN"
tabix -f -p vcf "$OUT"

# TargetedScreens
IN="resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.vcf.gz"
OUT="resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.chr.vcf.gz"
bcftools annotate --rename-chrs resources/annotation/cosmic/rename_chr.map -Oz -o "$OUT" "$IN"
tabix -f -p vcf "$OUT"

# NonCoding (optional)
IN="resources/annotation/cosmic/Cosmic_NonCodingVariants_Normal_v103_GRCh38.vcf.gz"
OUT="resources/annotation/cosmic/Cosmic_NonCodingVariants_Normal_v103_GRCh38.chr.vcf.gz"
bcftools annotate --rename-chrs resources/annotation/cosmic/rename_chr.map -Oz -o "$OUT" "$IN"
tabix -f -p vcf "$OUT"
```

#### Rename ClinVar Contigs (if needed)

```bash
cat > resources/annotation/clinvar/rename_chr.map <<'MAP'
1	chr1
2	chr2
3	chr3
4	chr4
5	chr5
6	chr6
7	chr7
8	chr8
9	chr9
10	chr10
11	chr11
12	chr12
13	chr13
14	chr14
15	chr15
16	chr16
17	chr17
18	chr18
19	chr19
20	chr20
21	chr21
22	chr22
X	chrX
Y	chrY
MT	chrM
M	chrM
MAP

IN="resources/annotation/clinvar/clinvar.vcf.gz"
OUT="resources/annotation/clinvar/clinvar.chr.vcf.gz"
bcftools annotate --rename-chrs resources/annotation/clinvar/rename_chr.map -Oz -o "$OUT" "$IN"
tabix -f -p vcf "$OUT"
```

#### Verify Contig Naming

```bash
# Check Mutect2 VCF
zcat results_smoke_mutect2/variant_calling/mutect2/*/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered.vcf.gz | grep -v '^#' | head -n 1 | cut -f1

# Check COSMIC
zcat resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz | grep -v '^#' | head -n 1 | cut -f1

# Check ClinVar
zcat resources/annotation/clinvar/clinvar.chr.vcf.gz | grep -v '^#' | head -n 1 | cut -f1

# All should print: chr1
```

### 4. Cas-OFFinder Predictions

#### Run Cas-OFFinder

```bash
# Input parameters:
# - 3 guides
# - Search space: ≤3 mismatches + DNA bulge ≤1 + RNA bulge ≤1
# - Plotting subset (Kim-style): ≤2 mismatches + bulge type DNA or X + bulge size ≤1

# Store raw outputs in:
mkdir -p resources/casoffinder/
```

#### Convert to BED

```bash
# Use scripts/casoffinder_to_bed.py to convert each guide's output
python scripts/casoffinder_to_bed.py \
  --input resources/casoffinder/guide1.txt \
  --output resources/casoffinder/guide1.bed \
  --max-mismatches 2 \
  --bulge-types DNA,X \
  --max-bulge-size 1
```

### 5. Chromosome Sizes File

```bash
# Extract from FASTA index
mkdir -p resources
find . -name "*.fai" | grep -E "GRCh38|assembly38|Homo_sapiens" | head -1

# Create chrom sizes
cut -f1,2 /path/to/Homo_sapiens_assembly38.fasta.fai > resources/GRCh38.chrom.sizes
```

---

## Pipeline Stages

### Stage 0: Test Profile Validation

```bash
nextflow run nf-core/sarek -r 3.7.1 -profile test,docker --outdir results_test
```

### Stage 1: Smoke Test (Downsampled Data)

#### 1. Downsample FASTQs

```bash
mkdir -p scratch/subsampled

# Downsample to 2M read pairs (adjust as needed)
seqtk sample -s100 /path/to/CONTROL_R1.fastq.gz 2000000 | gzip > scratch/subsampled/CONTROL_R1.sub.fastq.gz
seqtk sample -s100 /path/to/CONTROL_R2.fastq.gz 2000000 | gzip > scratch/subsampled/CONTROL_R2.sub.fastq.gz

seqtk sample -s100 /path/to/CLONE_R1.fastq.gz 2000000 | gzip > scratch/subsampled/CLONE_R1.sub.fastq.gz
seqtk sample -s100 /path/to/CLONE_R2.fastq.gz 2000000 | gzip > scratch/subsampled/CLONE_R2.sub.fastq.gz
```

#### 2. Create Samplesheet

**samplesheets/smoke.csv:**
```csv
patient,sex,status,sample,lane,fastq_1,fastq_2
P1,XX,0,240702-hiPSC-wt,L1,/abs/path/scratch/subsampled/CONTROL_R1.sub.fastq.gz,/abs/path/scratch/subsampled/CONTROL_R2.sub.fastq.gz
P1,XX,1,240702-hiPSC-O2ko-O8,L1,/abs/path/scratch/subsampled/CLONE_R1.sub.fastq.gz,/abs/path/scratch/subsampled/CLONE_R2.sub.fastq.gz
```

**Note:** `status=0` = normal/control, `status=1` = tumor/edited clone

#### 3. Run Mutect2

**params/sarek_smoke_mutect2.yml:**
```yaml
input: "samplesheets/smoke.csv"
outdir: "results_smoke_mutect2"
genome: "GATK.GRCh38"
tools: "mutect2"

# Best-practice resources
germline_resource: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz"
germline_resource_tbi: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz.tbi"
pon: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz"
pon_tbi: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz.tbi"
```

**conf/base.config (local Mac):**
```groovy
process {
  executor = 'local'
  maxForks = 2

  resourceLimits = [
    cpus: 16,
    memory: 20.GB,
    time: 240.h
  ]

  withName: /.*BWAMEM1_MEM.*/ {
    cpus = 12
  }
}

docker {
  enabled = true
  runOptions = "-v ${projectDir}:${projectDir}"
}
```

**Run:**
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_smoke_mutect2.yml \
  -resume
```

### Stage 2: Full Analysis (Mutect2 + Manta + CNVKit)

**params/sarek_full.yml:**
```yaml
input: "samplesheets/full_cohort.csv"
outdir: "results_full"
genome: "GATK.GRCh38"
tools: "mutect2,manta,cnvkit"

germline_resource: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz"
germline_resource_tbi: "resources/gatk_somatic_hg38/af-only-gnomad.hg38.vcf.gz.tbi"
pon: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz"
pon_tbi: "resources/gatk_somatic_hg38/1000g_pon.hg38.vcf.gz.tbi"
```

**Run:**
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_full.yml \
  -resume
```

---

## Variant Annotation

### 1. Build Annotation Samplesheet

```bash
mkdir -p samplesheets

python3 - << 'PY' > samplesheets/annotate_mutect2_vcfs.csv
import os, subprocess

cmd = ["find", "results_smoke_mutect2", "-type", "f", "-name", "*mutect2*filtered*.vcf.gz"]
vcfs = subprocess.check_output(cmd, text=True).strip().splitlines()
vcfs = [os.path.normpath(v) for v in vcfs if v.strip()]

if not vcfs:
    raise SystemExit("No mutect2 filtered VCFs found")

print("patient,sample,vcf")
for v in sorted(vcfs):
    pair = os.path.basename(os.path.dirname(v))
    print(f"pairs,{pair},{v}")
PY
```

### 2. Configure VEP Annotation

**params/sarek_annotate_vep_custom.yml:**
```yaml
input: "samplesheets/annotate_mutect2_vcfs.csv"
outdir: "results_smoke_annotated"
genome: "GATK.GRCh38"

step: "annotate"
tools: "vep"

# VEP cache (v115 matches the VEP 115.2 container used by Sarek 3.7.1)
download_cache: true  # Set to false after first run
outdir_cache: "resources/cache"
vep_cache: "resources/cache/vep_cache"
vep_species: "homo_sapiens"
vep_genome: "GRCh38"
vep_cache_version: 115

# Custom annotations (ABSOLUTE PATHS REQUIRED or use ${projectDir} in config)
vep_custom_args: >
  --custom file=/abs/path/resources/annotation/clinvar/clinvar.chr.vcf.gz,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%ALLELEID
  --custom file=/abs/path/resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,short_name=COSMIC_GS,format=vcf,type=exact,coords=0,fields=GENE%LEGACY_ID%HGVSG%HGVSC%HGVSP%GENOME_SCREEN_SAMPLE_COUNT
  --custom file=/abs/path/resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,short_name=COSMIC_TS,format=vcf,type=exact,coords=0,fields=GENE%LEGACY_ID%HGVSG%HGVSC%HGVSP%TARGETED_SCREEN_SAMPLE_COUNT
```

**IMPORTANT:** Replace `/abs/path/` with actual absolute paths, or use `${projectDir}` in a Nextflow config.

### 3. Run Annotation

```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_annotate_vep_custom.yml \
  -resume
```

### 4. Verify Annotations

```bash
VCF=$(find results_smoke_annotated -name "*_VEP.ann.vcf.gz" | head -1)

# List CSQ fields
bcftools +split-vep "$VCF" -l | head -80

# Check for ClinVar/COSMIC fields
bcftools view -h "$VCF" | grep -E 'ID=CSQ|ClinVar|COSMIC' | head -20
```

**Expected CSQ subfields:**
- Core VEP: `Allele`, `Consequence`, `IMPACT`, `SYMBOL`, `Gene`, `HGVSc`, `HGVSp`, etc.
- ClinVar: `ClinVar`, `ClinVar_CLNSIG`, `ClinVar_CLNREVSTAT`, `ClinVar_CLNDN`, `ClinVar_ALLELEID`
- COSMIC_GS: `COSMIC_GS`, `COSMIC_GS_GENE`, `COSMIC_GS_LEGACY_ID`, `COSMIC_GS_HGVSG`, `COSMIC_GS_HGVSC`, `COSMIC_GS_HGVSP`, `COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT`
- COSMIC_TS: `COSMIC_TS_*` (similar structure)

---

## Post-Processing

### 1. Extract Variant Tables with bcftools +split-vep

```bash
VCF=$(find results_smoke_annotated -name "*_VEP.ann.vcf.gz" | head -1)
PAIR=$(basename "$VCF" .mutect2.filtered_VEP.ann.vcf.gz)
mkdir -p analysis/tables

# Transcript-level table (one row per transcript)
(
  printf 'CHROM\tPOS\tREF\tALT\tFILTER\tQUAL\tVARIANT_KEY\tSAMPLES_AF\t'
  bcftools +split-vep "$VCF" -l | awk -F'\t' '{print $2}' | paste -sd $'\t' -
  printf '\n'
  bcftools +split-vep "$VCF" -d -A tab -u \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t%CHROM:%POS:%REF:%ALT\t[%AF]\t%CSQ\n'
) > "analysis/tables/${PAIR}.transcript_level.tsv"

# Variant-level table (one row per variant, worst consequence)
(
  printf '%s\n' "CHROM	POS	REF	ALT	FILTER	QUAL	VARIANT_KEY	SAMPLES_AF	Consequence	IMPACT	SYMBOL	Gene	Feature_type	Feature	BIOTYPE	EXON	INTRON	HGVSc	HGVSp	ClinVar	ClinVar_CLNSIG	ClinVar_CLNREVSTAT	ClinVar_CLNDN	ClinVar_ALLELEID	COSMIC_GS	COSMIC_GS_GENE	COSMIC_GS_LEGACY_ID	COSMIC_GS_HGVSG	COSMIC_GS_HGVSC	COSMIC_GS_HGVSP	COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT	COSMIC_TS	COSMIC_TS_GENE	COSMIC_TS_LEGACY_ID	COSMIC_TS_HGVSG	COSMIC_TS_HGVSC	COSMIC_TS_HGVSP	COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT"
  bcftools +split-vep "$VCF" -s worst -u \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t%CHROM:%POS:%REF:%ALT\t[%AF]\t%Consequence\t%IMPACT\t%SYMBOL\t%Gene\t%Feature_type\t%Feature\t%BIOTYPE\t%EXON\t%INTRON\t%HGVSc\t%HGVSp\t%ClinVar\t%ClinVar_CLNSIG\t%ClinVar_CLNREVSTAT\t%ClinVar_CLNDN\t%ClinVar_ALLELEID\t%COSMIC_GS\t%COSMIC_GS_GENE\t%COSMIC_GS_LEGACY_ID\t%COSMIC_GS_HGVSG\t%COSMIC_GS_HGVSC\t%COSMIC_GS_HGVSP\t%COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT\t%COSMIC_TS\t%COSMIC_TS_GENE\t%COSMIC_TS_LEGACY_ID\t%COSMIC_TS_HGVSG\t%COSMIC_TS_HGVSC\t%COSMIC_TS_HGVSP\t%COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT\n'
) > "analysis/tables/${PAIR}.variant_level.tsv"

# Split sample AF into separate columns
awk 'BEGIN{FS=OFS="\t"}
NR==1 {print $0,"CLONE_AF","WT_AF"; next}
{
  n=split($8,a,",");
  clone_af=(n>=1 ? a[1] : ".");
  wt_af=(n>=2 ? a[2] : ".");
  print $0,clone_af,wt_af
}' "analysis/tables/${PAIR}.variant_level.tsv" \
> "analysis/tables/${PAIR}.variant_level.with_af.tsv"
```

### 2. Compute Callable Bases

#### Convert mosdepth CSV to TSV

```bash
python - <<'PY'
import pandas as pd
df = pd.read_csv("analysis/tables/callable_bases_dp15.csv")
df.to_csv("analysis/tables/callable_bases_dp15.tsv", sep="\t", index=False)
print(df.head())
PY
```

#### Create Pair-Keyed Callable Bases

**Note:** Samples in VCF may have `P1_` prefix. Strip it when looking up in callable bases table.

```bash
export VCF="$VCF"
export PAIR="$PAIR"

python - <<'PY'
import pandas as pd
import subprocess
import os

VCF = os.environ["VCF"]
PAIR = os.environ["PAIR"]

# Get sample names from VCF
samples = subprocess.check_output(["bcftools", "query", "-l", VCF], text=True).strip().splitlines()
clone_vcf, wt_vcf = samples[0], samples[1]

# Strip P1_ prefix
clone = clone_vcf.replace("P1_", "", 1)
wt = wt_vcf.replace("P1_", "", 1)

# Load callable bases
df = pd.read_csv("analysis/tables/callable_bases_dp15.tsv", sep="\t")
m = dict(zip(df["sample"].astype(str), df["callable_bases"]))

# Use min(clone, wt) as conservative approximation of intersection
pair_cb = min(int(m[clone]), int(m[wt]))

out = pd.DataFrame([{
    "pair": PAIR,
    "callable_bases": pair_cb,
    "clone_sample": clone_vcf,
    "wt_sample": wt_vcf,
    "clone_callable_bases": int(m[clone]),
    "wt_callable_bases": int(m[wt])
}])

out.to_csv("analysis/tables/callable_bases.tsv", sep="\t", index=False)
print(out)
PY
```

### 3. Burden Summary

```bash
python scripts/build_burden_summary.py \
  --in-tsv "analysis/tables/${PAIR}.variant_level.with_af.tsv" \
  --pair "$PAIR" \
  --callable-bases-tsv analysis/tables/callable_bases.tsv \
  --clone-af-col CLONE_AF \
  --out-tsv "analysis/tables/${PAIR}.burden_summary.tsv"
```

**Output columns:**
- `n_total`, `n_snv`, `n_indel`
- `n_ct`, `n_ga`, `n_cbe_signature`
- `frac_cbe_among_snv`
- `n_clinvar_hit`, `n_cosmic_hit`, `n_protein_altering`
- `vaf_mean`, `vaf_median`, `vaf_p10`, `vaf_p90`
- `callable_bases`, `callable_Gb`
- `snv_per_callable_Gb`, `indel_per_callable_Gb`, `cbe_signature_per_callable_Gb`

### 4. Observed Variants Track

```bash
MUTECT_VCF=$(find results_smoke_mutect2 -name "${PAIR}.mutect2.filtered.vcf.gz" | head -1)
mkdir -p analysis/circos

# TSV: observed variants
{
  printf "chr\tpos\tref\talt\tvariant_key\tclass\tsubstitution\n"
  bcftools view -f PASS "$MUTECT_VCF" \
    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' \
    | awk 'BEGIN{OFS="\t"}{
        key=$1 ":" $2 ":" $3 ":" $4;
        cls=(length($3)==1 && length($4)==1 && $4 !~ /,/) ? "SNV" : "INDEL";
        subst=(cls=="SNV") ? $3 ">" $4 : ".";
        print $1,$2,$3,$4,key,cls,subst
      }'
} > "analysis/circos/${PAIR}.obs_variants.tsv"

# BED (0-based, half-open)
awk 'BEGIN{FS=OFS="\t"} NR>1{
  chr=$1; pos=$2+0; key=$5; cls=$6; subst=$7;
  start=pos-1; end=pos;
  print chr,start,end,key,cls,subst
}' "analysis/circos/${PAIR}.obs_variants.tsv" \
> "analysis/circos/${PAIR}.obs_variants.bed"
```

### 5. Predicted Off-Target Windows

```bash
mkdir -p analysis/circos

# Merge Cas-OFFinder BED files (requires bedtools or Python fallback)
cat analysis/casoffinder_bed/*.plot.bed \
  | cut -f1-3 \
  | bedtools sort -g resources/GRCh38.chrom.sizes -i - \
  | bedtools merge -i - \
  > analysis/circos/predict_off.bed

# Optional: expand windows with slop
bedtools slop -i analysis/circos/predict_off.bed \
  -g resources/GRCh38.chrom.sizes \
  -b 50 \
  > analysis/circos/predict_off.slop50.bed
```

### 6. Intersect Observed with Predicted

```bash
bedtools intersect -wa -wb \
  -a "analysis/circos/${PAIR}.obs_variants.bed" \
  -b analysis/circos/predict_off.bed \
  > "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv"

# Count overlaps
wc -l "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv"
```

### 7. Compute Overlap Statistics

```bash
python scripts/compute_overlap_stats.py \
  --observed "analysis/circos/${PAIR}.obs_variants.tsv" \
  --overlap "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv" \
  --predicted "analysis/circos/predict_off.bed" \
  --pair "${PAIR}" \
  --out "analysis/tables/${PAIR}.overlap_stats.tsv"
```

**Output metrics:**
- `n_total_observed`: Total observed variants (PASS filter)
- `n_overlap_predicted`: Variants overlapping predicted off-target sites
- `n_overlap_cbe_like`: C>T or G>A variants at predicted sites
- `n_cbe_total`: Total CBE-like variants genome-wide
- `frac_overlap_all`: Fraction of all variants overlapping predicted
- `frac_overlap_cbe`: Fraction of CBE-like variants overlapping predicted
- `n_predicted_sites`: Total predicted off-target windows
- `n_predicted_with_hit_approx`: Predicted sites with ≥1 observed variant

### 8. Visual Validation (IGV)

All Tier 1+2 variants (on-target and off-target) should be visually inspected using [IGV-Web](https://igv.org/app/) (v2.4.3) to confirm read-level support.

1. Load the recalibrated BAMs for both the edited clone and the matched wild-type control.
2. Navigate to each Tier 1+2 variant position.
3. Confirm the following:
   - The alternate allele is supported by high-quality reads (mapping quality ≥20, base quality ≥20) in the clone.
   - Reads supporting the variant show balanced strand representation (no strong strand bias).
   - Reads are properly paired with expected insert sizes.
   - The variant is absent in the wild-type control at that position.
   - No evidence of systematic alignment artifacts (e.g., soft-clipping, supplementary alignments, clustered mismatches).

Export screenshots for inclusion in supplementary figures.

---

## HPC Cluster Deployment

### General HPC Strategy

**Note:** Cluster-specific configurations (paths, partitions, resource limits) should be kept in separate, local configuration files not committed to version control. This protocol provides general guidance; consult your cluster's documentation for specific details.

**For Helix cluster users:** See `docs/protocols/HELIX_CLUSTER.template.md` for cluster-specific configuration.

### Key Considerations

**Environment Setup:**
- Use Apptainer/Singularity (not Docker) for containerized workflows
- Set cache directories on shared storage (not login nodes or home directories)
- Use fast scratch storage for Nextflow work directory
- Configure environment variables for container and Nextflow caches

**Example environment variables:**
```bash
export APPTAINER_CACHEDIR="/path/to/shared/storage/apptainer_cache"
export NXF_HOME="/path/to/shared/storage/nextflow_home"
export NXF_WORK="/path/to/fast/scratch/work"
```

**Resource Management:**
- Respect login node policies (no compute-intensive tasks)
- Choose appropriate SLURM partitions based on job duration
- Set realistic resource limits (CPUs, memory, time)
- Configure process-specific resources for memory-intensive steps (BWA, Mutect2)

**Example Nextflow config template (conf/cluster.config):**
```groovy
process {
  executor = 'slurm'
  queue = 'your-partition-name'

  resourceLimits = [
    cpus: 64,           // Adjust based on cluster hardware
    memory: 256.GB,     // Adjust based on cluster hardware
    time: 120.h         // Adjust based on partition limits
  ]

  // Process-specific overrides
  withName: /.*BWAMEM1_MEM.*/ {
    cpus = 32
    memory = 128.GB
    time = 48.h
  }

  withName: /.*MUTECT2.*/ {
    cpus = 16
    memory = 64.GB
    time: 72.h
  }
}

singularity {
  enabled = true
  autoMounts = true
  cacheDir = "${APPTAINER_CACHEDIR}"
}

workDir = "${NXF_WORK}"
```

### Data Transfer

**Transfer resources to cluster:**
- Reference genome (FASTA + index)
- GATK resources (gnomAD, PoN)
- ClinVar/COSMIC databases (chr-prefixed versions)
- Cas-OFFinder predictions
- Input FASTQs or BAMs

**Use efficient transfer methods:**
```bash
# Example: rsync with compression
rsync -avz --progress resources/ user@cluster:/path/to/project/resources/

# Or use cluster-specific tools (e.g., Globus, scp, sftp)
```

### Pilot Run Strategy

1. **Validate configuration with stub run:**
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/cluster.config \
  -params-file params/sarek_pilot.yml \
  -stub-run
```

2. **Run one pilot pair at full depth:**
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/cluster.config \
  -params-file params/sarek_pilot.yml \
  -with-trace -with-report -with-timeline \
  -resume
```

3. **Review execution reports:**
   - `trace.txt`: Resource usage per process
   - `report.html`: Execution summary
   - `timeline.html`: Task timeline

4. **Scale to full cohort after validation**

### Troubleshooting on HPC

**Common issues:**
- **Container pull failures:** Pre-pull containers to cache before large runs
- **Storage quotas:** Monitor disk usage in work directory
- **Memory limits:** Check SLURM logs for OOM (out-of-memory) errors
- **Time limits:** Extend time for long-running processes or use checkpointing (`-resume`)

**Monitoring running jobs:**
```bash
# SLURM examples
squeue -u $USER           # List your jobs
sacct -j <job_id>         # Job accounting info
scancel <job_id>          # Cancel job
```

---

## Remaining Tasks

### ✅ Completed
- [x] Stage 0-3: Pipeline validation and Mutect2 calling
- [x] VEP annotation with ClinVar/COSMIC custom fields
- [x] Variant table extraction (transcript-level and variant-level)
- [x] Burden summary script
- [x] Observed variants track generation
- [x] Predicted off-target windows (Cas-OFFinder)
- [x] Basic overlap analysis (observed vs. predicted)

### ❌ Pending

#### 1. Overlap Statistics
Compute from `obs_variants.in_predicted.tsv`:
- Number of observed variants overlapping predicted sites
- Number of CBE-like (C>T/G>A) overlapping predicted sites
- Fraction of all calls that overlap predicted sites
- Fraction of CBE-like calls that overlap predicted sites

#### 2. SV Track (Manta)
```bash
# Extract BND events from Manta somatic SV VCF
python scripts/manta_bnd_to_links.py \
  --vcf results_full/variant_calling/manta/${PAIR}/${PAIR}.manta.somatic_sv.vcf.gz \
  --out analysis/circlize_inputs/${PAIR}.sv_links.tsv \
  --pass_only
```

#### 3. CNV Track (CNVKit)
```bash
# Extract loss segments from CNVKit *.call.cns
python scripts/cnvkit_to_segments.py \
  --cns results_full/variant_calling/cnvkit/${PAIR}/${CLONE}.call.cns \
  --out analysis/circlize_inputs/${PAIR}.cnv_segments.tsv \
  --call-threshold -0.5  # Loss only
```

#### 4. Circlize Plot Generation
**Required inputs:**
- `predict_off.tsv` (predicted off-target windows)
- `${PAIR}.obs_offtarget_predicted.tsv` (observed edits at predicted sites)
- `${PAIR}.sv_links.tsv` (SV links)
- `${PAIR}.cnv_segments.tsv` (CNV segments)
- `GRCh38.chrom.sizes`

**R script:**
```bash
Rscript scripts/plot_kim_circlize.R \
  --pair ${PAIR} \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --predicted analysis/circlize_inputs/predict_off.tsv \
  --observed analysis/circlize_inputs/${PAIR}.obs_offtarget_predicted.tsv \
  --sv-links analysis/circlize_inputs/${PAIR}.sv_links.tsv \
  --cnv-segments analysis/circlize_inputs/${PAIR}.cnv_segments.tsv \
  --out analysis/figures/${PAIR}.circos.pdf
```

#### 5. Makefile Automation
Create `Makefile` targets for one-command execution:
- `make stage3`: Run full pipeline (Mutect2 + Manta + CNVKit)
- `make annotate`: Run VEP annotation
- `make tracks`: Generate all circlize input tracks
- `make plot`: Generate Kim-style plots
- `make burden`: Compute burden summaries

#### 6. Full-Depth Cluster Run
Deploy to Helix cluster with full-depth data for final analysis.

---

## Troubleshooting

### VEP Annotation Path Issues

**Problem:** VEP can't find ClinVar/COSMIC files when using relative paths in `vep_custom_args`.

**Root cause:** Nextflow runs processes in `work/<hash>/`, where relative paths don't resolve.

**Solution 1 (preferred):** Use absolute paths in `vep_custom_args`.

**Solution 2:** Mount project directory in Docker/Singularity:
```groovy
docker {
  runOptions = "-v ${projectDir}:${projectDir}"
}
```

### VEP Cache Version Mismatch

**Problem:** VEP binary version doesn't match cache version.

**Check VEP version:** Look in `.nextflow.log` for `VEP version X.Y`.

**Solution:** Set `vep_cache_version` to match VEP binary version (e.g., 115 for VEP 115.2).

### Sample Naming Mismatches

**Problem:** VCF sample IDs have `P1_` prefix but callable bases table doesn't.

**Solution:** Strip prefix when looking up in tables:
```python
clone = clone_vcf.replace("P1_", "", 1)
```

### Empty Overlap Files (Subsampled Data)

**Expected:** Heavy downsampling (1/100 depth) + small predicted set → sparse overlaps.

**Diagnostic:** Use `bedtools closest -d` to inspect distances to nearest predicted site.

**Solution:** Run full-depth analysis or expand predicted windows with `bedtools slop`.

### macOS awk Variable Conflicts

**Problem:** `awk` treats `sub` as built-in function, causing syntax errors.

**Solution:** Rename variable to `subst`:
```bash
awk '{...; subst=$3 ">" $4; ...}'
```

---

## Reproducibility Checklist

- [ ] Pipeline version pinned: `nf-core/sarek -r 3.7.1`
- [ ] Reference genome: `GATK.GRCh38`
- [ ] VEP cache version documented: `115`
- [ ] COSMIC contig renaming applied (chr prefix)
- [ ] Absolute paths used in `vep_custom_args` or `${projectDir}` config
- [ ] Callable bases computed at DP≥15
- [ ] Cas-OFFinder search parameters recorded (≤2 mismatches, DNA/X bulges)
- [ ] Sample naming conventions documented
- [ ] All scripts committed to `scripts/`
- [ ] Environment YAML files committed to `envs/`
- [ ] Nextflow config files committed to `conf/`
- [ ] Params files committed to `params/`

---

## Citation

**Pipeline:**
- Ewels PA, et al. nf-core/sarek: Analysis pipeline to detect germline or somatic variants from whole genome or targeted sequencing. F1000Research. 2020.

**Reference Workflow:**
- Kim D, et al. Experimental and Molecular Medicine. 2025. doi:10.1038/s12276-025-01422-3

**Tools:**
- GATK Mutect2: Benjamin D, et al. bioRxiv. 2019.
- VEP: McLaren W, et al. Genome Biology. 2016.
- Manta: Chen X, et al. Bioinformatics. 2016.
- CNVkit: Talevich E, et al. PLOS Computational Biology. 2016.
- Cas-OFFinder: Bae S, et al. Bioinformatics. 2014.

---

**End of Protocol**
