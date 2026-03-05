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

  // Belt + suspenders: force the BWA MEM step to <= 12 threads
  withName: /.*BWAMEM1_MEM.*/ {
    cpus = 12
  }
}

docker {
  enabled = true

  // Force-mount the whole repo so VEP can see custom annotation VCFs passed as raw strings
  runOptions = "-v ${projectDir}:${projectDir}"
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

# Prepare annotation resources (ClinVar + COSMIC)
## 1. ClinVar (GRCh38) download + index

Pick a folder:
```bash
mkdir -p resources/annotation/clinvar
```

Download the current ClinVar VCF for GRCh38 (NCBI FTP is the canonical distribution; there are dated archives too).
```bash
curl -L -o resources/annotation/clinvar/clinvar.vcf.gz \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz

# If the .tbi exists, grab it (fast). If not, we'll create it below.
curl -L -o resources/annotation/clinvar/clinvar.vcf.gz.tbi \
  https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi || true
```

If you don’t already have tabix, install it (pick one):

Option 1 (conda):
```bash
conda install -c bioconda -c conda-forge htslib
```

Option 2 (brew):
```bash
brew install htslib
```

Create the index if it wasn’t downloadable:
```bash
tabix -p vcf resources/annotation/clinvar/clinvar.vcf.gz
```

## 2. COSMIC download + index (can’t be “one command”)

This is a selection of the publications from COSMIC. If you use COSMIC in your work, please cite our most recent article in any publications (Sondka et al., 2024). https://doi.org/10.1093/nar/gkad986 


COSMIC requires login and a license flow (non-commercial vs commercial). Download from their portal.

Go to COSMIC downloads and fetch a GRCh38 VCF export that matches what you want (often “Coding” and optionally “NonCoding”).

Put the file(s) here:
```bash
mkdir -p resources/annotation/cosmic
# Move your downloaded file(s) into:
# resources/annotation/cosmic/<something>.vcf.gz
```

### Go here for the ComsicCodingMuts: 
https://illumina.github.io/NirvanaDocumentation/data-sources/cosmic

### Go here for the CosmicNoncodingVariants:
https://cancer.sanger.ac.uk/cosmic/download/cosmic/v103/noncodingvariantsvcf


### Cosmic_NonCodingVariants_Vcf_v103_GRCh38.tar
#### Downloading using command line tools
**1. Generate an authentication string**
Before you begin, you need to generate an authentication string using your registered email address and COSMIC password. Combine the email address and password and then encode them in Base64.
```bash
echo 'email@example.com:mycosmicpassword' | base64
This request will return a response containing your Base64 encoded string.
```
Keep this authentication string as you will use it for all your downloads. Regenerate the string only if you change your COSMIC password.

**2. Obtain a download URL**
Make a request to the following URL, passing the authentication string from Step 1:
```bash
curl -H "Authorization: Basic <insert authorisation string from Step 1>" "https://cancer.sanger.ac.uk/api/mono/products/v1/downloads/scripted?path=grch38/cosmic/v103/VCF/Cosmic_NonCodingVariants_Vcf_v103_GRCh38.tar&bucket=downloads"
```
E.g.: 
```bash curl -H "Authorization: Basic ZW1haWxAZXhhbXBsZS5jb206bXljb3NtaWNwYXNzd29yZAo=" "https://cancer.sanger.ac.uk/api/mono/products/v1/downloads/scripted?path=GRCh37/actionability/v9/Actionability_AllData_Tsv_v9_GRCh37.tar&bucket=downloads"
```

**3. Download the data file**
```bash 
curl "Insert download link from step 2 between the quotes" --output <Name of the file>
```

E.g.: 
```bash
curl "https://cog.sanger.ac.uk/cosmic/GRCh37/actionability/v9/Actionability_AllData_Tsv_v9_GRCh37.tar?AWSAccessKeyId=KFGH85D9KLWKC34GSl88&Expires=1521726406&Signature=Jf834Ck0%8GSkwd87S7xkvqkdfUV8%3D" --output Actionability_AllData_Tsv_v9_GRCh37.tar
```

Please note: The download link is valid for one hour, and you do not need to supply the authentication header for this request.

### Cosmic_CodingVariants_Vcf_v103_GRCh38.tar
So apparently there was a small change: 
https://cog.sanger.ac.uk/cosmic-cms-production/documents/Download_Files__Change_Log_-_v99_Users.pdf:
*`CosmicCodingMuts.vcf` is split into two files: 
- `Cosmic_GenomeScreensMutant_v99_GRCh37.vcf` and 
- `Cosmic_CompleteTargetedScreensMutant_v99_GRCh37.vcf` Mutations with samples in both targeted and genome screens have been added to the genome screens file only to avoid duplication*
Moreover, there are now also **normalised** versions for each VCF file available:
VCF file of all coding variants (normalized) in the current release. The file
has the variants 5' shifted as per the VCF standard, and the info part contains
the 3' shifted syntaxes for cds and genome, along with the unshifted variants
in the OLD_VARIANT field.


-> so bascially I will need both files.

--> https://cancer.sanger.ac.uk/cosmic/download/cosmic/v103/genomescreensmutantvcf

### Next need to index the files: 
```bash 
tabix -p vcf resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.vcf.gz
tabix -p vcf resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.vcf.gz
tabix -p vcf resources/annotation/cosmic/Cosmic_NonCodingVariants_Normal_v103_GRCh38.vcf.gz
```


## 3. Tell Sarek how to add ClinVar/COSMIC fields (SnpSift DB sheet)
Sarek supports SnpSift annotation using a CSV “database samplesheet”. This is exactly meant for “dbSNP/gnomAD/ClinVar-like VCF annotation”.

Create:
```bash
mkdir -p resources/annotation/snpsift
```

Now make this file:
```bash
cat > resources/annotation/snpsift/snpsift_databases.csv << 'CSV'
vcf,tbi,fields,prefix,vardb
resources/annotation/clinvar/clinvar.chr.vcf.gz,resources/annotation/clinvar/clinvar.chr.vcf.gz.tbi,CLNSIG;CLNREVSTAT;CLNDN;ALLELEID,ClinVar_,
resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz.tbi,GENE;LEGACY_ID;HGVSG;HGVSC;HGVSP;GENOME_SCREEN_SAMPLE_COUNT,COSMIC_GS_,
resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.chr.vcf.gz.tbi,GENE;LEGACY_ID;HGVSG;HGVSC;HGVSP;TARGETED_SCREEN_SAMPLE_COUNT,COSMIC_TS_,
resources/annotation/cosmic/Cosmic_NonCodingVariants_Normal_v103_GRCh38.chr.vcf.gz,resources/annotation/cosmic/Cosmic_NonCodingVariants_Normal_v103_GRCh38.chr.vcf.gz.tbi,GENE;LEGACY_ID;HGVSG;SO_TERM;SAMPLE_COUNT;TIER;IS_CANONICAL,COSMIC_NC_,
CSV
```

Two important notes:

The ClinVar INFO keys above are common in ClinVar VCFs, but you can confirm with:
```bash
bcftools view -h resources/annotation/clinvar/clinvar.vcf.gz | grep '^##INFO' | head
```

COSMIC INFO keys vary by export. Confirm with:
```bash
bcftools view -h resources/annotation/cosmic/CosmicCodingMuts.vcf.gz | grep '^##INFO' | head
```

If COSMIC_ID;GENE;LEGACY_ID don’t exist, replace them with whatever COSMIC actually provides.

Also run the following test 

Confirm contig naming matches your Mutect2 VCFs

If one uses chr1 and the other uses 1, exact-match annotation will silently “work” and annotate nothing.
```bash
zcat -f results_smoke_mutect2/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
zcat -f resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
zcat -f resources/annotation/clinvar/clinvar.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
```
Both should look like `chr1`, not one `1` and one `chr1`.

### How to fix it: rename `COSMIC` and `ClinVar` contigs to `chr*` with bcftools annotate
This is clean and preserves everything.

1) Make a contig rename map

Create `resources/annotation/cosmic/rename_chr.map`:
```bash

```

Create `resources/annotation/clinvar/rename_chr.map`:
```bash
mkdir -p resources/annotation/clinvar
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
```


2) Rename + reindex each COSMIC & ClinVar VCF

Run these (adjust paths if your filenames differ):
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

# ClinVar
IN="resources/annotation/clinvar/clinvar.vcf.gz"
OUT="resources/annotation/clinvar/clinvar.chr.vcf.gz"

bcftools annotate --rename-chrs resources/annotation/clinvar/rename_chr.map -Oz -o "$OUT" "$IN"
tabix -f -p vcf "$OUT"
```


3) Verify the contigs now match
```bash
zcat -f "$OUT" | grep -v '^#' | head -n 1 | cut -f1
```

```bash
zcat -f results_smoke_mutect2/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
zcat -f resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
zcat -f resources/annotation/clinvar/clinvar.chr.vcf.gz | grep -v '^#' | head -n 1 | cut -f1
```

# should print: chr1


## 4. Build an “annotation-only” input samplesheet from your Mutect2 VCFs

Sarek can start at `--step annotate` using a CSV with at least: `patient,sample,vcf`.

First, find the Mutect2 filtered VCFs you want to annotate:
```bash
find results_smoke_mutect2 -name "*mutect2*filtered*.vcf.gz" | sort
```

Now generate an annotation samplesheet automatically:
```bash
mkdir -p samplesheets

python3 - << 'PY' > samplesheets/annotate_mutect2_vcfs.csv
import os, subprocess

cmd = ["find", "results_smoke_mutect2", "-type", "f", "-name", "*mutect2*filtered*.vcf.gz"]
vcfs = subprocess.check_output(cmd, text=True).strip().splitlines()
vcfs = [os.path.normpath(v) for v in vcfs if v.strip()]

if not vcfs:
    raise SystemExit("No mutect2 filtered VCFs found under results_smoke_mutect2/")

print("patient,sample,vcf")
for v in sorted(vcfs):
    pair = os.path.basename(os.path.dirname(v))
    print(f"pairs,{pair},{v}")
PY
```

## 5. Create a Sarek params file for “annotate-only” (VEP + SnpSift)

Make:
```bash
mkdir -p params
mkdir -p resources/cache/vep_cache
```

Create `params/sarek_annotate_vep_custom.yml`:
```bash

cat > params/sarek_annotate_vep_custom.yml << 'YAML'
input: "samplesheets/annotate_mutect2_vcfs.csv"
outdir: "results_smoke_annotated"
genome: "GATK.GRCh38"

# Annotation-only mode
step: "annotate"

# Only VEP here (snpsift is not a valid --tools option in Sarek 3.7.1)
tools: "vep"

# VEP cache handling
download_cache: true #change to false once you have downloaded it once
outdir_cache: "resources/cache"
vep_cache: "resources/cache/vep_cache"
vep_species: "homo_sapiens"
vep_genome: "GRCh38"
vep_cache_version: 115

# Custom annotations added by VEP itself (exact matching)
# NOTE: these files must be bgzipped + tabix indexed and contig names must match your Mutect2 VCFs (chr-prefixed).
vep_custom_args: >
  --custom file=resources/annotation/clinvar/clinvar.vcf.gz,short_name=ClinVar,format=vcf,type=exact,coords=0,fields=CLNSIG%CLNREVSTAT%CLNDN%ALLELEID
  --custom file=resources/annotation/cosmic/Cosmic_GenomeScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,short_name=COSMIC_GS,format=vcf,type=exact,coords=0,fields=GENE%LEGACY_ID%HGVSG%HGVSC%HGVSP%GENOME_SCREEN_SAMPLE_COUNT
  --custom file=resources/annotation/cosmic/Cosmic_CompleteTargetedScreensMutant_Normal_v103_GRCh38.chr.vcf.gz,short_name=COSMIC_TS,format=vcf,type=exact,coords=0,fields=GENE%LEGACY_ID%HGVSG%HGVSC%HGVSP%TARGETED_SCREEN_SAMPLE_COUNT
YAML
```

The cache parameters and the `--download_cache` mechanism are part of Sarek’s recommended way to handle VEP/SnpEff caches.

## 6. Run it (annotation-only, should be way faster than your 3h Mutect2 run)
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_annotate_vep_custom.yml \
  -resume
```

## 7. Confirm the annotations appeared

Find an annotated VCF in results_smoke_annotated and look for VEP’s CSQ definition including your custom fields:

1. Find annotated VCFs
```bash
find results_smoke_annotated -name "*.vcf.gz" | head -n 5
VCF="PUT_ONE_OF_THE_OUTPUT_VCFS_HERE"
```
2. Inspect header for CSQ definition + custom fields
```bash
bcftools view -h results_smoke_annotated/annotation/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered_VEP.ann.vcf.gz 2>/dev/null | grep -E 'ID=CSQ|ClinVar|COSMIC' | head -20
```

**What you want to see:**
- `CSQ` header exists
- `ClinVar`, `COSMIC_GS`, `COSMIC_TS` fields appear in the CSQ format description (or otherwise show up in VEP output fields)

If not, do not continue. Fix it now. Human tradition is to notice missing annotations after making twelve figures.


## 8. Make a flat annotated variant table per clone/pair

You already have `scripts/mutect2_vcf_to_table.py`. Next step is to extend or wrap it so it can also pull annotation fields from VEP output.

You need a table with at least:
- `pair` / `sample`
- `chrom`, `pos`, `ref`, `alt`
- `variant_type` (`SNV` / `INDEL`)
- `substitution` (for SNVs)
- `FILTER`, `VAF` (or tumor AF)
- `consequence`, `gene`, `impact` (from VEP)
- `ClinVar_*` fields (if present)
- `COSMIC_*` hit flags / counts (if present)

Practical extraction options

```bash
VCF=$(find results_smoke_annotated -name "*_VEP.ann.vcf.gz" | head -1)
PAIR=$(basename "$VCF" .mutect2.filtered_VEP.ann.vcf.gz | sed 's/_VEP\.ann$//')
mkdir -p analysis/tables analysis/circos analysis/circlize_inputs analysis/tmp
echo "$VCF"
echo "$PAIR"
```

**bcftools +split-vep**

#### 1. First inspect which CSQ fields you actually have
```bash
bcftools +split-vep results_smoke_annotated/annotation/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered_VEP.ann.vcf.gz -l | head -80
```
Or:
```bash
bcftools +split-vep "$VCF" -l | tee analysis/tmp/${PAIR}.csq_fields.txt | head -80
```

Your VEP custom annotations (ClinVar/COSMIC) should have created additional CSQ subfields, but the names can vary depending on how VEP emitted them.

That lists CSQ fields. Then extract a TSV.

Option B (more robust for your repo): update your Python parser

Parse the CSQ header format, split INFO/CSQ, and flatten the first/most severe transcript per variant (or keep one row per transcript if you want detail).

I’d recommend:
- one variant-level table (collapsed transcript annotations)
- one transcript-level table (optional, for debugging)

#### 2. **Transcript-level table** (one row per variant-transcript annotation)
This is the full table. It is larger, but it is the debug truth and useful when you later wonder why one variant got a weird consequence.

**Recommended output columns**
- Variant identity: CHROM POS REF ALT
- Basic call info: FILTER, maybe QUAL
- Sample AF (optional but useful)
- Transcript-level VEP fields: Consequence, IMPACT, SYMBOL, Gene, Feature, BIOTYPE, EXON, HGVSc, HGVSp, etc.
- ClinVar/COSMIC custom subfields (whatever your CSQ contains)

**Command (transcript-level TSV):**
This uses -d (duplicate rows per transcript) and %CSQ expanded with -A tab.

Setup variables (once):
```bash
VCF=$(find results_smoke_annotated -name "*_VEP.ann.vcf.gz" | head -1)
PAIR=$(basename "$VCF" .mutect2.filtered_VEP.ann.vcf.gz)
mkdir -p analysis/tables analysis/tmp
echo "$VCF"
echo "$PAIR"
```

```bash
(
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t' "CHROM" "POS" "REF" "ALT" "FILTER" "QUAL" "VARIANT_KEY" "SAMPLES_AF"
  bcftools +split-vep "$VCF" -l | awk -F'\t' '{print $2}' | paste -sd $'\t' -
  printf '\n'
  bcftools +split-vep "$VCF" \
    -d -A tab -u \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t%CHROM:%POS:%REF:%ALT\t[%AF]\t%CSQ\n'
) > "analysis/tables/${PAIR}.transcript_level.tsv"
```

What this does
- `-d` duplicates rows so each transcript annotation becomes its own row
- `-A tab` expands `%CSQ` into tab-separated columns
- header is built dynamically from `+split-vep -l`, so it matches your actual CSQ schema

Quick check:
```bash
head -5 "analysis/tables/${PAIR}.transcript_level.tsv" | cut -f1-20
wc -l "analysis/tables/${PAIR}.transcript_level.tsv"
```

#### 3. **Variant-level table** (one row per variant, collapsed transcript annotation)
This is the one you use for burden summaries.

Since your custom fields are confirmed, we can request them explicitly.

You need a clean one-row-per-variant table for burden summaries. The easiest strategy is:
- use `+split-vep -s worst` to choose the most severe transcript annotation
- print only the fields you care about

This is exactly what `-s worst` is for.

```bash
(
  printf '%s\n' "CHROM	POS	REF	ALT	FILTER	QUAL	VARIANT_KEY	SAMPLES_AF	Consequence	IMPACT	SYMBOL	Gene	Feature_type	Feature	BIOTYPE	EXON	INTRON	HGVSc	HGVSp	ClinVar	ClinVar_CLNSIG	ClinVar_CLNREVSTAT	ClinVar_CLNDN	ClinVar_ALLELEID	COSMIC_GS	COSMIC_GS_GENE	COSMIC_GS_LEGACY_ID	COSMIC_GS_HGVSG	COSMIC_GS_HGVSC	COSMIC_GS_HGVSP	COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT	COSMIC_TS	COSMIC_TS_GENE	COSMIC_TS_LEGACY_ID	COSMIC_TS_HGVSG	COSMIC_TS_HGVSC	COSMIC_TS_HGVSP	COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT"
  bcftools +split-vep "$VCF" \
    -s worst -u \
    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t%CHROM:%POS:%REF:%ALT\t[%AF]\t%Consequence\t%IMPACT\t%SYMBOL\t%Gene\t%Feature_type\t%Feature\t%BIOTYPE\t%EXON\t%INTRON\t%HGVSc\t%HGVSp\t%ClinVar\t%ClinVar_CLNSIG\t%ClinVar_CLNREVSTAT\t%ClinVar_CLNDN\t%ClinVar_ALLELEID\t%COSMIC_GS\t%COSMIC_GS_GENE\t%COSMIC_GS_LEGACY_ID\t%COSMIC_GS_HGVSG\t%COSMIC_GS_HGVSC\t%COSMIC_GS_HGVSP\t%COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT\t%COSMIC_TS\t%COSMIC_TS_GENE\t%COSMIC_TS_LEGACY_ID\t%COSMIC_TS_HGVSG\t%COSMIC_TS_HGVSC\t%COSMIC_TS_HGVSP\t%COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT\n'
) > "analysis/tables/${PAIR}.variant_level.tsv"
```

#### 4. Optional but strongly recommended: Split SAMPLES_AF into explicit columns (WT_AF, CLONE_AF)
Right now `SAMPLES_AF` will be a comma-separated string in VCF sample order. Useful, but annoying.

First check sample order in the VCF:
```bash
bcftools query -l "$VCF"
```
Assume it prints:
1. `240702-hiPSC-wt`
2. `240702-hiPSC-O2ko-O8`

Then split the AF field accordingly:
```bash
awk 'BEGIN{FS=OFS="\t"}
NR==1 {print $0,"CLONE_AF","WT_AF"; next}
{
  n=split($8,a,",");   # column 8 = SAMPLES_AF
  clone_af=(n>=1 ? a[1] : ".");
  wt_af=(n>=2 ? a[2] : ".");
  print $0,clone_af,wt_af
}' "analysis/tables/${PAIR}.variant_level.tsv" \
> "analysis/tables/${PAIR}.variant_level.with_af.tsv"
```

Quick check:
```bash
head -5 "analysis/tables/${PAIR}.variant_level.with_af.tsv"
```


**One more quick check (worth doing):**
Make sure %AF is actually meaningful for your Mutect2 annotated VCF and not empty in lots of rows.
```bash
cut -f8 "analysis/tables/${PAIR}.variant_level.tsv" | sed -n '1,10p'
```

If you see lots of . or empty values, we can switch to extracting from:
- %AD
- %AF from a specific sample with bcftools query -s
- or parse FORMAT fields directly from the original Mutect2 VCF and join by VARIANT_KEY

But if %AF is populated, you are in good shape.



## 9. Build the core burden summary (the thing you actually care about)

For each clone-vs-WT pair, compute:
- total variants
- total SNVs
- total indels
- C>T count
- optional G>A count (strand complement)
- CBE_signature_count = C>T + G>A
- fraction CBE-like among SNVs
- VAF summary stats (median, distribution)
- callable bases (from mosdepth)
- normalized burden (per callable Gb)

You already have the callable-base script and mosdepth outputs in mind, so this is the right time to run it.


#### A. Define the burden metrics clearly

For each clone-vs-WT pair, compute at minimum:

**Raw counts**
- `n_total`
- `n_snv`
- `n_indel`
- `n_ct` (C>T)
- `n_ga` (G>A, strand complement often relevant for CBE)
- `n_cbe_signature = n_ct + n_ga`
- `frac_cbe_among_snv = n_cbe_signature / n_snv`

**VAF metrics (clone sample)**
- `vaf_median`
- `vaf_mean`
- `vaf_p10`, `vaf_p90` (optional)
- `vaf_n_nonmissing`

Normalized burden
- `callable_bases`
- `callable_Gb = callable_bases / 1e9`
- `snv_per_callable_Gb`
- `indel_per_callable_Gb`
- `cbe_sig_per_callable_Gb`

**Optional annotation-derived**
- `n_clinvar_hit`
- `n_cosmic_hit`
- `n_protein_altering` (e.g., missense/frameshift/stop gained/splice)

#### B. Create a burden summary from the variant-level TSV

Here is a working Python script you can add as `scripts/build_burden_summary.py`.
```python
#!/usr/bin/env python3
import argparse
import csv
import math
import statistics
from pathlib import Path

def parse_float(x):
    try:
        if x in (None, "", ".", "NA"):
            return None
        return float(x)
    except Exception:
        return None

def quantile(vals, q):
    if not vals:
        return None
    vals = sorted(vals)
    if len(vals) == 1:
        return vals[0]
    pos = (len(vals)-1) * q
    lo = math.floor(pos)
    hi = math.ceil(pos)
    if lo == hi:
        return vals[int(pos)]
    return vals[lo] + (vals[hi]-vals[lo]) * (pos-lo)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--in-tsv", required=True, help="Variant-level TSV (one row per variant)")
    ap.add_argument("--pair", required=True)
    ap.add_argument("--callable-bases-tsv", required=False,
                    help="TSV with at least columns: pair,callable_bases OR sample,callable_bases")
    ap.add_argument("--clone-af-col", default="CLONE_AF", help="Column containing clone AF")
    ap.add_argument("--out-tsv", required=True)
    args = ap.parse_args()

    in_path = Path(args.in_tsv)

    rows = []
    with in_path.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            rows.append(r)

    n_total = len(rows)
    n_snv = 0
    n_indel = 0
    n_ct = 0
    n_ga = 0
    n_clinvar = 0
    n_cosmic = 0
    n_protein_altering = 0
    afs = []

    protein_terms = {
        "missense_variant", "frameshift_variant", "stop_gained",
        "stop_lost", "start_lost", "splice_acceptor_variant",
        "splice_donor_variant", "inframe_insertion", "inframe_deletion",
        "protein_altering_variant"
    }

    for r in rows:
        ref = r.get("REF", "")
        alt = r.get("ALT", "")
        csq = (r.get("Consequence") or "").strip()
        clin = (r.get("ClinVar_CLNSIG") or ".").strip()
        cosmic_gs = (r.get("COSMIC_GS_GENE") or ".").strip()
        cosmic_ts = (r.get("COSMIC_TS_GENE") or ".").strip()

        # Variant type
        if len(ref) == 1 and len(alt) == 1 and "," not in alt:
            n_snv += 1
            sub = f"{ref}>{alt}"
            if sub == "C>T":
                n_ct += 1
            if sub == "G>A":
                n_ga += 1
        else:
            n_indel += 1

        # ClinVar/COSMIC hit flags
        if clin not in ("", ".", "NA"):
            n_clinvar += 1
        if (cosmic_gs not in ("", ".", "NA")) or (cosmic_ts not in ("", ".", "NA")):
            n_cosmic += 1

        # Consequence may be ampersand-separated
        csq_terms = set([x for x in csq.replace(",", "&").split("&") if x])
        if csq_terms & protein_terms:
            n_protein_altering += 1

        # AF
        af = parse_float(r.get(args.clone_af_col))
        if af is not None:
            afs.append(af)

    n_cbe_signature = n_ct + n_ga
    frac_cbe_among_snv = (n_cbe_signature / n_snv) if n_snv else None

    callable_bases = None
    if args.callable_bases_tsv:
        with open(args.callable_bases_tsv) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for r in reader:
                key = r.get("pair") or r.get("sample")
                if key == args.pair:
                    try:
                        callable_bases = int(float(r["callable_bases"]))
                    except Exception:
                        callable_bases = None
                    break

    callable_gb = (callable_bases / 1e9) if callable_bases else None
    snv_per_gb = (n_snv / callable_gb) if callable_gb else None
    indel_per_gb = (n_indel / callable_gb) if callable_gb else None
    cbe_per_gb = (n_cbe_signature / callable_gb) if callable_gb else None

    out = {
        "pair": args.pair,
        "n_total": n_total,
        "n_snv": n_snv,
        "n_indel": n_indel,
        "n_ct": n_ct,
        "n_ga": n_ga,
        "n_cbe_signature": n_cbe_signature,
        "frac_cbe_among_snv": frac_cbe_among_snv if frac_cbe_among_snv is not None else ".",
        "n_clinvar_hit": n_clinvar,
        "n_cosmic_hit": n_cosmic,
        "n_protein_altering": n_protein_altering,
        "vaf_n_nonmissing": len(afs),
        "vaf_mean": (statistics.mean(afs) if afs else "."),
        "vaf_median": (statistics.median(afs) if afs else "."),
        "vaf_p10": (quantile(afs, 0.10) if afs else "."),
        "vaf_p90": (quantile(afs, 0.90) if afs else "."),
        "callable_bases": callable_bases if callable_bases is not None else ".",
        "callable_Gb": callable_gb if callable_gb is not None else ".",
        "snv_per_callable_Gb": snv_per_gb if snv_per_gb is not None else ".",
        "indel_per_callable_Gb": indel_per_gb if indel_per_gb is not None else ".",
        "cbe_signature_per_callable_Gb": cbe_per_gb if cbe_per_gb is not None else ".",
    }

    out_path = Path(args.out_tsv)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=list(out.keys()), delimiter="\t")
        writer.writeheader()
        writer.writerow(out)

if __name__ == "__main__":
    main()
```

**Run it (single pair):**
- Note that we have two files of `callable_bases`, 1. the `dp15`and the more permissive `dp1`which we will use for testing here.
- Make sure to call the `dp15`in the full analysis run.
- We now need to transform the `callable_bases_dp1.csv`(and `dp15`) into `.tsv`format.

Make a TSV version the script can read without modification:
**for dp1:**
```bash
python - <<'PY'
import pandas as pd

inp = "analysis/callable_bases_dp1.csv"
out = "analysis/tables/callable_bases_dp1.tsv"

df = pd.read_csv(inp)
df.to_csv(out, sep="\t", index=False)
print("Wrote:", out)
print("Columns:", list(df.columns))
print(df.head())
PY
```

**for dp15:**
```bash
python - <<'PY'
import pandas as pd

inp = "analysis/callable_bases_dp15.csv"
out = "analysis/tables/callable_bases_dp15.tsv"

df = pd.read_csv(inp)
df.to_csv(out, sep="\t", index=False)
print("Wrote:", out)
print("Columns:", list(df.columns))
print(df.head())
PY
```

**Create a pair-keyed callable file that your burden script expects:**
Since you have two sample rows (clone + WT), you need to decide how to combine them into one denominator for the pair.
Use the minimum of the two callable bases (approximate intersection).
This avoids pretending you called variants in bases that were only callable in one of the two samples.

Script: build `analysis/tables/callable_bases.tsv` for the current pair

This:
- reads the two sample names from the VCF
- strips `P1_` from them
- looks up both samples in your callable table
- writes the **pair-keyed** callable bases (min of clone + WT)

run with the currentl variable set:
```bash
export VCF="$VCF"
export PAIR="$PAIR"
```

1. **for `dp15`**:
```bash
python - <<'PY'
import pandas as pd
import subprocess
import os, sys

VCF = os.environ.get("VCF")
PAIR = os.environ.get("PAIR")
CALLABLE_TSV = "analysis/tables/callable_bases_dp15.tsv"
OUT = "analysis/tables/callable_bases_dp15.tsv"

if not VCF or not PAIR:
    raise SystemExit("Set env vars VCF and PAIR first")

# Get sample names from VCF header
samples = subprocess.check_output(["bcftools", "query", "-l", VCF], text=True).strip().splitlines()
if len(samples) < 2:
    raise SystemExit(f"Expected 2 samples in VCF, got: {samples}")

clone_vcf = samples[0]
wt_vcf = samples[1]

# Strip patient prefix to match callable table naming (your callable names don't have P1_)
def strip_prefix(s):
    return s.replace("P1_", "", 1)

clone = strip_prefix(clone_vcf)
wt = strip_prefix(wt_vcf)

df = pd.read_csv(CALLABLE_TSV, sep="\t")
if "sample" not in df.columns or "callable_bases" not in df.columns:
    raise SystemExit(f"Callable TSV must have columns sample, callable_bases. Found: {list(df.columns)}")

m = dict(zip(df["sample"].astype(str), df["callable_bases"]))
if clone not in m:
    raise SystemExit(f"Clone sample '{clone}' not found in {CALLABLE_TSV}. Available: {list(m)[:5]} ...")
if wt not in m:
    raise SystemExit(f"WT sample '{wt}' not found in {CALLABLE_TSV}. Available: {list(m)[:5]} ...")

clone_cb = int(m[clone])
wt_cb = int(m[wt])

pair_cb = min(clone_cb, wt_cb)   # conservative approximation of intersection
out = pd.DataFrame([{"pair": PAIR, "callable_bases": pair_cb,
                     "clone_sample": clone_vcf, "wt_sample": wt_vcf,
                     "clone_callable_bases": clone_cb, "wt_callable_bases": wt_cb}])

out.to_csv(OUT, sep="\t", index=False)
print(out)
PY
```

2. **for `dp1`**:
```bash
python - <<'PY'
import pandas as pd
import subprocess
import os, sys

VCF = os.environ.get("VCF")
PAIR = os.environ.get("PAIR")
CALLABLE_TSV = "analysis/tables/callable_bases_dp1.tsv"
OUT = "analysis/tables/callable_bases_dp1.tsv"

if not VCF or not PAIR:
    raise SystemExit("Set env vars VCF and PAIR first")

# Get sample names from VCF header
samples = subprocess.check_output(["bcftools", "query", "-l", VCF], text=True).strip().splitlines()
if len(samples) < 2:
    raise SystemExit(f"Expected 2 samples in VCF, got: {samples}")

clone_vcf = samples[0]
wt_vcf = samples[1]

# Strip patient prefix to match callable table naming (your callable names don't have P1_)
def strip_prefix(s):
    return s.replace("P1_", "", 1)

clone = strip_prefix(clone_vcf)
wt = strip_prefix(wt_vcf)

df = pd.read_csv(CALLABLE_TSV, sep="\t")
if "sample" not in df.columns or "callable_bases" not in df.columns:
    raise SystemExit(f"Callable TSV must have columns sample, callable_bases. Found: {list(df.columns)}")

m = dict(zip(df["sample"].astype(str), df["callable_bases"]))
if clone not in m:
    raise SystemExit(f"Clone sample '{clone}' not found in {CALLABLE_TSV}. Available: {list(m)[:5]} ...")
if wt not in m:
    raise SystemExit(f"WT sample '{wt}' not found in {CALLABLE_TSV}. Available: {list(m)[:5]} ...")

clone_cb = int(m[clone])
wt_cb = int(m[wt])

pair_cb = min(clone_cb, wt_cb)   # conservative approximation of intersection
out = pd.DataFrame([{"pair": PAIR, "callable_bases": pair_cb,
                     "clone_sample": clone_vcf, "wt_sample": wt_vcf,
                     "clone_callable_bases": clone_cb, "wt_callable_bases": wt_cb}])

out.to_csv(OUT, sep="\t", index=False)
print(out)
PY
```


Make sure to replace the `dp1`file with `dp15`for the complete analysis:
```bash
python scripts/build_burden_summary.py \
  --in-tsv analysis/tables/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.variant_level.with_af.tsv \
  --pair "$PAIR" \
  --callable-bases-tsv analysis/tables/callable_bases_dp1.tsv \
  --clone-af-col CLONE_AF \
  --out-tsv "analysis/tables/${PAIR}.burden_summary.tsv"
```

#### C. Build a cohort summary across pairs
Once you have one summary per pair, concatenate them:
```bash
python - <<'PY'
import glob, pandas as pd
files = sorted(glob.glob("analysis/tables/*.burden_summary.tsv"))
dfs = [pd.read_csv(f, sep="\t") for f in files]
if dfs:
    out = pd.concat(dfs, ignore_index=True)
    out.to_csv("analysis/tables/cohort_burden_summary.tsv", sep="\t", index=False)
    print(out)
else:
    print("No burden summaries found")
PY
```


## 10. Generate the observed off-target track (Mutect2 calls restricted to predicted sites)
see further below for details on this
This is where your Cas-OFFinder work becomes useful instead of decorative.

1. Predicted sites
- Convert all Cas-OFFinder outputs to BED (you already did)
- Apply your plotting subset filters (≤2 mismatches, DNA/X bulges, etc.)
- Merge to predict_off.bed

2. Observed variants from Mutect2
- Convert filtered Mutect2 VCF to BED/TSV, then intersect with predicted sites.

Example (variant BED):
```bash
bcftools view -f PASS <mutect2.filtered.vcf.gz> \
  | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' \
  | awk 'BEGIN{OFS="\t"}{
      start=$2-1; end=$2;
      if(length($3)>1 || length($4)>1){ end=$2+length($3)-1 }  # rough indel span
      print $1,start,end,$3,$4
    }' > analysis/circos/obs_off_raw.bed
```

#### Convert observed Mutect2 calls to a BED/TSV with a stable variant key:

Use the Mutect2 filtered VCF for the same pair (not the annotated VCF, unless you prefer one source for everything).
```bash
MUTECT_VCF=$(find results_smoke_kim/variant_calling/mutect2/240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt/ -name 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt.mutect2.filtered.vcf.gz | head -1)
# If not found, point directly to the file.
```

Create an observed variant TSV (good for joins) and BED (good for intersections):
```bash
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

# BED (0-based, half-open), anchored at POS for both SNVs + indels
awk 'BEGIN{FS=OFS="\t"} NR>1{
  chr=$1; pos=$2+0; ref=$3; alt=$4; key=$5; cls=$6; subst=$7;
  start=pos-1;
  end=pos;
  print chr,start,end,key,cls,subst
}' "analysis/circos/${PAIR}.obs_variants.tsv" \
> "analysis/circos/${PAIR}.obs_variants.bed"
```

Why anchor indels at POS instead of spanning REF length?

Because for this track you mostly care about location, not exact event span, and VCF indel representation can be messy. You can always build a separate indel-span BED later if needed.



#### Intersect observed variants with predicted off-target windows
```bash
bedtools intersect \
  -wa -wb \
  -a "analysis/circos/${PAIR}.obs_variants.bed" \
  -b analysis/circos/predict_off.bed \
  > "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv"
```
This gives you the “observed edits at predicted off-target loci” layer for the Kim-style figure and a much cleaner burden subset.

#### Turn this into a clean plotting TSV
```bash
{
  printf "sample\tchr\tpos\tref\talt\tvariant_key\tclass\tsubstitution\tpred_chr\tpred_start\tpred_end\tis_cbe_like\n"
  awk 'BEGIN{FS=OFS="\t"}
    NR==FNR {  # load observed TSV into map by key
      if (NR==1) next;
      key=$5;
      obs[key]=$0;
      next
    }
    {
      key=$4;        # from observed BED part
      split(obs[key], a, "\t");
      # a: chr,pos,ref,alt,key,class,sub
      cbe=((a[7]=="C>T" || a[7]=="G>A") ? 1 : 0);
      print "'"$PAIR"'", a[1],a[2],a[3],a[4],a[5],a[6],a[7], $7,$8,$9,cbe
    }' "analysis/circos/${PAIR}.obs_variants.tsv" "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv"
} > "analysis/circlize_inputs/${PAIR}.obs_offtarget_predicted.tsv"
```
That file is your observed off-target track input.

#### Optional summary metrics you probably want

From the overlap TSV, compute:
- number of observed variants overlapping predicted sites
- number of CBE-like (C>T/G>A) overlapping predicted sites
- fraction of all calls that overlap predicted sites
- fraction of CBE-like calls that overlap predicted sites


Quick one-liner:
```bash
awk 'BEGIN{FS=OFS="\t"} NR==1{next}
{
  n++;
  if($12==1) cbe++;
}
END{
  print "n_overlap=" n;
  print "n_overlap_cbe_like=" cbe;
}' "analysis/circlize_inputs/${PAIR}.obs_offtarget_predicted.tsv"
```

## 11. Generate SV and CNV tracks (for the circular plot)

You already planned this. Now actually run it.

#### Input

Manta somatic SV VCF for the same pair:
```bash
MANTA_VCF=$(find results_stage3 -name "${PAIR}.manta.somatic_sv.vcf.gz" | head -1)
echo "$MANTA_VCF"
```
Option 1 (recommended): use your parser script

You already have scripts/manta_bnd_to_links.py, which is exactly the right thing.

**SV links (Manta BND)**
```bash
python scripts/manta_bnd_to_links.py \
  --vcf <manta_somatic_sv.vcf.gz> \
  --out analysis/circlize_inputs/sv_links.tsv \
  --pass_only
```

**CNV segments (CNVKit)**
Extract loss segments from `*.call.cns` into:
```plain text
sample  chr  start  end  call
```
Keep losses only (or both loss/gain if you want a busier plot and less legibility, which is also a choice).

## 12. Build the circlize inputs and generate the Kim-style plot

By now you should have these:
- predict_off.tsv
- obs_edits.cbe.tsv (or all edits)
- sv_links.tsv
- cnv_segments.tsv
- GRCh38.chrom.sizes

Then run your plot_kim_circlize.R.

Start with one clone/pair and make it look right first. Do not batch-generate 30 ugly plots and call it progress.


## 13. Do two quick biological sanity checks (seriously)

Before you trust any summary:

**Check 1: mutation spectrum**
Do you actually see enrichment of expected CBE-like changes (C>T / G>A) in edited clones vs WT background?

**Check 2: VAF distribution**
Are the VAFs plausible for a clonal/isogenic line and the way you called variants?
- weird spikes near 0 or 1 can indicate filtering/representation issues
- clone-specific artifacts often look different from diffuse background noise

These checks save days.


## 14. Freeze outputs for reproducibility
Now that annotation works, lock down the run:
- keep the params/sarek_annotate_vep_custom.yml that worked
- note the actual VEP container version (115.2 from your log)
- record cache version (115)
- update your full reproducibility README with the path fix (absolute paths / ${projectDir} config-based approach)

This is exactly the kind of detail people forget and then “mysteriously” fail to reproduce later.





With VEP + SnpSift annotation, your downstream can additionally read:

VEP’s CSQ (or equivalent) consequence fields (gene, consequence, impact, etc.)

SnpSift-added INFO tags like ClinVar_CLNSIG, COSMIC_COSMIC_ID (prefix depends on your CSV prefix column).

So you’d typically add:
- “count variants that hit coding exons”
- “count variants flagged Pathogenic/Likely_pathogenic in ClinVar”
- “count variants present in COSMIC”
- “restrict to high-confidence + exonic + not-in-ClinVar benign” (whatever your paper needs)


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

### Manta and CNVkit outputs 
- **Manta** -> observed SVs -> somatic SV VCF 
```php-template
results_smoke_kim/variant_calling/manta/<tumor_vs_normal>/<tumor_vs_normal>.manta.somatic_sv.vcf.gz
```
- **CNVKit** -> observed CNV segments -> segments are here
```php-template
results_smoke_kim/variant_calling/cnvkit/<tumor_vs_normal>/<tumor>.call.cns
```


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


**Option C:** Python-only (portable, good for plotting) -> **we need this to fully reproduce the circos plots**
Make a conda env (envs/circos.yml) and commit it:
``` yaml
name: wgs-circos
channels: [conda-forge, bioconda]
dependencies:
  - python=3.11
  - pandas
  - cyvcf2
  - pyyaml
  - matplotlib
  - numpy
  - bedtools
  - circos
  - cas-offinder
```

Then:
```bash
conda install -n base -c conda-forge mamba
```

```bash
mamba env create -f envs/circos.yml
eval "$(mamba shell hook --shell zsh)"
mamba activate wgs-offtarget
```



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

and we will stick to the Zhang et al. settings at least for running the analysis. 

I've now added the Cas-OFFinder outputs in `resources/casoffinder/`
- `OCaR2-W76X_casoffinder_3mm_1DNA_1RNA.txt`
- `TPC1-e3-SD_casoffinder_3mm_1DNA_1RNA.txt`
- `TPC2-e5-SA_casoffinder_3mm_1DNA_1RNA.txt`

For plotting though, we will use the following settings:
- up to 2 nucleotide mismatches 
- DNA buldge up to 1 nucleotide 

Hence we will filter for ≤2 mismatches and only DNA or no buldges (DNA or X), which we will script further down below.

***Overview***
- **Search space:** ≤3 mismatches and bulges (DNA/RNA, size ≤1)
- **Figure track:** ≤2 mismatches, DNA bulges only, size ≤1 (RNA bulges excluded)


### Combine raw Cas-OFFinder outputs first (best practice)
If your “.txt files” are the raw Cas-OFFinder outputs (not already Circos tiles), do this:

#### Convert each guide output to BED with a guide label

**1) Create** `scripts/casoffinder_to_bed.py`:
```python
#!/usr/bin/env python3
import argparse
import re
import sys
from pathlib import Path

CANON_CHR = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
CANON_NOCHR = {str(i) for i in range(1, 23)} | {"X", "Y"}

def is_int(s: str) -> bool:
    try:
        int(s)
        return True
    except Exception:
        return False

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

def parse_casoffinder_line(parts):
    """
    Expected Cas-OFFinder TSV layout (common):
      0 id
      1 bulge_type        (DNA / RNA / X)
      2 query_seq
      3 target_seq
      4 chrom
      5 location          (0-based)
      6 strand
      7 mismatches
      8 bulge_size
    """
    if len(parts) < 6:
        return None

    # documented layout first
    chrom = parts[4]
    loc = parts[5]
    if is_int(loc):
        rec_id = parts[0] if len(parts) > 0 else "."
        bulge_type = parts[1] if len(parts) > 1 else "X"
        query_seq = parts[2] if len(parts) > 2 else ""
        strand = parts[6] if len(parts) > 6 else "."
        mismatches = parts[7] if len(parts) > 7 else "0"
        bulge_size = parts[8] if len(parts) > 8 else "0"
        return chrom, int(loc), query_seq, strand, mismatches, rec_id, bulge_type, bulge_size

    # fallback heuristic (less reliable for bulge columns, but keeps script usable)
    chrom_idx = None
    for i, tok in enumerate(parts):
        if tok.startswith("chr") or tok in CANON_NOCHR:
            chrom_idx = i
            break
    if chrom_idx is None:
        return None

    pos_idx = None
    for j in range(chrom_idx + 1, len(parts)):
        if is_int(parts[j]):
            pos_idx = j
            break
    if pos_idx is None:
        return None

    chrom = parts[chrom_idx]
    loc = int(parts[pos_idx])
    rec_id = parts[0] if parts else "."
    bulge_type = parts[1] if len(parts) > 1 else "X"
    query_seq = parts[2] if len(parts) > 2 else ""
    strand = "."
    mismatches = "0"
    bulge_size = "0"
    return chrom, loc, query_seq, strand, mismatches, rec_id, bulge_type, bulge_size

def main():
    ap = argparse.ArgumentParser(description="Convert Cas-OFFinder raw TSV output to BED (with optional bulge filters).")
    ap.add_argument("--in", dest="infile", required=True, help="Cas-OFFinder TSV output")
    ap.add_argument("--out", dest="outfile", required=True, help="Output BED file")
    ap.add_argument("--label", default=None, help="BED name (col4). Default: Cas-OFFinder id")
    ap.add_argument("--site-len", type=int, default=None,
                    help="Interval length. Default: infer from query seq (no '-') if available; else 23.")
    ap.add_argument("--pos-is-one-based", action="store_true",
                    help="If set, subtract 1 from position before writing BED.")
    ap.add_argument("--add-chr", choices=["auto", "always", "never"], default="auto",
                    help="Normalize contig names.")
    ap.add_argument("--canonical-only", action="store_true",
                    help="Keep only chr1-22,X,Y.")
    ap.add_argument("--min-mismatches", type=int, default=None)
    ap.add_argument("--max-mismatches", type=int, default=None)

    # NEW: bulge filters
    ap.add_argument("--keep-bulge-type", default=None,
                    help="Comma-separated bulge types to keep (e.g. 'DNA,X'). If unset, keep all.")
    ap.add_argument("--drop-bulge-type", default=None,
                    help="Comma-separated bulge types to drop (e.g. 'RNA'). Applied after keep.")
    ap.add_argument("--max-bulge-size", type=int, default=None,
                    help="Keep only records with bulge_size <= this (e.g. 1).")
    args = ap.parse_args()

    keep_types = None
    if args.keep_bulge_type:
        keep_types = {t.strip().upper() for t in args.keep_bulge_type.split(",") if t.strip()}

    drop_types = set()
    if args.drop_bulge_type:
        drop_types = {t.strip().upper() for t in args.drop_bulge_type.split(",") if t.strip()}

    infile = Path(args.infile)
    outfile = Path(args.outfile)
    outfile.parent.mkdir(parents=True, exist_ok=True)

    n_parsed = 0
    n_out = 0

    with infile.open() as fin, outfile.open("w") as fout:
        for line in fin:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) == 1:
                parts = re.split(r"\s+", line)

            parsed = parse_casoffinder_line(parts)
            if parsed is None:
                continue

            chrom, loc, query_seq, strand, mismatches, rec_id, bulge_type, bulge_size = parsed
            n_parsed += 1

            bulge_type_u = str(bulge_type).upper()

            # bulge type filters
            if keep_types is not None and bulge_type_u not in keep_types:
                continue
            if bulge_type_u in drop_types:
                continue

            # bulge size filter
            if args.max_bulge_size is not None:
                if not is_int(str(bulge_size)):
                    continue
                if int(bulge_size) > args.max_bulge_size:
                    continue

            # mismatches filters
            if is_int(str(mismatches)):
                mm = int(mismatches)
                if args.min_mismatches is not None and mm < args.min_mismatches:
                    continue
                if args.max_mismatches is not None and mm > args.max_mismatches:
                    continue
            else:
                mm = 0

            chrom = normalize_chr(chrom, args.add_chr)

            # canonical filtering
            if args.canonical_only:
                if args.add_chr in ("auto", "always"):
                    if chrom not in CANON_CHR:
                        continue
                else:
                    if chrom not in CANON_CHR and chrom not in CANON_NOCHR:
                        continue

            # position normalization
            start = loc - 1 if args.pos_is_one_based else loc
            if start < 0:
                continue

            # interval length
            if args.site_len is not None:
                length = args.site_len
            else:
                qs = (query_seq or "").replace("-", "")
                length = len(qs) if len(qs) > 0 else 23
            end = start + max(1, length)

            name = args.label if args.label is not None else str(rec_id)
            score = str(mm)
            strand_out = strand if strand in ("+", "-") else "."

            fout.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand_out}\n")
            n_out += 1

    print(f"[casoffinder_to_bed] wrote {n_out} sites (parsed {n_parsed}) -> {outfile}", file=sys.stderr)

if __name__ == "__main__":
    main()
```

**2) Run it once per gRNA output** (raw Cas-OFFinder TSV)
Example with three raw outputs:
***Note: for the sKO and dKO we don't need to look at the `TPC1 OT`sites!***

```bash
mkdir -p analysis/casoffinder_bed

python scripts/casoffinder_to_bed.py --in resources/casoffinder/OCaR2-W76X_casoffinder_3mm_1DNA_1RNA.txt --out analysis/casoffinder_bed/g1.plot.bed --label g1 --canonical-only --add-chr auto --max-mismatches 2 --bulge-types DNA,X --max-bulge-size 1 --debug-n 3

python scripts/casoffinder_to_bed.py --in resources/casoffinder/TPC1-e3-SD_casoffinder_3mm_1DNA_1RNA.txt --out analysis/casoffinder_bed/g2.plot.bed --label g2 --canonical-only --add-chr auto --max-mismatches 2 --bulge-types DNA,X --max-bulge-size 1 --debug-n 3

python scripts/casoffinder_to_bed.py --in resources/casoffinder/TPC2-e5-SA_casoffinder_3mm_1DNA_1RNA.txt --out analysis/casoffinder_bed/g3.plot.bed --label g3 --canonical-only --add-chr auto --max-mismatches 2 --bulge-types DNA,X --max-bulge-size 1 --debug-n 3
```

Notes:
- `--max-mismatches 2` matches your “two mismatches” plan.

The script assumes Cas-OFFinder’s 0-based location (correct by default).
Only use `--pos-is-one-based` if you’re dealing with some web-exported/modified file that’s 1-based.


**3) Combine raw outputs first, then merge**

Note: make sure `bedtools`is installed:
```bash
bedtools --version
```

Install (on macOS):
```bash
brew install bedtools
```

Helix: 
```bash
module avail bedtools
module load bedtools
bedtools --version
```

```bash
mkdir -p analysis/circos

cat analysis/casoffinder_bed/*.plot.bed \
  | cut -f1-3 \
  | bedtools sort -g resources/GRCh38.chrom.sizes -i - \
  | bedtools merge -i - \
  > analysis/circos/predict_off.bed
```
That `analysis/circos/predict_off.bed` is your single Kim-style “Predict Off” track.

Optional: add a ±window around predicted cut/edit positions
```bash
bedtools slop -i analysis/circos/predict_off.bed \
  -g resources/GRCh38.chrom.sizes \
  -b 50 \
  > analysis/circos/predict_off.slop50.bed
```

Use whichever makes sense biologically and visually. Just document it.

**4) Observed off-target SNVs/indels track (Mutect2)**
For each tumor-vs-normal pair, make an observed BED, then restrict to predicted sites (or predicted ±W bp window) so the plot doesn’t turn into a solid ring.

Set these variables:
```bash
OUT="results_smoke_kim"
PAIR="240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt"
MUT="$OUT/variant_calling/mutect2/$PAIR/$PAIR.mutect2.filtered.vcf.gz"
```

Extract PASS variants to BED (0-based):
```bash
bcftools view -f PASS "$MUT" \
  | bcftools query -f '%CHROM\t%POS0\t%POS\t%REF\t%ALT\n' \
  | awk 'BEGIN{OFS="\t"}{
      # SNVs = 1bp; indels = length(ref) is a decent interval width
      w=length($4); if(w<1) w=1;
      print $1,$2,$2+w
    }' \
  > analysis/circos/obs_off_raw.bed
```

Restrict to predicted sites (exact overlap):
```bash
bedtools intersect -u \
  -a analysis/circos/obs_off_raw.bed \
  -b analysis/circos/predict_off.bed \
  > analysis/circos/obs_off_predonly.bed
```

If you want a window around predicted (often better), expand predicted by ±50 bp:
```bash
bedtools slop -g resources/GRCh38.chrom.sizes -b 50 \
  -i analysis/circos/predict_off.bed \
  | bedtools intersect -u -a analysis/circos/obs_off_raw.bed -b - \
  > analysis/circos/obs_off_predwin50.bed
```

For Kim-like separate clone colors, you’ll do this per clone/pair:
- `analysis/circos/obs_off_A7.bed` (red)
- `analysis/circos/obs_off_B2.bed` (green)

(You can use your pair name to label these.)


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

### Structural variants track (Manta)

You need two things:
- intrachrom SV segments (as BED rects)
- translocations/BND as link pairs (chrA,posA,chrB,posB)

Set:
```bash
MANTA="$OUT/variant_calling/manta/$PAIR/$PAIR.manta.somatic_sv.vcf.gz"
```

Segments (DEL/DUP/INV with END):
```bash
bcftools view -f PASS "$MANTA" \
  | bcftools query -f '%CHROM\t%POS0\t%INFO/END\t%INFO/SVTYPE\n' \
  | awk 'BEGIN{OFS="\t"} $3!="." && $3!="" {print $1,$2,$3,$4}' \
  > analysis/circos/sv_segments.tsv
```

Links (BND): easiest is a tiny Python script to parse ALT; R can too, but Python is simpler and you’re already using it.

Create `scripts/manta_bnd_to_links.py`:
```python
#!/usr/bin/env python3
import re, argparse
from cyvcf2 import VCF

def parse_bnd(alt: str):
    # examples: N]chr2:12345] , ]chr2:12345]N , N[chr2:12345[
    m = re.search(r'[\[\]]([^:\[\]]+):(\d+)[\[\]]', alt)
    if not m:
        return None, None
    return m.group(1), int(m.group(2))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--pass_only", action="store_true")
    args = ap.parse_args()

    v = VCF(args.vcf)
    with open(args.out, "w") as out:
        out.write("chr1\tpos1\tchr2\tpos2\n")
        for var in v:
            if args.pass_only and var.FILTER not in (None, "PASS"):
                continue
            svtype = var.INFO.get("SVTYPE")
            if svtype != "BND":
                continue
            chr1, pos1 = var.CHROM, var.POS
            chr2, pos2 = parse_bnd(var.ALT[0])
            if chr2 is None:
                continue
            out.write(f"{chr1}\t{pos1}\t{chr2}\t{pos2}\n")

if __name__ == "__main__":
    main()
```

Run:
```bash
python scripts/manta_bnd_to_links.py --vcf "$MANTA" --out analysis/circos/sv_links.tsv --pass_only
```

### CNV track (CNVKit)

CNVKit produces `*.call.cns` segments. You plot losses (and/or gains) as rects.

Find the file (names vary slightly):
```bash
find "$OUT/variant_calling/cnvkit/$PAIR" -name "*.call.cns"
```

Assume:
```bash
CNS="$OUT/variant_calling/cnvkit/$PAIR/240702-hiPSC-O2ko-O8.call.cns"
```

Extract losses:
```bash
awk 'BEGIN{FS=OFS="\t"} NR==1{next}
     {
       chr=$1; start=$2; end=$3; call=$NF;
       # call may be -1/0/1 or string; keep common cases:
       if(call==-1 || call=="loss" || call=="deletion") print chr,start,end
     }' "$CNS" > analysis/circos/cnv_loss.bed
```




### Predicted off-targets (Cas-OFFinder → tiles)

Create `scripts/casoffinder_to_tiles.py`

```python
#!/usr/bin/env python3
import argparse

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--infile", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--color", default="black")
    args = ap.parse_args()

    # Cas-OFFinder output columns commonly include:
    # chrom, pos(1-based), ..., strand, mismatches, bulge, seq, etc (varies by version)
    # We'll be defensive: take first two columns as chrom + position.
    with open(args.infile) as fin, open(args.outfile, "w") as fout:
        for line in fin:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split()
            chrom = parts[0]
            pos1 = int(parts[1])          # assume 1-based
            start = pos1 - 1
            end = pos1                    # single-base tile
            fout.write(f"{chrom}\t{start}\t{end}\t1\tcolor={args.color}\n")

if __name__ == "__main__":
    main()
```

Run:
```bash
python3 scripts/circos/casoffinder_to_tiles.py \
  --in_tsv resources/casoffinder/output.tsv \
  --out circos/data/predict_off.txt
```


### Obs Off: convert your Mutect2 variants table into tiles (per clone)

You already have something like `mutect2_variants_filtered.csv`.
Make a tiny converter that outputs 1bp tiles for SNVs and short tiles for indels.

`scripts/circos/mutect2_csv_to_tiles.py`:
```python
#!/usr/bin/env python3
import argparse, pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", required=True)
    ap.add_argument("--pair", required=True, help="e.g. 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt")
    ap.add_argument("--out", required=True)
    ap.add_argument("--color", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.csv)
    df = df[df["pair"] == args.pair].copy()

    # Convert to 0-based half-open for Circos tiles
    # pos in VCF-derived tables is 1-based
    df["start0"] = df["pos"] - 1
    df["end0"] = df["pos"]

    # For indels, give them a slightly wider interval if possible
    is_indel = df["is_indel"].astype(bool)
    df.loc[is_indel, "end0"] = df.loc[is_indel, "start0"] + df.loc[is_indel, "ref"].str.len().clip(lower=1)

    with open(args.out, "w") as out:
        for r in df.itertuples(index=False):
            out.write(f"{r.chrom}\t{int(r.start0)}\t{int(r.end0)}\tfill_color={args.color}\n")

if __name__ == "__main__":
    main()
```

Then run:
```bash
python3 scripts/circos/mutect2_csv_to_tiles.py \
  --csv results_smoke_mutect2/analysis/mutect2_variants_filtered.csv \
  --pair 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt \
  --color red \
  --out circos/data/obs_off_A7.txt
```

Do the same for the other clone with --color green (Kim used red for one clone, green for the other).

To make it Kim-like: before writing tiles, filter to variants overlapping predict_off sites (or ±50 bp around them). Otherwise, your base editor C→T genome-wide noise will destroy the plot.







### Generate the karyotype file from your reference .fai

Circos needs a karyotype definition (chrom sizes).
Use the FASTA index Sarek already has (or the one in iGenomes): `Homo_sapiens_assembly38.fasta.fai`.

create: `scripts/circos/make_karyotype_from_fai.py`
```python
#!/usr/bin/env python3
import re, argparse

CANON = {f"chr{i}" for i in range(1,23)} | {"chrX","chrY"}

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fai", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    with open(args.out, "w") as out:
        with open(args.fai) as f:
            for line in f:
                contig, length = line.split("\t", 2)[:2]
                if contig not in CANON:
                    continue
                length = int(length)
                # chr - id label start end color
                out.write(f"chr - {contig} {contig} 0 {length} {contig}\n")

if __name__ == "__main__":
    main()
```

Run:
```bash
python3 scripts/circos/make_karyotype_from_fai.py \
  --fai /path/to/Homo_sapiens_assembly38.fasta.fai \
  --out circos/karyotype/hg38.karyotype.txt
```
  


### Obs SV + CNV: generate “SV bars” and “CNV loss bars”
#### **SV from Manta**
Sarek produces Manta outputs.
Convert DEL/INS records to interval bars. (If you want links instead, that’s also possible, but Kim describes them as “color bars”.)

note this is for links:
SV links (Manta somatic SV VCF → links)

Create `scripts/circos/manta_to_links.py`:

```python
#!/usr/bin/env python3
import argparse
from cyvcf2 import VCF

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--color", default="grey")
    ap.add_argument("--pass_only", action="store_true")
    args = ap.parse_args()

    v = VCF(args.vcf)

    with open(args.outfile, "w") as fout:
        for var in v:
            if args.pass_only and var.FILTER not in (None, "PASS"):
                continue

            chrom1 = var.CHROM
            pos1 = var.POS

            # Try to resolve mate breakend for BND; else use END for intra-chrom SV
            info = var.INFO
            end = info.get("END")

            if end is not None:
                chrom2 = chrom1
                pos2 = int(end)
            else:
                # BND: parse ALT like N]chr2:12345]
                alt = var.ALT[0]
                chrom2, pos2 = None, None
                for sep in ["]", "["]:
                    if sep in alt and ":" in alt:
                        # crude parse: split on sep, find token with chr:pos
                        toks = [t for t in alt.replace("[", "]").split("]") if ":" in t]
                        if toks:
                            chrom2, pos2 = toks[0].split(":")[0], int(toks[0].split(":")[1])
                            break
                if chrom2 is None:
                    continue

            # Circos links use: chr1 start1 end1 chr2 start2 end2 [options]
            s1, e1 = pos1 - 1, pos1
            s2, e2 = pos2 - 1, pos2
            fout.write(f"{chrom1}\t{s1}\t{e1}\t{chrom2}\t{s2}\t{e2}\tcolor={args.color}\n")

if __name__ == "__main__":
    main()
```


#### **CNV from CNVKit**
Use CNVKit .cns segments and output tiles for losses (log2 below threshold). Kim explicitly calls out CN losses as part of the plotted SV layer.

CNV tiles (CNVKit .call.cns → tiles for losses/gains)

Create `scripts/circos/cnvkit_call_to_tiles.py`

```python
#!/usr/bin/env python3
import argparse
import pandas as pd

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cns", required=True)
    ap.add_argument("--outfile", required=True)
    ap.add_argument("--loss_color", default="black")
    ap.add_argument("--gain_color", default="black")
    ap.add_argument("--only_loss", action="store_true")
    ap.add_argument("--only_gain", action="store_true")
    args = ap.parse_args()

    df = pd.read_csv(args.cns, sep="\t")
    # CNVKit call.cns usually has columns: chromosome, start, end, log2, cn, call ...
    col_chr = "chromosome" if "chromosome" in df.columns else df.columns[0]
    col_start = "start"
    col_end = "end"
    col_call = "call" if "call" in df.columns else None

    with open(args.outfile, "w") as fout:
        for _, r in df.iterrows():
            chrom = str(r[col_chr])
            start = int(r[col_start])
            end = int(r[col_end])

            call = None
            if col_call:
                call = r[col_call]  # often -1, 0, +1

            if args.only_loss and call is not None and int(call) >= 0:
                continue
            if args.only_gain and call is not None and int(call) <= 0:
                continue

            color = args.loss_color if (call is not None and int(call) < 0) else args.gain_color
            fout.write(f"{chrom}\t{start}\t{end}\t1\tcolor={color}\n")

if __name__ == "__main__":
    main()
```




### The actual Circos config (Kim-like 4 rings)

`circos/circos.conf`:
```conf
karyotype = data/karyotype.human.hg38.txt

<image>
<<include etc/image.conf>>
</image>

<<include etc/colors_fonts_patterns.conf>>
<<include etc/housekeeping.conf>>

chromosomes_units = 1000000
chromosomes_display_default = yes

<ideogram>
<spacing>
default = 0.005r
</spacing>
radius           = 0.82r
thickness        = 20p
fill             = yes
show_label       = yes
label_radius     = dims(ideogram,radius_outer) + 0.03r
label_size       = 18p
</ideogram>

<plots>

# Layer 2: predicted off-targets (black)
<plot>
type  = tile
file  = data/predicted_offtargets.tiles.txt
r0    = 0.76r
r1    = 0.80r
layers = 1
margin = 0u
thickness = 10
</plot>

# Layer 3: observed off-targets (clone A7-like)
<plot>
type  = tile
file  = data/observed_offtargets_clone1.tiles.txt
r0    = 0.68r
r1    = 0.74r
layers = 1
thickness = 10
</plot>

# Layer 3: observed off-targets (clone B2-like)
<plot>
type  = tile
file  = data/observed_offtargets_clone2.tiles.txt
r0    = 0.60r
r1    = 0.66r
layers = 1
thickness = 10
</plot>

# Layer 4: CNV segments
<plot>
type  = tile
file  = data/cnv.loss.tiles.txt
r0    = 0.52r
r1    = 0.58r
layers = 1
thickness = 10
</plot>

</plots>

# Layer 4: SV arcs (links)
<links>
<link>
file = data/sv.links.txt
radius = 0.50r
bezier_radius = 0.2r
thickness = 2
</link>
</links>

<<include etc/ticks.conf>>
```

This layout mirrors the layer story in the Kim legend.
Then run:
```bash
bash scripts/run_circos.sh
```

### The actual “do it” commands (end-to-end)

Assume:
- `PAIR="240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt"`
- you want C→T-only tiles for the observed track (easy to mirror Kim’s “off-target edits” story)

```bash
conda activate wgs-circos

PAIR="240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt"
OUT="results_smoke_kim"

mkdir -p circos/data

# 1) predicted off-targets
python scripts/casoffinder_to_tiles.py \
  --infile resources/casoffinder/EMX1_g1.out \
  --outfile circos/data/predicted_offtargets.tiles.txt \
  --color black

# 2) observed SNVs/indels (Mutect2 filtered)
python scripts/mutect2_vcf_to_tiles.py \
  --vcf "$OUT/variant_calling/mutect2/$PAIR/$PAIR.mutect2.filtered.vcf.gz" \
  --outfile circos/data/observed_offtargets_clone1.tiles.txt \
  --color red \
  --pass_only --min_dp 15 --min_alt 5 --snv_only --ctoT_only

# If you have a second clone pair, generate another tile file similarly (green)
# python ... --color green ...

# 3) SV links (Manta)
python scripts/circos/manta_to_links.py \
  --vcf "$OUT/variant_calling/manta/$PAIR/$PAIR.manta.somatic_sv.vcf.gz" \
  --outfile circos/data/sv.links.txt \
  --color grey --pass_only

# 4) CNV tiles (CNVKit)
# CNVKit file name uses tumor sample name; adjust <TUMOR> accordingly
TUMOR="240702-hiPSC-O2ko-O8"
python scripts/cnvkit_call_to_tiles.py \
  --cns "$OUT/variant_calling/cnvkit/$PAIR/$TUMOR.call.cns" \
  --outfile circos/data/cnv.loss.tiles.txt \
  --loss_color black --only_loss

# 5) render
circos -conf circos/circos.conf -outputdir figures -outputfile kim_like_circos.png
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