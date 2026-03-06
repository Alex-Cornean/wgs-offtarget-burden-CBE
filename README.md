# WGS Off-Target Burden Analysis (Cytosine Base Editing)

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A522.10.0-23aa62.svg)](https://www.nextflow.io/)
[![nf-core/sarek](https://img.shields.io/badge/nf--core-sarek%20v3.7.1-blue.svg)](https://nf-co.re/sarek/3.7.1)
[![DOI](https://img.shields.io/badge/Reference-Kim%20et%20al.%202025-orange.svg)](https://doi.org/10.1038/s12276-025-01422-3)

A reproducible workflow for quantifying unwanted off-target edits in genome-edited cell lines using whole-genome sequencing.

---

## Overview

This repository provides a wrapper around [nf-core/sarek](https://nf-co.re/sarek) (v3.7.1) to:
- Compare genome-edited clones against matched controls using **somatic-style variant calling** (Mutect2)
- Quantify **C→T mutations** and **small indels** characteristic of cytosine base editing (CBE)
- Annotate variants with **VEP**, **ClinVar**, and **COSMIC**
- Predict off-target sites using **Cas-OFFinder**
- Generate **Kim et al. 2025-style** circular plots integrating SNVs, indels, SVs, and CNVs

### Key Endpoints
- **SNVs:** Especially C→T (and G→A as strand complement)
- **Small indels**
- **Structural variants** (Manta, optional)
- **Copy number variants** (CNVKit, optional)

---

## Quick Start

### 1. Clone Repository
```bash
git clone https://github.com/<your-username>/wgs-offtarget-burden-CBE.git
cd wgs-offtarget-burden-CBE
```

### 2. Run Test Profile
```bash
nextflow run nf-core/sarek -r 3.7.1 -profile test,docker --outdir results_test
```

### 3. Prepare Resources
- Download Mutect2 resources (gnomAD, PoN)
- Download ClinVar and COSMIC databases
- Run Cas-OFFinder predictions

See [Full Protocol](docs/protocols/FULL_PROTOCOL.md) for detailed instructions.

### 4. Run Analysis
```bash
# Stage 3: Full analysis (Mutect2 + Manta + CNVKit)
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_full.yml \
  -resume

# Annotation with VEP + ClinVar + COSMIC
nextflow run nf-core/sarek -r 3.7.1 -profile docker \
  -c conf/base.config \
  -params-file params/sarek_annotate_vep_custom.yml \
  -resume
```

---

## Documentation

📘 **[Full Protocol](docs/protocols/FULL_PROTOCOL.md)** — Complete reproducibility guide including:
- Resource preparation (gnomAD, PoN, ClinVar, COSMIC, Cas-OFFinder)
- Pipeline stages (alignment, variant calling, annotation)
- Post-processing (burden summaries, circlize inputs)
- Helix cluster deployment
- Troubleshooting

---

## Repository Structure

```
.
├── README.md                  # This file (landing page)
├── docs/protocols/            # Comprehensive protocols
│   └── FULL_PROTOCOL.md       # Full reproducibility guide
├── conf/                      # Nextflow configs (local, cluster)
│   └── base.config            # Local Docker config
├── params/                    # Pipeline parameter files
│   ├── sarek_smoke_mutect2.yml
│   ├── sarek_full.yml
│   └── sarek_annotate_vep_custom.yml
├── samplesheets/              # Input samplesheets (not committed if sensitive)
├── scripts/                   # Post-processing scripts
│   ├── build_burden_summary.py
│   ├── casoffinder_to_bed.py
│   ├── callable_bases_from_mosdepth.py
│   └── plot_circos_like.py
├── resources/                 # External resources (NOT committed)
│   ├── gatk_somatic_hg38/     # gnomAD, PoN
│   ├── annotation/            # ClinVar, COSMIC
│   │   ├── clinvar/
│   │   └── cosmic/
│   ├── casoffinder/           # Cas-OFFinder outputs
│   └── GRCh38.chrom.sizes     # Chromosome sizes
├── analysis/                  # Derived tables/figures (small outputs committed)
│   ├── tables/
│   ├── circos/
│   └── figures/
├── results_*/                 # Pipeline outputs (NOT committed)
└── work/                      # Nextflow work directory (NOT committed)
```

---

## Key Features

### ✅ Completed
- ✅ **Mutect2 variant calling** (clone vs. control, tumor/normal mode)
- ✅ **VEP annotation** with ClinVar and COSMIC custom fields
- ✅ **Burden summaries:** SNVs, indels, C→T counts, normalized by callable genome
- ✅ **Cas-OFFinder predictions:** Off-target site identification
- ✅ **Overlap analysis:** Observed variants at predicted off-target sites
- ✅ **Local smoke tests** (downsampled data) working

### 🚧 In Progress
- 🚧 **SV links track** (Manta BND events)
- 🚧 **CNV segments track** (CNVKit loss/gain regions)
- 🚧 **Kim-style circular plots** (R/circlize)
- 🚧 **Full-depth cluster deployment** (Helix HPC)
- 🚧 **Makefile automation** (one-command runs)

---

## Requirements

### Software
- **Nextflow** (≥22.10.0)
- **Docker** (local) or **Apptainer/Singularity** (HPC)
- **Java** (required by Nextflow)

### Optional Tools
```bash
# macOS (via Homebrew)
brew install seqtk htslib bcftools bedtools

# Python environment
conda env create -f envs/analysis.yml
conda activate wgs-offtarget
```

---

## Citation

**Pipeline:**
- Ewels PA, et al. nf-core/sarek: Analysis pipeline to detect germline or somatic variants from whole genome or targeted sequencing. *F1000Research*. 2020.

**Reference Workflow:**
- Kim D, et al. *Experimental and Molecular Medicine*. 2025. doi:[10.1038/s12276-025-01422-3](https://doi.org/10.1038/s12276-025-01422-3)

**Key Tools:**
- **GATK Mutect2:** Benjamin D, et al. *bioRxiv*. 2019.
- **VEP:** McLaren W, et al. *Genome Biology*. 2016.
- **Manta:** Chen X, et al. *Bioinformatics*. 2016.
- **CNVkit:** Talevich E, et al. *PLOS Computational Biology*. 2016.
- **Cas-OFFinder:** Bae S, et al. *Bioinformatics*. 2014.

---

## License

MIT License (see [LICENSE](LICENSE))

---

## Contact

For questions or issues, please open an [issue](https://github.com/<your-username>/wgs-offtarget-burden-CBE/issues).

---

## Acknowledgments

- **nf-core community** for the excellent Sarek pipeline
- **Kim et al. (2025)** for the reference workflow design
- **Helix cluster** (bwForCluster Helix) for computational resources
