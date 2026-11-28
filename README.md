# WGS Off-Target Burden Analysis (Cytosine Base Editing)

[![Nextflow](https://img.shields.io/badge/nextflow-%E2%89%A522.10.0-23aa62.svg)](https://www.nextflow.io/)
[![nf-core/sarek](https://img.shields.io/badge/nf--core-sarek%20v3.7.1-blue.svg)](https://nf-co.re/sarek/3.7.1)
[![DOI](https://img.shields.io/badge/Reference-Kim%20et%20al.%202025-orange.svg)](https://doi.org/10.1038/s12276-025-01422-3)
[![DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.20506480-blue)](https://doi.org/10.5281/zenodo.20506480)

A reproducible workflow for quantifying unwanted off-target edits in genome-edited cell lines using whole-genome sequencing, following the approach described in [Kim et al. (2025)](https://doi.org/10.1038/s12276-025-01422-3).

---

## Overview

This repository provides a wrapper around [nf-core/sarek](https://nf-co.re/sarek) (v3.7.1) to:
- Compare genome-edited clones against matched controls using **somatic-style variant calling** (Mutect2)
- Quantify **C>T mutations** and **small indels** characteristic of cytosine base editing (CBE)
- Detect **structural variants** (Manta) and **copy number variants** (CNVKit)
- Annotate variants with **VEP**, **ClinVar**, and **COSMIC**
- Predict off-target sites using **Cas-OFFinder** and compute overlap with observed variants
- Apply **Kim et al. 2025 filtering criteria** (biallelic, DP>=15, alt reads>=5, no germline)
- Generate **Kim-style circular plots** integrating SNVs, SVs, CNVs, predicted/on-target sites
- Produce **QC reports** with go/no-go gates and coding variant tables for manual review
- Visually validate Tier 1+2 variants using **IGV-Web** for read-level confirmation

### Cell Lines

Five edited hiPSC clones, each called against the matched parental wild-type line:

| Clone | Genotype | Editor | Guides |
|-------|----------|--------|--------|
| **DeamCtrl** | transfection-matched deaminase control (wild-type at OCaR2) | evoBE4max | g1 |
| **O2-sKO_1** | OCaR2 single knockout, clone 1 | evoBE4max | g1 |
| **O2-sKO_2** | OCaR2 single knockout, clone 2 | evoBE4max | g1 |
| **O2T2-dKO** | OCaR2/TPC2 double knockout | evoBE4max | g1 + g3 |
| **O2T1T2-tKO** | OCaR2/TPC1/TPC2 triple knockout | CBE-T1.46 | g1 + g2 + g3 |

Cohort-level summary: [`analysis/tables/cohort_qc_summary.md`](analysis/tables/cohort_qc_summary.md)

### Guides
| Guide | Target | On-target site | Predicted off-target sites (≤3 MM) |
|-------|--------|----------------|------|
| g1 (O2-3) | OCaR2/TMEM63B | chr6:44,135,019-44,135,042 | 262 |
| g2 (T1-1) | TPC1/TPCN1 | chr12:113,266,340-113,266,360 | 89 |
| g3 (T2-1) | TPC2/TPCN2 | chr11:69,057,535-69,057,558 | 158 |

Each clone was assessed only against the guide(s) it received: 262 sites for the
single-knockout clones and the control, 420 (212 merged windows) for the double
knockout, and 509 (266 merged windows) for the triple knockout.

---

## Quick Start

### 1. Clone Repository
```bash
git clone https://github.com/<your-username>/wgs-offtarget-burden-CBE.git
cd wgs-offtarget-burden-CBE
```

### 2. Prepare Resources
- Download Mutect2 resources (gnomAD, PoN) into `resources/gatk_somatic_hg38/`
- Download ClinVar and COSMIC databases (chr-prefixed) into `resources/annotation/`
- Run Cas-OFFinder predictions into `resources/casoffinder/`

See [Full Protocol](docs/protocols/FULL_PROTOCOL.md) for detailed instructions.

### 3. Run Pipeline (Local with Docker)
```bash
# Variant calling: Mutect2 + Manta + CNVKit
make stage3

# Annotation: VEP + ClinVar + COSMIC
make annotate

# Post-processing: tables, burden, tracks, plot, QC
make tables burden tracks plot qc
```

### 4. Run Pipeline (HPC Cluster)

For HPC deployment with SLURM + Singularity, see the [Helix Cluster Template](docs/protocols/HELIX_CLUSTER.template.md) or the private deployment companion repo (available to collaborators).

---

## Makefile Targets

```
make help          # Show all targets
make all           # Full workflow (stage3 -> annotate -> tables -> burden -> tracks -> plot -> qc)
make stage3        # Run Mutect2 + Manta + CNVKit
make annotate      # Annotate with VEP + ClinVar + COSMIC
make tables        # Extract variant tables from annotated VCF
make burden        # Compute burden summary (per callable Gb)
make tracks        # Generate all circlize input tracks
make plot          # Generate Kim-style circular plot
make qc            # Generate QC summary + coding variants table
make clean         # Remove analysis outputs (keep pipeline results)
```

Override the default pair: `make PAIR=240702-hiPSC-O2T2dko-111_vs_240702-hiPSC-wt plot qc`

---

## Documentation

- **[Full Protocol](docs/protocols/FULL_PROTOCOL.md)** -- Complete reproducibility guide
- **[HPC Cluster Template](docs/protocols/HELIX_CLUSTER.template.md)** -- Template for HPC deployment with SLURM + Singularity

---

## Repository Structure

```
.
├── README.md                    # This file
├── Makefile                     # One-command workflow automation
├── docs/protocols/              # Comprehensive protocols
│   ├── FULL_PROTOCOL.md         # Full reproducibility guide
│   └── HELIX_CLUSTER.template.md  # HPC deployment template
├── conf/                        # Nextflow configs
│   └── base.config              # Local Docker config
├── params/                      # Pipeline parameter files
│   ├── sarek_smoke_kim_circos.yml  # Smoke test (local)
│   └── sarek_annotate_vep_custom.yml  # Annotation (local)
├── samplesheets/                # Input samplesheets
├── scripts/                     # Post-processing scripts
│   ├── build_burden_summary.py  # Burden summary (SNVs, indels, C>T)
│   ├── build_qc_report.py       # QC summary + coding variants table
│   ├── compute_overlap_stats.py # Overlap with predicted off-targets
│   ├── casoffinder_to_bed.py    # Cas-OFFinder output to BED
│   ├── callable_bases_from_mosdepth.py  # Callable bases (mosdepth)
│   ├── cnvkit_to_segments.py    # CNVKit to circlize segments
│   ├── circos/
│   │   └── manta_to_links.py    # Manta BND to circlize links
│   └── plot_kim_circlize.R      # Kim-style circular genome plot
├── analysis/                    # Derived tables/figures
│   ├── tables/                  # Burden and QC summaries (variant-level tables not committed — see below)
│   ├── circos/                  # Predicted off-target BED tracks, on-target sites
│   ├── circlize_inputs/         # SV links, CNV segments
│   └── figures/                 # Circos PDFs
├── resources/                   # External resources (NOT committed)
└── results_*/                   # Pipeline outputs (NOT committed)
```

> **Data availability note:** Variant-level tables (`*.classified_with_depth.tsv`, `*.coding_variants.tsv`, `*.obs_variants.tsv`, etc.) contain sample-level genomic data and are not committed to this repository. They can be regenerated from the Zenodo VCF deposit (see Data Availability in the manuscript) by running `make classify` after downloading the filtered VCFs.

---

## Key Features

- **Mutect2 variant calling** (clone vs. control, tumor/normal mode)
- **Manta SV calling** and **CNVKit CNV calling**
- **VEP annotation** with ClinVar and COSMIC custom fields
- **Kim et al. 2025 filtering**: biallelic, tumor DP>=15, tumor alt reads>=5, no germline contamination
- **Burden summaries**: SNVs, indels, C>T/G>A counts, normalized per callable Gb
- **Cas-OFFinder predictions**: off-target site identification with overlap analysis
- **Kim-style circular plots** (R/circlize): predicted windows, observed variants, CNVs, SVs, on-target markers
- **QC reports**: CBE signature fraction, impact breakdown, ClinVar hits, coding variant table
- **Makefile automation**: one-command runs for the full workflow
- **HPC deployment template**: SLURM + Singularity config template for cluster deployment

---

## Requirements

### Software
- **Nextflow** (>=22.10.0)
- **Docker** (local) or **Singularity** (HPC)
- **Java** (required by Nextflow)
- **R** with `circlize`, `RColorBrewer`, `optparse` packages
- **Python 3** (standard library only)
- **bcftools**, **bedtools**, **htslib** (tabix/bgzip)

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

## Acknowledgments

- **nf-core community** for the excellent Sarek pipeline
- **Kim et al. (2025)** for the reference workflow design
- **Helix cluster** (bwForCluster Helix) for computational resources
