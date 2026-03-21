# Project Status Summary

**Last Updated:** 2026-03-21

---

## Completed Work

### Pipeline
- [x] nf-core/sarek v3.7.1 variant calling (Mutect2, Manta, CNVKit)
- [x] Local smoke tests with downsampled data
- [x] Full-depth run on Helix cluster (SLURM + Singularity)
  - 292 cached + 90 succeeded tasks, ~953 CPU hours
- [x] VEP v115 annotation with ClinVar + COSMIC v103 custom fields
  - Contig normalization (1 -> chr1) for all annotation databases

### Post-Processing
- [x] Variant table extraction (bcftools +split-vep, worst consequence)
- [x] Sample AF splitting (CLONE_AF, WT_AF)
- [x] Callable bases computation (mosdepth, DP>=15)
- [x] Burden summary (raw counts + normalized per callable Gb)
- [x] Kim et al. 2025 filtering (biallelic, DP>=15, alt>=5, no germline)
- [x] Observed variants tracks (TSV + BED)
- [x] Cas-OFFinder predicted off-target sites (BED)
- [x] Overlap analysis (observed vs. predicted)
- [x] SV links track (Manta BND events)
- [x] CNV segments track (CNVKit loss/gain)
- [x] Kim-style circular plots (R/circlize) with on-target markers
- [x] QC report script (summary + coding variants table)

### Infrastructure
- [x] Makefile automation (all targets: stage3, annotate, tables, burden, tracks, plot, qc)
- [x] Helix cluster configs (conf/helix.config, submit_sarek.sh)
- [x] Helix parameter files with workspace placeholders
- [x] Data transfer to Helix (~134 GB FASTQs + ~30 GB resources)

---

## Results Summary (Full-Depth)

| Metric | O2-ko vs. WT | O2T2-dko vs. WT |
|--------|-------------|-----------------|
| Kim-filtered somatic SNVs | ~9,000 | ~17,000 |
| CBE signature (C>T/G>A) | ~91% | ~94% |
| Overlap w/ predicted off-targets | 2 | 3 |
| PASS HIGH impact | ~359 | TBD |
| PASS MODERATE impact | ~790 | TBD |

---

## Documentation Files

1. **[README.md](../README.md)** -- GitHub landing page
2. **[FULL_PROTOCOL.md](protocols/FULL_PROTOCOL.md)** -- Complete reproducibility guide
3. **[HELIX_CLUSTER.md](protocols/HELIX_CLUSTER.md)** -- Helix cluster deployment
4. **[STATUS.md](STATUS.md)** -- This file
