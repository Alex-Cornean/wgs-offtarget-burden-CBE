# Manuscript Export: WGS Off-Target Burden Analysis (CBE)

This document contains all data, figure descriptions, and methods needed to draft:
1. Figure legends
2. Results section (WGS off-target analysis)
3. Materials & Methods (sample prep, sequencing, analysis pipeline)

**Repository:** https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE

---

## Experimental Overview

- **Base editor:** evoBE4max (cytosine base editor, editing window C3-10)
- **Cell line:** hiPSC (human induced pluripotent stem cells)
- **Control:** 240702-hiPSC-wt (wild-type)
- **Clone 1:** O2-ko — OCaR2/TMEM63B knockout (single guide, g1/O2-3)
- **Clone 2:** O2T2-dko — OCaR2/TMEM63B + TPC2/TPCN2 double knockout (two guides, g1/O2-3 + g3/T2-1)
- **Sequencing:** Whole-genome sequencing (WGS), paired-end, Illumina
- **Reference genome:** GRCh38 / hg38

### Guides

| Guide ID | Short Name | Target Gene | Locus | gRNA Sequence (5'→3') |
|----------|-----------|-------------|-------|----------------------|
| g1 | O2-3 | OCaR2/TMEM63B | chr6:44,135,019-44,135,042 | CATAGTCCCAGGCCACCTTC |
| g3 | T2-1 | TPC2/TPCN2 | chr11:69,057,535-69,057,558 | AACCCTGCAAGATAGACGGG |

Note: A third guide (g2, targeting TPC1/TPCN1 at chr12) exists in the Cas-OFFinder predictions but was NOT used in these experiments.

---

## Key Results (Numbers for Text)

### Variant Counts (Kim et al. 2025-filtered)

| Metric | O2-ko | O2T2-dko |
|--------|:-----:|:--------:|
| Total somatic SNVs | 9,027 | 17,417 |
| Total somatic indels | 149 | 169 |
| Total somatic variants | 9,176 | 17,586 |
| CBE signature (C>T/G>A) | 8,389 (91.4%) | 16,622 (94.5%) |
| C>T fraction of SNVs | 92.9% | 95.4% |

### Tiered Classification

| Tier | Definition | O2-ko | O2T2-dko |
|------|-----------|:-----:|:--------:|
| 1 | C>T/G>A at predicted OT, in editing window (C3-10) | 1 | 1 |
| 2 | Variant at predicted OT, outside editing window | 2 | 5 |
| 3 | C>T/G>A background (not at predicted site) | 8,388 | 16,621 |
| 4 | Non-CBE background | 785 | 959 |

### Tier 1 Variants (Genuine Off-Targets)

- **O2-ko:** chr17:29,607,330 G>A (g1, 3 mismatches, protospacer position 9) — non-coding
- **O2T2-dko:** chr11:69,057,574 G>A (g3, 0 mismatches, position 8) — this is the **on-target locus** (TPC2), not a true off-target

### Tier 2 Variants

- **O2-ko:** 2 variants, both at the on-target OCaR2 locus (chr6:44,135,057-58)
- **O2T2-dko:** 5 variants — 2 at on-target loci (OCaR2 chr6, TPC2 chr11), 3 off-target indels at 3MM predicted sites (chr1, chr15)

### C>T Enrichment

| Clone | C>T Odds Ratio (95% CI) | Fold Enrichment |
|-------|:-----------------------:|:---------------:|
| O2-ko | 65.7 (59.6-72.5) | 5.6x |
| O2T2-dko | 104.5 (96.4-113.4) | 5.7x |

Null model: equal probability (1/6) for each of 6 pyrimidine-normalized substitution classes.

### Trinucleotide Context (Top Motifs)

| Context | O2-ko | O2T2-dko |
|:-------:|:-----:|:--------:|
| TCT>TTT | 24.9% | 25.2% |
| CCT>CTT | 17.3% | 17.9% |
| TCA>TTA | 15.0% | 14.7% |
| TCC>TTC | 14.6% | 14.4% |
| CCA>CTA | 13.4% | 13.3% |
| CCC>CTC | 10.0% | 10.3% |
| GC context (all) | <3% | <3% |

TC motif: ~40%, CC motif: ~41-42%, GC: <3%. Consistent with rAPOBEC1-based deaminase (evoBE4max).

### Variant Overlap Between Clones

| Metric | Value |
|--------|:-----:|
| O2-ko unique variants | 9,103 |
| O2T2-dko unique variants | 17,513 |
| Shared variants | 73 (0.3%) |
| Shared at predicted OT site | 1 (on-target OCaR2, chr6:44,135,057) |

### Predicted Off-Target Sites (Cas-OFFinder)

- Search parameters: <=3 mismatches, <=1 DNA bulge, no RNA bulge
- g1/OCaR2: 262 sites (2 at 0MM, 1 at 1MM, 17 at 2MM, 242 at 3MM)
- g3/TPC2: 158 sites (1 at 0MM, 5 at 1MM, 14 at 2MM, 138 at 3MM)
- Total: 420 sites, 212 merged windows

### Allele Fraction Clonality

| Metric | O2-ko | O2T2-dko |
|--------|:-----:|:--------:|
| Tier 3 variants with AF ≥ 0.4 (clonal) | 83.2% | 84.5% |
| Tier 3 variants with AF < 0.4 (subclonal) | 16.8% | 15.5% |

Interpretation: The vast majority (~84%) of background C>T variants are clonal (AF ~0.5), indicating they were induced by CBE/rAPOBEC1 deaminase activity at or near the time of editing, not during subsequent clonal expansion.

### Functional Impact

| Consequence | O2-ko | O2T2-dko |
|-------------|:-----:|:--------:|
| Missense | 167 | 184 |
| Stop gained | 12 | 10 |
| Frameshift | 7 | 4 |
| Splice site | 11 | 23 |
| HIGH impact total | 29 | 37 |
| ClinVar pathogenic | 2 | 0 |
| Tier 1+2 coding (HIGH/MOD) | 0+2 | 0+2 |

Tier 2 coding variants are at on-target sites (intended editing).

### Structural Variants & CNVs

| Metric | O2-ko | O2T2-dko |
|--------|:-----:|:--------:|
| Manta somatic SVs (PASS) | 16 | 28 |
| CNVKit segments (gain/loss) | 9 | 17 |
| SVs at predicted OT sites | 0 | 0 |

---

## Figures

### Main Figure 1: Genome-Wide Off-Target Assessment

Suggested layout (2/3 A4 page, min 7pt font, assembled in Illustrator):

**Panel A — Circos plot (O2-ko)**
- File: `analysis/figures/O2-ko_vs_wt.circos.pdf`
- Layers (outside→inside): chromosome ideogram with on-target markers (red triangles), predicted off-target windows (orange=OCaR2/g1), Tier 1+2 observed variants (red=Tier 1, orange=Tier 2), CNV segments (blue=loss, red=gain), SV links (green arcs)
- Shows: 138 predicted sites (g1 only), 1 on-target marker (chr6), 3 Tier 1+2 variants, 9 CNV segments, 16 SV links

**Panel B — Circos plot (O2T2-dko)**
- File: `analysis/figures/O2T2-dko_vs_wt.circos.pdf`
- Same layers but with both guides: 212 predicted sites (g1 orange + g3 purple), 2 on-target markers (chr6+chr11), 6 Tier 1+2 variants, 17 CNV segments, 28 SV links

**Panel C — Mutation spectrum**
- File: `analysis/figures/mutation_spectrum.pdf`
- Top: 6-class mutation spectrum bar chart (C>A, C>G, C>T, T>A, T>C, T>G) for both clones
- Bottom: 16-bin trinucleotide context (NCC>NTC) bar chart
- Shows C>T dominance (>92%) and TC/CC motif enrichment

**Panel D — IGV screenshots** (pending full-depth CRAMs from Helix)
- On-target locus: OCaR2/chr6 showing homozygous editing (AF>0.95)
- Off-target locus: chr17:29,607,330 showing heterozygous hit (AF~0.48)

### Supplementary Figure S1: Variant Classification & Overlap

**Panel A — Filtering funnel**
- File: `analysis/figures/filtering_funnel.pdf` + `analysis/figures/filtering_funnel.tsv`
- Horizontal bar chart: Total variants → CBE signature → at predicted OT → in editing window → coding impact
- Both clones side-by-side

**Panel B — C>T odds ratio**
- File: `analysis/figures/odds_ratio_barplot.pdf`
- Bar chart with 95% CI error bars, dashed line at OR=1 (null)
- O2-ko: 65.7x, O2T2-dko: 104.5x

**Panel C — Venn diagram**
- File: `analysis/figures/venn_overlap.pdf`
- Proportional Euler diagram showing O2-ko unique (9,103), O2T2-dko unique (17,513), shared (73, 0.3%)

### Supplementary Figure S2: Read Depth & Allele Fraction

**Panel A — Depth distribution by tier**
- File: `analysis/figures/depth_distribution.pdf`
- Boxplots of tumor DP and AF stratified by tier (Tier 1+2 vs Tier 3 vs Tier 4)

**Panel B — Table: Tier 1+2 variant details with depth**
- Data in QC report Section 6
- All Tier 1+2 variants with DP, AD, AF for tumor and normal

---

## Methods Text (Draft Components)

### Sample Preparation & Sequencing

hiPSC clones were generated using evoBE4max cytosine base editor with guide RNAs targeting OCaR2/TMEM63B (g1/O2-3: CATAGTCCCAGGCCACCTTC, chr6) and TPC2/TPCN2 (g3/T2-1: AACCCTGCAAGATAGACGGG, chr11). Single-knockout (O2-ko, g1 only) and double-knockout (O2T2-dko, g1+g3) clones were expanded alongside matched wild-type control. Genomic DNA was extracted and subjected to whole-genome sequencing on Illumina platform (paired-end reads).

[USER: Please fill in library prep kit, read length, target coverage, sequencing platform model]

### Bioinformatics Analysis Pipeline

Reads were aligned to GRCh38 using BWA-MEM and processed through nf-core/sarek v3.7.1. Somatic variant calling was performed using GATK Mutect2 in tumor/normal mode, with gnomAD allele frequencies and a 1000 Genomes panel of normals for filtering. Structural variants were called with Manta and copy number variants with CNVKit.

Somatic variants were filtered following Kim et al. (2025): PASS filter, biallelic only, tumor read depth >=15, tumor alternative allele reads >=5, normal alternative allele reads == 0.

Off-target sites were predicted using Cas-OFFinder with <=3 mismatches and <=1 DNA bulge (RNA bulges excluded). Observed variants were classified into four tiers: Tier 1 (C>T/G>A at predicted off-target site within the evoBE4max editing window C3-10), Tier 2 (variant at predicted site but outside editing window), Tier 3 (C>T/G>A not at a predicted site), and Tier 4 (non-CBE substitution). Sensitivity analyses confirmed that including RNA bulge sites (expanding from 420 to 1,493 predicted sites) did not alter the tier classification. An orthogonal, prediction-free analysis tested all HIGH-impact variants for guide sequence homology; none showed similarity beyond on-target loci (minimum 8 mismatches).

Variants were annotated with Ensembl VEP v115 using ClinVar and COSMIC v103 databases. Trinucleotide context was determined by extracting flanking bases from the GRCh38 reference; G>A variants were reverse-complemented to report C>T strand context. C-to-T enrichment was quantified as an odds ratio relative to a null model of equal probability (1/6) for each of 6 pyrimidine-normalized substitution classes.

Circular genome plots were generated using the R package circlize, integrating predicted off-target windows, observed Tier 1+2 variants, CNV segments, and structural variant breakpoint links.

### Software Versions

| Tool | Version |
|------|---------|
| nf-core/sarek | 3.7.1 |
| GATK Mutect2 | (bundled with sarek) |
| Manta | (bundled with sarek) |
| CNVKit | (bundled with sarek) |
| Ensembl VEP | 115 |
| ClinVar | (current at time of analysis) |
| COSMIC | v103 |
| Cas-OFFinder | (version used for prediction) |
| R / circlize | (version on analysis machine) |
| Reference genome | GRCh38 (Ensembl primary assembly) |

### Key Reference

Kim M, et al. (2025) Comprehensive off-target analysis for base editors and prime editors using whole genome sequencing. *Exp Mol Med*. https://doi.org/10.1038/s12276-025-01422-3

---

## SNP-Array Karyotyping (Complementary Data)

SNP-array karyotyping was performed across edited clones to assess genome integrity. Results:
- **OCaR2 sKO clone 1 (O2-ko):** 475 kbp duplication on Chromosome 2p
- All other clones: no major CNVs detected by SNP-array

This is consistent with the WGS CNVKit findings. The chr2p duplication in O2-ko should be noted in the manuscript and cross-referenced with the WGS CNV data.

[USER: Please provide the SNP-array platform, software used for CNV calling, and whether this duplication overlaps any genes of interest or predicted off-target sites]

---

## Sensitivity Analyses

### RNA Bulge Sensitivity (3MM)

The primary analysis excluded RNA bulge predictions. The raw Cas-OFFinder files included RNA bulge sites:
- g1/OCaR2: 790 RNA bulge sites (excluded from 1,052 total raw lines)
- g3/TPC2: 283 RNA bulge sites (excluded from 441 total raw lines)

Including RNA bulges expanded the search from 420 to 1,493 predicted sites. **Tier classification was unchanged:** Tier 1 and Tier 2 counts remained identical for both clones, confirming no off-target variants were missed by excluding RNA bulge configurations.

### 4MM Mismatch Sensitivity

[PENDING: Awaiting Cas-OFFinder re-run at ≤4 mismatches. Results will be added here.]

### Orthogonal Guide Homology Check (Prediction-Free)

All 66 HIGH-impact variants (29 O2-ko + 37 O2T2-dko) were tested for guide sequence homology by extracting ±25bp flanking sequence and sliding a 20-mer window against g1 and g3 guide sequences.

| Result | Count |
|--------|:-----:|
| Variants with ≤5 mismatches | 4 (all at on-target loci: TMEM63B chr6, TPCN2 chr11) |
| Variants with 6-8 mismatches | 4 |
| Variants with >8 mismatches | 58 |
| Closest off-target match | 8 mismatches |

**Conclusion:** No HIGH-impact variant shows guide homology outside on-target sites. The 4 variants with 0MM are at the intended editing loci (TMEM63B and TPCN2). All genuine off-target HIGH-impact variants have ≥8 mismatches to any guide, far beyond the range of Cas9-mediated editing.

### Functional Safety Assessment (All Tiers)

A consolidated safety table (`analysis/sensitivity/safety_variants.tsv`) includes all 67 variants that are either HIGH-impact or ClinVar pathogenic/likely_pathogenic:

| Verdict | Count | Description |
|---------|:-----:|-------------|
| Guide-directed (Tier 1+2) | 4 | All at on-target loci (TMEM63B, TPCN2) |
| Stochastic-clonal (AF ≥ 0.4) | 25 | CBE-induced but not guide-directed; clonal |
| Stochastic-subclonal (AF < 0.4) | 4 | Low-frequency, likely late deamination |
| Below somatic filters | 34 | Did not pass Kim et al. filtering (DP<15 or AD<5); low-confidence |

Notable variants requiring manual review:
- **ASS1** (chr9:130,489,332) — splice acceptor, ClinVar Likely_pathogenic, Tier 3, AF 0.50 (clonal), 9MM from nearest guide → stochastic CBE hit in a metabolic gene
- **No HIGH-impact variants show guide homology** (all ≥8MM from any guide)

---

## Go/No-Go Summary

| Clone | Decision | Key Findings |
|-------|----------|-------------|
| O2-ko | CONDITIONAL GO | 1 genuine off-target SNV (non-coding, chr17). 0 Tier 1 coding. 2 ClinVar hits are Tier 3 (stochastic, not guide-directed). ASS1 splice variant warrants manual review. |
| O2T2-dko | CONDITIONAL GO | 0 genuine off-target SNVs (Tier 1 hit is on-target TPC2). 3 off-target indels at 3MM sites (non-coding). 0 ClinVar pathogenic. |

---

## Data Availability

- Code and analysis pipeline: https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE
- Raw sequencing data: [accession pending]
- Processed variant tables: included in repository under `analysis/`
