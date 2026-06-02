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
| AC context (all) | 1.1% | 0.8% |
| GC context (all) | <3% | <3% |

TC motif: ~40%, CC motif: ~41-42%, AC: ~1%, GC: <3%. Consistent with rAPOBEC1-based deaminase (evoBE4max). The low AC context frequency (O2-ko: 1.1%, O2T2-dko: 0.8%) confirms minimal editing at non-preferred motifs.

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

### Main Figure 1: Off-Target Burden Analysis of CBE-Edited hiPSC Clones

Assembled in Illustrator on A4. Clone colors: O2-ko=#D1D3D4, O2T2-dko=#59595C.

**Panel A — 6-class mutation spectrum** (full width)
- Source: `analysis/figures/mutation_spectrum.pdf` (top panel only, split in Illustrator; height compressed ~50%)
- 6-class mutation spectrum bar chart (C>A, C>G, C>T, T>A, T>C, T>G) for both clones
- Message: C>T dominance at 92.9% (O2-ko) / 95.4% (O2T2-dko) confirms CBE signature

**Panel B — Variant landscape** (full width)
- File: `analysis/figures/variant_landscape.pdf`
- Scatter plot: AF (y-axis) vs Tier (x-axis, reversed: Tier 4 → Tier 1)
- Point color = VEP IMPACT (HIGH=#dd1c77, MODERATE=#c994c7, LOW/MODIFIER=#e7e1ef)
- Point opacity = Tier (1.0/0.8/0.6/0.4); point size = impact severity
- Gene labels on Tier 1+2 and clonal HIGH Tier 1-3 (AF >= 0.4). On-target sites have 1pt stroke added in Illustrator.
- Faceted by clone

**Panel C — Venn diagram** (~2/5 width)
- File: `analysis/figures/venn_overlap.pdf`
- Proportional Euler diagram: O2-ko unique (9,103), O2T2-dko unique (17,513), shared (73, 0.3%)
- Each region annotated with HIGH-impact variant count
- Message: clones are independent, stochastic origin

**Panel D — Filtering funnel** (~3/5 width, next to Panel C)
- File: `analysis/figures/filtering_funnel.pdf` (86mm × 80mm)
- Horizontal bar chart: Total → CBE signature → Tier 1+2 → HIGH at Tier 1+2
- Pseudo-log scale
- Message: 17,586 → 6 → 2

### Supplementary Figure S1

**Panel A — Circos plots** (full width)
- Files: `analysis/figures/O2-ko_vs_wt.circos.pdf`, `analysis/figures/O2T2-dko_vs_wt.circos.pdf`
- Layers: chromosome ideogram + on-target markers, predicted OT windows (orange=g1, purple=g3), Tier 1+2 variants, CNV segments, SV links

**Panel A' — Circos legend** (~1/4 width)

**Panel B — Orthogonal Guide Homology** (~3/4 width, next to A')
- File: `analysis/figures/guide_homology_dotplot.pdf` (120mm × 40mm)
- Strip/dot plot: min mismatches to nearest guide for 66 HIGH-impact variants
- On-target (0 MM) labeled; shaded Cas9 editing range (0-5 MM, based on Hsu et al. 2013; Tsai et al. 2015)
- Key finding: all off-target HIGH-impact variants >= 8 mismatches

**Panel C — Trinucleotide Context** (full width)
- File: `analysis/figures/trinuc_context.pdf` (compressed height)
- 16-bin NCC>NTC bar chart, alternating 5' base shading
- TC/CC motif enrichment (~40-42% each), low AC (1.1%/0.8%)

### Supplementary Figure S2

**Panel A — Read Depth & Allele Fraction** (~3/4 width)
- File: `analysis/figures/depth_distribution.pdf` (110mm × 60mm)
- Violin + jitter of DP and AF by tier (Tier 4 | Tier 3 | Tier 1+2)

**Panel B — C>T Odds Ratio** (~1/4 width, next to A)
- File: `analysis/figures/odds_ratio_barplot.pdf` (40mm × 60mm)
- Bar chart with 95% CI, O2-ko: 65.7x, O2T2-dko: 104.5x

**Panel C — IGV: OCaR2 on-target** (full width)
- On-target locus chr6:44,135,019-44,135,042

**Panel D — IGV: TPC2 on-target** (full width)
- On-target locus chr11:69,057,535-69,057,558

### Supplementary Figure S3: IGV Off-Target Sites (I)

**Panel A — ASS1 splice_acceptor** (full width)
- HIGH-impact stochastic CBE variant, ClinVar Likely_pathogenic

**Panel B — ADAMTS13 missense** (full width)
- HIGH-impact stochastic CBE variant

### Supplementary Figure S4: IGV Off-Target Sites (II)

**Panel A — chr17:29,606,830-29,607,830** (full width)
- O2-ko Tier 1 G>A off-target

**Panel B — chr1:159,653,707-159,654,707** (full width)
- O2T2-dko Tier 2 CCC>TTT off-target indel

**Panel C — chr15:64,141,083-64,141,087** (full width)
- O2T2-dko Tier 2 GG>AA (two sections combined)

---

## Methods Text (Draft Components)

### Sample Preparation & Sequencing

hiPSC clones were generated using evoBE4max cytosine base editor with guide RNAs targeting OCaR2/TMEM63B (g1/O2-3: CATAGTCCCAGGCCACCTTC, chr6) and TPC2/TPCN2 (g3/T2-1: AACCCTGCAAGATAGACGGG, chr11). Single-knockout (O2-ko, g1 only) and double-knockout (O2T2-dko, g1+g3) clones were expanded alongside matched wild-type control.

Genomic DNA was extracted from hiPSC pellets stored at −80 °C using the Monarch Genomic DNA Purification Kit (New England Biolabs, #T3010). DNA was quantified using the Qubit dsDNA BR Assay (68.5, 53.4, and 87.8 ng/µl for wt, O2-ko, and O2T2-dko, respectively). DNA integrity was confirmed by Agilent Genomic DNA ScreenTape analysis (DIN 7.6–8.5, fragment sizes 205–>60,000 bp).

Whole-genome sequencing was performed by Azenta Life Sciences (GENEWIZ Germany) using their Short-Read Human WGS service on an Illumina NovaSeq platform (2×150 bp paired-end, 30× target coverage).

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
| GATK (Mutect2, BQSR) | 4.x (bundled with sarek) |
| BWA-MEM | 0.7.x (bundled with sarek) |
| Manta | (bundled with sarek) |
| CNVKit | (bundled with sarek) |
| Ensembl VEP | 115 |
| ClinVar | 2025 release |
| COSMIC | v103 |
| Cas-OFFinder | 2.4 (web) / 3.0 (offline, bulge verification) |
| R / ggplot2 / circlize | 4.x / 3.x / 0.4.x |
| Reference genome | GRCh38 (Ensembl primary assembly) |

### Key Reference

Kim M, et al. (2025) Comprehensive off-target analysis for base editors and prime editors using whole genome sequencing. *Exp Mol Med*. https://doi.org/10.1038/s12276-025-01422-3

---

## SNP-Array Karyotyping (Complementary Data)

SNP-array karyotyping was performed across edited clones to assess genome integrity. Results:
- **OCaR2 sKO clone 1 (O2-ko):** 475 kbp duplication on Chromosome 2p
- All other clones: no major CNVs detected by SNP-array

This is consistent with the WGS CNVKit findings. The chr2p duplication in O2-ko should be noted in the manuscript and cross-referenced with the WGS CNV data.

[TODO: Add SNP-array platform, CNV calling software, and overlap assessment with predicted off-target sites]

---

## Sensitivity Analyses

### RNA Bulge Sensitivity (3MM)

The primary analysis excluded RNA bulge predictions. The raw Cas-OFFinder files included RNA bulge sites:
- g1/OCaR2: 790 RNA bulge sites (excluded from 1,052 total raw lines)
- g3/TPC2: 283 RNA bulge sites (excluded from 441 total raw lines)

Including RNA bulges expanded the search from 420 to 1,493 predicted sites. **Tier classification was unchanged:** Tier 1 and Tier 2 counts remained identical for both clones, confirming no off-target variants were missed by excluding RNA bulge configurations.

### 4MM Mismatch Sensitivity

Not pursued. The orthogonal guide homology check (see below) provides stronger evidence that no HIGH-impact variants are guide-directed, making additional mismatch threshold expansion unnecessary.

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

- **Analysis pipeline (code archive):** https://doi.org/10.5281/zenodo.20506480
- **GitHub repository:** https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE
- **Processed VCF files (Kim-filtered, normal column removed):** [Zenodo VCF deposit DOI — pending upload]
- **Raw sequencing data:** Cannot be deposited per MTA with Greenstone Biosciences (GSB-L15 line).
