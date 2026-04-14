---
output:
  html_document: default
  pdf_document: default
---
# QC Report: CBE Off-Target Burden Analysis

**Date:** 2026-03-21
**Pipeline:** nf-core/sarek v3.7.1 (Mutect2 + Manta + CNVKit)
**Annotation:** VEP v115 + ClinVar + COSMIC v103
**Reference:** GRCh38 / hg38
**Base editor:** evoBE4max (editing window C3-10)
**Filtering:** Kim et al. 2025 (biallelic, tumor DP>=15, alt reads>=5, normal alt==0, PASS)

---

## 1. Experimental Design

| Item | Details |
|------|---------|
| Control | 240702-hiPSC-wt (wild-type iPSC) |
| Clone 1 | O2-ko (OCaR2 knockout, single guide) |
| Clone 2 | O2T2-dko (OCaR2 + TPC2 double knockout, two guides) |

### Guides

| Guide | Target Gene | Chromosome | gRNA Sequence | On-target Locus |
|-------|------------|------------|---------------|-----------------|
| g1 / O2-3 | OCaR2/TMEM63B | chr6 | CATAGTCCCAGGCCACCTTC | chr6:44,135,019-44,135,042 |
| g3 / T2-1 | TPC2/TPCN2 | chr11 | AACCCTGCAAGATAGACGGG | chr11:69,057,535-69,057,558 |

### Predicted Off-Target Sites (Cas-OFFinder)

- Search: <=3 mismatches, DNA bulge <=1, **no RNA bulge**
- g1/O2: 262 sites (2 at 0MM, 1 at 1MM, 17 at 2MM, 242 at 3MM)
- g3/T2: 158 sites (1 at 0MM, 5 at 1MM, 14 at 2MM, 138 at 3MM)
- **Total: 420 sites (212 merged windows)**

---

## 2. Variant Summary

| Metric | O2-ko vs. WT | O2T2-dko vs. WT |
|--------|:------------:|:---------------:|
| Total somatic SNVs | 9,027 | 17,417 |
| Total somatic indels | 149 | 169 |
| **CBE signature (C>T / G>A)** | **8,389 (92.9%)** | **16,622 (95.4%)** |

The high CBE signature fraction (>90%) confirms that the majority of observed de novo variants are consistent with cytosine base editor activity.

---

## 3. Tiered Variant Classification

Variants are classified into tiers based on their likelihood of being CBE-induced off-target edits:

| Tier | Definition | O2-ko | O2T2-dko |
|------|-----------|:-----:|:--------:|
| **Tier 1** | C>T/G>A at predicted OT site, within editing window (C3-10) | **1** | **1** |
| **Tier 2** | Variant at predicted OT site, outside editing window | **2** | **5** |
| **Tier 3** | C>T/G>A not at predicted site (background somatic) | 8,388 | 16,621 |
| **Tier 4** | Non-CBE substitution (background) | 785 | 959 |

### Tier 1 Variants (Highest Confidence CBE Off-Targets)

**O2-ko:**

| Position | Ref>Alt | Guide | Mismatches | Protospacer Pos | Note |
|----------|---------|-------|:----------:|:---------------:|------|
| chr17:29,607,330 | G>A | g1 | 3 | 9 | Off-target SNV |

**O2T2-dko:**

| Position | Ref>Alt | Guide | Mismatches | Protospacer Pos | Note |
|----------|---------|-------|:----------:|:---------------:|------|
| chr11:69,057,574 | G>A | g3 | 0 | 8 | **On-target locus** (T2/TPC2) |

### Tier 2 Variants (At Predicted Sites)

**O2-ko:**

| Position | Ref>Alt | Guide | Mismatches | Protospacer Pos | Note |
|----------|---------|-------|:----------:|:---------------:|------|
| chr6:44,135,057 | GGG>AAA | g1 | 0 | 9 | **On-target locus** (O2/OCaR2) |
| chr6:44,135,058 | GG>AA | g1 | 0 | 8 | **On-target locus** (O2/OCaR2) |

**O2T2-dko:**

| Position | Ref>Alt | Guide | Mismatches | Protospacer Pos | Note |
|----------|---------|-------|:----------:|:---------------:|------|
| chr6:44,135,057 | GGG>AAA | g1 | 0 | 9 | **On-target** (O2/OCaR2) |
| chr11:69,057,577 | GG>AA | g3 | 0 | 5 | **On-target** (T2/TPC2) |
| chr1:159,654,207 | CCC>TTT | g3 | 3 | 3 | Off-target indel |
| chr15:64,141,583 | GG>AA | g3 | 3 | 8 | Off-target indel |
| chr15:64,141,587 | GG>AA | g3 | 3 | 4 | Off-target indel |

**Interpretation:** Most Tier 1+2 variants are at the **on-target loci** (expected editing). Only 1 genuine off-target SNV per clone was detected at a predicted site. The O2T2-dko line has 3 additional off-target indels at 3MM predicted sites.

---

## 4. Functional Impact (PASS Variants)

| Consequence | O2-ko | O2T2-dko |
|-------------|:-----:|:--------:|
| Missense | 167 | 184 |
| Stop gained | 12 | 10 |
| Frameshift | 7 | 4 |
| Splice site (donor/acceptor) | 11 | 23 |
| **HIGH impact total** | **29** | **37** |
| MODERATE impact total | 177 | 189 |
| **ClinVar pathogenic** | **2** | **0** |

### ClinVar Pathogenic Hits (O2-ko only)

| Position | Gene | Consequence | ClinVar | CBE-like? | Clone AF |
|----------|------|------------|---------|:---------:|:--------:|
| chr9:130,489,332 | ASS1 | splice_acceptor | Likely_pathogenic | Yes (G>A) | 0.50 |
| chr9:133,432,654 | ADAMTS13 | missense | Conflicting | Yes (G>A) | 0.08 |

- **ASS1 splice acceptor (AF=0.50)**: Heterozygous hit in argininosuccinate synthase. This is a CBE-signature variant (G>A) but is **NOT at a predicted off-target site** (Tier 3). Likely a stochastic CBE-induced mutation rather than a guide-directed off-target.
- **ADAMTS13 missense (AF=0.08)**: Low VAF, likely subclonal or artifact. Conflicting ClinVar classifications.

### Tier 1+2 Coding Impact

| Metric | O2-ko | O2T2-dko |
|--------|:-----:|:--------:|
| Tier 1 coding (HIGH/MODERATE) | 0 | 0 |
| Tier 2 coding (HIGH/MODERATE) | 2 | 2 |

The Tier 2 coding variants are at on-target sites (TMEM63B at the O2/OCaR2 locus), which is the intended editing effect.

---

## 5. Mutation Spectrum & Trinucleotide Context

### 5a. Mutation Spectrum (6-class)

| Substitution | O2-ko | O2T2-dko |
|:------------:|:-----:|:--------:|
| C>A | 234 (2.6%) | 274 (1.6%) |
| C>G | 98 (1.1%) | 178 (1.0%) |
| **C>T** | **8,389 (92.9%)** | **16,622 (95.4%)** |
| T>A | 65 (0.7%) | 78 (0.4%) |
| T>C | 184 (2.0%) | 184 (1.1%) |
| T>G | 57 (0.6%) | 81 (0.5%) |

The mutation spectrum is overwhelmingly dominated by C>T transitions (pyrimidine-normalized), confirming cytosine base editor activity.

### 5b. C-to-T Odds Ratio

| Clone | C>T fraction | Odds Ratio (95% CI) | Fold Enrichment |
|-------|:------------:|:--------------------:|:---------------:|
| **O2-ko** | 92.9% | **65.7** (59.6-72.5) | 5.6x |
| **O2T2-dko** | 95.4% | **104.5** (96.4-113.4) | 5.7x |

Odds ratios were computed relative to the null model (equal probability for each of 6 substitution classes, ~16.7% each). The massive enrichment (66-105x) is consistent with active cytosine deamination by evoBE4max.

### 5c. Trinucleotide Context (5'-N[C>T]N-3')

| Context | O2-ko | O2T2-dko | Motif |
|:-------:|:-----:|:--------:|:-----:|
| **TCT>TTT** | 24.9% | 25.2% | TC |
| **CCT>CTT** | 17.3% | 17.9% | CC |
| **TCA>TTA** | 15.0% | 14.7% | TC |
| **TCC>TTC** | 14.6% | 14.4% | TC+CC |
| **CCA>CTA** | 13.4% | 13.3% | CC |
| **CCC>CTC** | 10.0% | 10.3% | CC |
| GCT>GTT | 1.0% | 0.9% | GC |
| GCA>GTA | 0.8% | 0.9% | GC |
| Other | <2% | <2% | — |

**Key observations:**
- **TC dinucleotide (APOBEC-like)**: ~40% of C>T SNVs — expected for the rAPOBEC1-based deaminase in evoBE4max
- **5'-CC motif**: ~41-42% — strong CBE-specific enrichment
- **GC context**: <3% — depleted, consistent with known APOBEC1 sequence preferences
- Profiles are nearly identical between clones, confirming a consistent editor signature independent of guide identity

### 5d. Variant Overlap Between Clones (Venn)

| Metric | Count |
|--------|:-----:|
| O2-ko unique | 9,103 |
| O2T2-dko unique | 17,513 |
| **Shared** | **73 (0.3%)** |
| Shared at predicted OT site | 1 (on-target chr6:44,135,057) |

The extremely low overlap (0.3%) confirms that off-target edits are **stochastic** (random genomic C>T events from the CBE deaminase) rather than **guide-directed**. The single shared variant at a predicted site is at the on-target OCaR2 locus, which is expected.

---

## 6. Read Depth at Tier 1+2 Variants

### O2-ko

| Position | Ref>Alt | Tier | Tumor DP | Tumor AD (ref,alt) | Tumor AF | Normal DP |
|----------|---------|:----:|:--------:|:------------------:|:--------:|:---------:|
| chr17:29,607,330 | G>A | 1 | 31 | 17,14 | 0.483 | 31 |
| chr6:44,135,057 | GGG>AAA | 2 | 49 | 23,26 | 0.551 | 43 |
| chr6:44,135,058 | GG>AA | 2 | 50 | 0,50 | 0.973 | 42 |

### O2T2-dko

| Position | Ref>Alt | Tier | Tumor DP | Tumor AD (ref,alt) | Tumor AF | Normal DP |
|----------|---------|:----:|:--------:|:------------------:|:--------:|:---------:|
| chr11:69,057,574 | G>A | 1 | 35 | 18,17 | 0.500 | 44 |
| chr6:44,135,057 | GGG>AAA | 2 | 29 | 0,29 | 0.959 | 43 |
| chr11:69,057,577 | GG>AA | 2 | 35 | 0,35 | 0.964 | 42 |
| chr1:159,654,207 | CCC>TTT | 2 | 17 | 12,5 | 0.429 | 36 |
| chr15:64,141,583 | GG>AA | 2 | 30 | 15,15 | 0.481 | 28 |
| chr15:64,141,587 | GG>AA | 2 | 30 | 15,15 | 0.481 | 28 |

All Tier 1+2 variants are well-supported by sequencing depth (DP >= 17) and show heterozygous (AF ~0.5) or near-homozygous (AF >0.95) allele fractions. On-target sites show high AF (>0.95), consistent with efficient editing. Off-target variants are heterozygous (~0.5), consistent with single-allele editing events.

---

## 7. Go / No-Go Assessment

### Decision Matrix

| Gate | Criterion | O2-ko | O2T2-dko |
|------|-----------|:-----:|:--------:|
| 1 | Tier-1 coding variant at predicted OT | PASS | PASS |
| 2 | Nonsynonymous/splice at high-confidence OT (<=2MM) | PASS | PASS |
| 3 | Large SV at predicted OT site | PASS | PASS |
| 4 | ClinVar pathogenic variants | CAUTION (2) | PASS |
| 5 | On-target fidelity (edits at intended locus) | CONFIRMED | CONFIRMED |
| 6 | Total de novo burden in expected range | See below | See below |

### De Novo Burden Context

Published estimates for iPSC culture-associated mutations: ~50-200 SNVs per clone (Kim et al. 2025; Kwon et al. 2017). Our observed counts (9K-17K) are substantially higher, but this is expected because:

1. **evoBE4max is a cytosine base editor** — it actively deaminates cytosines genome-wide at low rates, producing the characteristic C>T/G>A background (Tier 3)
2. **The CBE signature fraction (>90%) confirms** this is editor-mediated, not culture artifact
3. **Only 1-6 variants overlap predicted off-target sites** out of 420 predicted windows
4. **Zero Tier-1 coding variants** at predicted off-target sites
5. **C>T odds ratio is 66-105x** over the null model, confirming active CBE deamination
6. **Clone overlap is <0.3%**, confirming stochastic rather than guide-directed background

### Overall Decision

| Clone | Decision | Rationale |
|-------|----------|-----------|
| **O2-ko** | **CONDITIONAL GO** | No Tier-1 coding off-targets. 2 ClinVar hits are Tier-3 (not at predicted sites). ASS1 splice variant (AF=0.50) warrants manual review but is not guide-directed. |
| **O2T2-dko** | **CONDITIONAL GO** | No Tier-1 coding off-targets. No ClinVar pathogenic hits. 3 off-target indels at 3MM sites (chr1, chr15) are non-coding. |

**Conditions for final GO:**
- Manual review of ASS1 splice variant in O2-ko (functional consequence for intended experiments)
- Confirm on-target editing is correct allele at OCaR2 (O2-ko) and OCaR2+TPC2 (O2T2-dko)
- If ASS1 function is critical for downstream assays, consider using an alternative clone

---

## 8. Files Generated

| File | Description |
|------|-------------|
| `analysis/tables/<PAIR>.qc_summary.tsv` | One-row QC summary with all metrics |
| `analysis/tables/<PAIR>.coding_variants.tsv` | HIGH/MODERATE impact coding variants for manual review |
| `analysis/tables/<PAIR>.classified_with_depth.tsv` | All classified variants with read depth (DP, AD, AF) |
| `analysis/tables/<PAIR>.trinuc_context.tsv` | Per-variant trinucleotide context |
| `analysis/tables/<PAIR>.trinuc_context_summary.tsv` | Trinucleotide context counts (16 NCC motifs) |
| `analysis/tables/odds_ratio_summary.tsv` | C>T odds ratio for all clones |
| `analysis/circos/<PAIR>.classified_variants.tsv` | All variants with tier classification |
| `analysis/figures/<PAIR>.circos.pdf` | Kim-style circular plot with tier coloring |
| `analysis/figures/mutation_spectrum.pdf` | Mutation spectrum + trinucleotide context figure |
| `analysis/circos/predict_off_3mm.bed` | Predicted off-target sites (<=3MM, no RNA bulge) |
| `analysis/circos/on_target.bed` | On-target sites for all guides |
| `analysis/igv/tier1_tier2_variants.bed` | Tier 1+2 variants for IGV visualization |
| `analysis/igv/regions_of_interest.bed` | Key loci for IGV review |
| `analysis/igv/igv_loci.txt` | Coordinates for IGV navigation |

---

## 9. Methods Summary

**Variant calling:** Somatic variant calling with GATK Mutect2 (tumor/normal mode), structural variants with Manta, copy number with CNVKit, via nf-core/sarek v3.7.1.

**Filtering (Kim et al. 2025):** PASS filter, biallelic only, tumor depth >=15, tumor alt reads >=5, normal alt reads == 0.

**Off-target prediction:** Cas-OFFinder with <=3 mismatches and <=1 DNA bulge (RNA bulges excluded). Guides: CATAGTCCCAGGCCACCTTC (OCaR2) and AACCCTGCAAGATAGACGGG (TPC2).

**Tiered classification:** Observed variants classified by overlap with predicted off-target windows and position within evoBE4max editing window (C3-10). Tier 1 = CBE off-target in editing window; Tier 2 = at predicted site outside window; Tier 3 = CBE-like background; Tier 4 = non-CBE background.

**Annotation:** Ensembl VEP v115 with ClinVar and COSMIC v103 custom annotations. Functional impact assessed by VEP consequence and IMPACT fields.

**Trinucleotide context:** For each C>T/G>A SNV, the 5' and 3' flanking bases were extracted from the GRCh38 reference genome. G>A variants were reverse-complemented to report on the C>T strand. Counts were computed across 16 possible NCC trinucleotide contexts.

**C-to-T odds ratio:** Enrichment of C>T mutations computed relative to a null model of equal probability for each of 6 pyrimidine-normalized substitution classes (1/6 = 16.7% each). 95% CI computed using the log method.

**Variant overlap:** Shared variants between clones identified by exact position match (chr:pos:ref:alt). Low overlap confirms stochastic background mutagenesis.

**Go/no-go gates:** Based on (1) coding variants at predicted off-target sites, (2) ClinVar pathogenic hits, (3) large SVs at predicted sites, (4) on-target fidelity, (5) total de novo burden context, (6) C>T enrichment analysis.
