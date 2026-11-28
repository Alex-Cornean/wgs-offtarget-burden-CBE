# Materials and Methods

## DNA Extraction and Quality Control

Genomic DNA was extracted from hiPSC pellets stored at −80 °C using the Monarch Genomic DNA Purification Kit (New England Biolabs, #T3010) according to the manufacturer's instructions. DNA was quantified using the Qubit dsDNA BR Assay (Thermo Fisher Scientific), yielding concentrations of 68.5 ng/µl (wild-type), 53.4 ng/µl (O2-sKO_1), and 87.8 ng/µl (O2T2-dKO). DNA integrity was assessed using the Agilent Genomic DNA ScreenTape assay on an Agilent TapeStation system. All samples showed high-molecular-weight DNA with DNA Integrity Numbers (DIN) of 7.6 (wild-type), 8.1 (O2-sKO_1), and 8.5 (O2T2-dKO), and fragment sizes ranging from 205 to >60,000 bp, confirming suitability for whole-genome sequencing library preparation.

## Whole-Genome Sequencing

Whole-genome sequencing was performed by Azenta Life Sciences (GENEWIZ Germany) using their Short-Read Human Whole-Genome Sequencing service. Sequencing was carried out on an Illumina NovaSeq platform (2×150 bp paired-end reads), targeting a mean genome coverage of 30×. **WGS was generated for five edited hiPSC clones — two evoBE4max OCaR2 single-knockout clones (O2-sKO clones 1 and 2), the evoBE4max OCaR2/TPC2 double-knockout clone (O2T2-dKO), the CBE-T1.46 OCaR2/TPC1/TPC2 triple-knockout clone (O2T1T2-tKO), and a transfection-matched deaminase control (exposed to the OCaR2 guide and evoBE4max but wild-type at the OCaR2 locus) — each alongside the matched parental wild-type line. Clone identity was verified directly from the WGS data by confirming the expected on-target edits at each intended guide locus prior to all downstream analyses.**

## Bioinformatics Analysis

### Read Alignment and Variant Calling

Sequencing reads were processed using the nf-core/sarek pipeline (v3.7.1) (Garcia et al., 2020; Ewels et al., 2020). In brief, reads were aligned to the GRCh38 human reference genome using BWA-MEM (Li, 2013). Duplicate reads were marked using GATK MarkDuplicates, and base quality score recalibration (BQSR) was performed using GATK BaseRecalibrator (McKenna et al., 2010; Van der Auwera and O'Connor, 2020).

Somatic single nucleotide variants (SNVs) and small insertions/deletions (indels) were identified using GATK Mutect2 (Benjamin et al., 2019) in tumor/normal mode, with each edited clone analyzed against the matched wild-type control. Germline variants were filtered using the Genome Aggregation Database (gnomAD) allele frequencies, and a panel of normals (PoN) from the 1000 Genomes Project was applied to remove recurrent technical artifacts. Additional filters included assessment for cross-sample contamination (CalculateContamination) and correction for orientation bias artifacts (CollectF1R2Counts and LearnReadOrientationModel).

Structural variants were called using Manta (Chen et al., 2016), and copy number variants were detected using CNVKit (Talevich et al., 2016). All variant callers were executed as part of the nf-core/sarek pipeline with default parameters.

### Somatic Variant Filtering

High-confidence somatic variants were identified following the filtering strategy described by Kim et al. (2025). Specifically, variants were required to: (1) pass all standard Mutect2 filters (PASS), (2) be biallelic, (3) have a tumor read depth of ≥15, (4) have ≥5 reads supporting the alternate allele in the tumor sample, and (5) have zero alternate allele reads in the matched normal sample. Analysis was restricted to canonical chromosomes (chr1–22, X, Y). **The biallelic requirement (criterion 2) was relaxed only at the three intended on-target loci (TMEM63B/OCaR2, TPCN1/TPC1, TPCN2/TPC2) so that multiallelic (compound-biallelic) on-target knockout edits were retained for visualization. Variant burdens were additionally normalized to the callable genome (per callable gigabase), defined per clone as positions with ≥15× coverage in both the clone and the matched wild-type sample (mosdepth).**

### Variant Annotation

Filtered somatic variants were annotated using the Ensembl Variant Effect Predictor (VEP, v115) (McLaren et al., 2016) with the ClinVar database for clinical significance and the Catalogue of Somatic Mutations in Cancer (COSMIC, v103) for known cancer-associated mutations. Functional impact was classified using VEP IMPACT categories (HIGH, MODERATE, LOW, MODIFIER).

## Off-Target Prediction and Tiered Classification

### Cas-OFFinder Prediction

Potential off-target sites for each guide RNA were predicted using Cas-OFFinder (Bae et al., 2014) with the following parameters: up to 3 mismatches, up to 1 DNA bulge, and no RNA bulges, using the SpCas9 NGG PAM. Predictions were generated for guide g1 (OCaR2/TMEM63B: 5'-CATAGTCCCAGGCCACCTTC-3', chr6)**,** guide g3 (TPC2/TPCN2: 5'-AACCCTGCAAGATAGACGGG-3', chr11)**, and guide g2 (TPC1/TPCN1: 5'-CGCTCACATAGATGCCAAGC-3', chr12), yielding 262, 158, and 89 predicted sites, respectively. For each clone, predicted-site overlap was assessed using only the guides that clone received: g1 for the OCaR2 single-knockout clones, g1+g3 for the OCaR2/TPC2 double-knockout clone (420 sites, 212 merged windows), and g1+g2+g3 for the OCaR2/TPC1/TPC2 triple-knockout clone (509 sites, 266 merged windows). Directly overlapping or book-ended predicted sites were merged using bedtools merge (default distance = 0 bp).**

### Tiered Variant Classification

Observed somatic variants were classified into four tiers based on their spatial relationship to predicted off-target sites and the cytosine base editor (CBE) mutation signature:

- **Tier 1:** C>T or G>A substitution located at a predicted off-target site, with the edited cytosine falling within the evoBE4max editing window (protospacer positions 3–10 from the PAM-distal end).
- **Tier 2:** Any variant located at a predicted off-target site but outside the editing window, including indels at predicted sites.
- **Tier 3:** C>T or G>A substitution not located at any predicted off-target site (CBE-like stochastic background).
- **Tier 4:** Non-CBE substitution (e.g., C>A, T>C) not consistent with cytosine deaminase activity.

## Sensitivity Analyses

### Orthogonal Guide Homology Check

As a prediction-free validation, all HIGH-impact somatic variants **across the edited clones** were tested for sequence homology to the guide RNAs. For each variant, ±25 bp of flanking genomic sequence was extracted from the GRCh38 reference using samtools faidx, and a 20-mer sliding window was compared to both forward and reverse complement of each guide sequence. **Each clone's variants were tested only against the guide(s) that clone received (g1 for OCaR2 single-knockout clones; g1+g3 for the double-knockout clone; g1+g2+g3 for the triple-knockout clone).** The minimum number of mismatches to any **such** guide was recorded. All HIGH-impact variants outside on-target loci showed **≥7** mismatches to the nearest guide, far exceeding the established range of Cas9-mediated editing (typically ≤5 mismatches), providing independent evidence that these variants are not guide-directed off-targets.

## Statistical Analysis

C>T mutation enrichment was quantified as an odds ratio relative to a null model assuming equal probability (1/6) for each of the six pyrimidine-normalized substitution classes (C>A, C>G, C>T, T>A, T>C, T>G). Ninety-five percent confidence intervals were calculated using the log method. Trinucleotide context analysis was performed by extracting the 5' and 3' flanking bases from the GRCh38 reference for all C>T variants; G>A variants were reverse-complemented to report the C>T strand context.

## Visualization

Circular genome plots integrating predicted off-target windows, observed Tier 1+2 variants, CNV segments, and structural variant breakpoint links were generated using the R package circlize (Gu et al., 2014). All other manuscript figures (mutation spectra, variant landscape, filtering funnels, read depth distributions, variant overlap diagrams) were generated using ggplot2 (Wickham, 2016) in R. Tier 1 and Tier 2 variants were visually inspected using the IGV-Web application (v2.4.3; Robinson et al., 2011) to confirm read-level support, including assessment of mapping quality, read strand balance, and absence of artifact signatures.

## Software Versions

The analysis pipeline and all post-processing scripts are archived at https://doi.org/10.5281/zenodo.20506480.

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
| R | 4.2.1 |
| ggplot2 | 3.5.1 |
| circlize | 0.4.15 |
| patchwork | 1.2.0 |
| ggrepel | 0.9.2 |
| eulerr | 7.0.0 |
| IGV-Web | 2.4.3 |
| Python | 3.9.6 (standard library only) |
| Reference genome | GRCh38 (Ensembl primary assembly) |

## References

- Bae S, Park J, Kim JS. Cas-OFFinder: a fast and versatile algorithm that searches for potential off-target sites of Cas9 RNA-guided endonucleases. *Bioinformatics*. 2014;30(10):1473-1475.
- Benjamin D, Sato T, Cibulskis K, et al. Calling somatic SNVs and indels with Mutect2. *bioRxiv*. 2019:861054.
- Chen X, Schulz-Trieglaff O, Shaw R, et al. Manta: rapid detection of structural variants and indels for germline and cancer sequencing applications. *Bioinformatics*. 2016;32(8):1220-1222.
- Ewels PA, Peltzer A, Fillinger S, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol*. 2020;38(3):276-278.
- Garcia M, Juhos S, Larsson M, et al. Sarek: a portable workflow for whole-genome sequencing analysis of germline and somatic variants. *F1000Research*. 2020;9:63.
- Gaudelli NM, Lam DK, Rees HA, et al. Directed evolution of adenine base editors with increased activity and therapeutic application. *Nat Biotechnol*. 2020;38(7):892-900.
- Gu Z, Gu L, Eils R, et al. circlize implements and enhances circular visualization in R. *Bioinformatics*. 2014;30(19):2811-2812.
- Kim M, Kim DE, Lee JB, et al. Comprehensive off-target analysis for base editors and prime editors using whole genome sequencing. *Exp Mol Med*. 2025. https://doi.org/10.1038/s12276-025-01422-3.
- Li H. Aligning sequence reads, clone sequences and assembly contigs with BWA-MEM. *arXiv*. 2013:1303.3997.
- McKenna A, Hanna M, Banks E, et al. The Genome Analysis Toolkit: a MapReduce framework for analyzing next-generation DNA sequencing data. *Genome Res*. 2010;20(9):1297-1303.
- McLaren W, Gil L, Hunt SE, et al. The Ensembl Variant Effect Predictor. *Genome Biol*. 2016;17(1):122.
- Robinson JT, Thorvaldsdottir H, Winckler W, et al. Integrative genomics viewer. *Nat Biotechnol*. 2011;29(1):24-26.
- Talevich E, Shain AH, Botton T, Bastian BC. CNVkit: genome-wide copy number detection and visualization from targeted DNA sequencing. *PLoS Comput Biol*. 2016;12(4):e1004873.
- Van der Auwera GA, O'Connor BD. *Genomics in the Cloud*. O'Reilly Media; 2020.
- Wickham H. *ggplot2: Elegant Graphics for Data Analysis*. Springer-Verlag; 2016.
- Zuo E, Sun Y, Wei W, et al. Cytosine base editor generates substantial off-target single-nucleotide variants in mouse embryos. *Science*. 2019;364(6437):289-292.
