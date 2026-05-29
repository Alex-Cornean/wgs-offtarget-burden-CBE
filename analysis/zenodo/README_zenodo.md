# Data Deposit: WGS Off-Target Burden Analysis (Cytosine Base Editing)

This deposit accompanies the manuscript:

> Cornean A et al. Whole-genome sequencing assessment of cytosine base editor off-target burden in hiPSC clones. *[Journal]*. *[Year]*.

The analysis pipeline and full reproducibility documentation are available at:  
**https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE**

---

## Files in this deposit

| File | Description |
|------|-------------|
| `O2-ko_vs_wt.somatic.kim-filtered.vcf.gz` | High-confidence somatic variants for OCaR2 knockout clone (O2-ko) vs. wild-type |
| `O2-ko_vs_wt.somatic.kim-filtered.vcf.gz.tbi` | Tabix index for the above |
| `O2T2-dko_vs_wt.somatic.kim-filtered.vcf.gz` | High-confidence somatic variants for OCaR2/TPC2 double knockout clone (O2T2-dko) vs. wild-type |
| `O2T2-dko_vs_wt.somatic.kim-filtered.vcf.gz.tbi` | Tabix index for the above |

---

## Cell lines

- **O2-ko**: OCaR2 (TMEM63B) single knockout, hiPSC line GSB-L15 (Greenstone Biosciences)
- **O2T2-dko**: OCaR2/TPC2 (TMEM63B/TPCN2) double knockout, same parental line

Editing was performed with the evoBE4max cytosine base editor (CBE) using guide RNAs:
- g1 (OCaR2/TMEM63B): 5'-CATAGTCCCAGGCCACCTTC-3' (chr6)
- g3 (TPC2/TPCN2): 5'-AACCCTGCAAGATAGACGGG-3' (chr11)

---

## Variant filtering applied

Somatic variants were called by GATK Mutect2 (v4.x, via nf-core/sarek v3.7.1) in tumor/normal mode (edited clone vs. matched wild-type), annotated with Ensembl VEP v115, ClinVar (2025), and COSMIC v103.

High-confidence somatic variants retained in these VCFs satisfy all of the following criteria (Kim et al. 2025):

1. **PASS** — passed all Mutect2 standard filters
2. **Biallelic** — single alternate allele only (no multi-allelic sites)
3. **Tumor depth ≥ 15** — tumor sample read depth ≥ 15×
4. **Tumor alt reads ≥ 5** — at least 5 reads supporting the alternate allele in the edited clone
5. **No germline contamination** — zero alternate allele reads in the matched wild-type control

Analysis was restricted to canonical chromosomes (chr1–22, X, Y).

---

## Sample column note

The matched wild-type (normal) sample column has been removed from each VCF file. **Only the edited clone's genotype fields are retained** (FORMAT: GT, AD, AF, DP and related Mutect2 per-sample fields).

Mutect2/gnomAD quality-control INFO fields (POPAF, GERMQ, NLOD, TLOD, ECNT, IN_PON, etc.) have been stripped. The VEP CSQ annotation and ClinVar/COSMIC custom fields are preserved.

Raw whole-genome sequencing reads cannot be deposited at this time per agreement with Greenstone Biosciences (MTA holder for line GSB-L15).

---

## Reproducing manuscript figures from these VCFs

1. Clone the analysis pipeline repository:
   ```bash
   git clone https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE.git
   cd wgs-offtarget-burden-CBE
   ```

2. Place the VCF files from this deposit into a directory (e.g., `analysis/zenodo/`).

3. Run the classification and downstream analysis targets using the Makefile.  
   See [Full Protocol](https://github.com/Alex-Cornean/wgs-offtarget-burden-CBE/blob/main/docs/protocols/FULL_PROTOCOL.md) for step-by-step instructions.

---

## Reference

Kim M, Kim DE, Lee JB, et al. Comprehensive off-target analysis for base editors and prime editors using whole genome sequencing. *Exp Mol Med*. 2025. https://doi.org/10.1038/s12276-025-01422-3
