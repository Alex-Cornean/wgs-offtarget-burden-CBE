#!/usr/bin/env bash
# prepare_zenodo_vcf.sh
#
# Prepare Kim et al.-filtered, normal-column-stripped VCFs for Zenodo deposition.
#
# For each edited clone (O2-ko, O2T2-dko), this script:
#   1. Applies Kim et al. 2025 high-confidence somatic filters:
#        PASS, biallelic, tumor DP >= 15, tumor alt reads >= 5, normal alt reads == 0
#   2. Removes the matched normal (wild-type) sample column
#   3. Strips Mutect2/gnomAD QC INFO fields (population AF, LoD scores, artifact tags)
#        — the VEP CSQ annotation and ClinVar/COSMIC custom fields are retained
#   4. bgzips and tabix-indexes the output
#
# Output: analysis/zenodo/<LABEL>.somatic.kim-filtered.vcf.gz  (+ .tbi)
#
# Usage:
#   bash scripts/prepare_zenodo_vcf.sh [RESULTS_ANNOTATED]
#
# Default RESULTS_ANNOTATED: results_smoke_annotated
# For full-depth results: bash scripts/prepare_zenodo_vcf.sh results_full_annotated
#
# Requirements: bcftools (>=1.12), bgzip, tabix

set -euo pipefail

RESULTS_ANNOTATED="${1:-results_smoke_annotated}"
OUTDIR="analysis/zenodo"
mkdir -p "$OUTDIR"

# Mutect2/gnomAD-derived INFO tags to strip.
# These are population-level or QC-only fields; not donor-specific.
# The VEP CSQ field and ClinVar/COSMIC custom annotations are preserved.
REMOVE_INFO="INFO/POPAF,INFO/GERMQ,INFO/NLOD,INFO/TLOD,INFO/SEQQ,\
INFO/STRANDQ,INFO/CONTQ,INFO/ROQ,INFO/ECNT,INFO/IN_PON,\
INFO/MQ,INFO/MMQ,INFO/MFRL,INFO/MBIAS,INFO/NALOD"

process_pair() {
  local PAIR="$1"
  local LABEL="$2"

  # Locate annotated VCF
  local VCF
  VCF="$(find "${RESULTS_ANNOTATED}/annotation/${PAIR}/" \
        -name "*_VEP.ann.vcf.gz" 2>/dev/null | head -1)"
  if [[ -z "$VCF" ]]; then
    echo "ERROR: No annotated VCF found for ${PAIR} under ${RESULTS_ANNOTATED}" >&2
    echo "       Expected path: ${RESULTS_ANNOTATED}/annotation/${PAIR}/*_VEP.ann.vcf.gz" >&2
    return 1
  fi
  echo "==> Processing ${LABEL}"
  echo "    Input:  ${VCF}"

  # Derive tumor/normal sample names from PAIR string (<tumor>_vs_<normal>)
  # Mutect2 VCF sample order in sarek: tumor first, normal second.
  # We verify this against the VCF header.
  local TUMOR_SAMPLE NORMAL_SAMPLE
  TUMOR_SAMPLE="$(echo "$PAIR" | sed 's/_vs_.*//')"
  NORMAL_SAMPLE="$(echo "$PAIR" | sed 's/.*_vs_//')"

  # Sanity-check: confirm both names appear in VCF header
  local VCF_SAMPLES
  VCF_SAMPLES="$(bcftools query -l "$VCF")"
  if ! echo "$VCF_SAMPLES" | grep -qF "$TUMOR_SAMPLE"; then
    echo "ERROR: Tumor sample '${TUMOR_SAMPLE}' not found in VCF header." >&2
    echo "       VCF samples: ${VCF_SAMPLES}" >&2
    return 1
  fi
  if ! echo "$VCF_SAMPLES" | grep -qF "$NORMAL_SAMPLE"; then
    echo "ERROR: Normal sample '${NORMAL_SAMPLE}' not found in VCF header." >&2
    echo "       VCF samples: ${VCF_SAMPLES}" >&2
    return 1
  fi
  echo "    Tumor:  ${TUMOR_SAMPLE}"
  echo "    Normal: ${NORMAL_SAMPLE}"

  local OUT="${OUTDIR}/${LABEL}.somatic.kim-filtered.vcf.gz"

  # Pipeline:
  #   Step 1: PASS filter + biallelic (no multi-allelic sites)
  #   Step 2: Kim et al. FORMAT filters using sample names
  #             tumor DP >= 15, tumor alt reads >= 5, normal alt reads == 0
  #   Step 3: Strip normal sample column (retain only edited clone FORMAT fields)
  #   Step 4: Remove Mutect2/gnomAD INFO tags; keep VEP CSQ + ClinVar/COSMIC
  bcftools view -f PASS -m2 -M2 "$VCF" \
    | bcftools view \
        -i "FORMAT/DP[@${TUMOR_SAMPLE}]>=15 \
            && FORMAT/AD[@${TUMOR_SAMPLE}:1]>=5 \
            && FORMAT/AD[@${NORMAL_SAMPLE}:1]==0" \
    | bcftools view -s "^${NORMAL_SAMPLE}" \
    | bcftools annotate --remove "$REMOVE_INFO" \
    | bgzip -c > "$OUT"

  tabix -p vcf "$OUT"

  local N
  N="$(bcftools view -H "$OUT" | wc -l | tr -d ' ')"
  echo "    Output: ${OUT} (${N} variants)"
  echo "    Index:  ${OUT}.tbi"
}

# --- Process both clone pairs ---

process_pair \
  "240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt" \
  "O2-ko_vs_wt"

process_pair \
  "240702-hiPSC-O2T2dko-111_vs_240702-hiPSC-wt" \
  "O2T2-dko_vs_wt"

echo ""
echo "==> Zenodo VCF preparation complete."
echo "    Files ready for upload in ${OUTDIR}/"
echo "    Upload to Zenodo along with analysis/zenodo/README_zenodo.md"
