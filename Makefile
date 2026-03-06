# Makefile for WGS Off-Target Burden Analysis (CBE)
#
# Usage:
#   make PAIR=<pair_name> <target>
#
# Examples:
#   make PAIR=240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt all
#   make stage3
#   make annotate
#   make tracks
#   make plot
#

# Default pair (override with make PAIR=xxx)
PAIR ?= 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt

# Directories
RESULTS_BASE ?= results_full
RESULTS_ANNOTATED ?= results_annotated
ANALYSIS_TABLES := analysis/tables
ANALYSIS_CIRCOS := analysis/circos
ANALYSIS_CIRCLIZE := analysis/circlize_inputs
ANALYSIS_FIGURES := analysis/figures
RESOURCES := resources

# Pipeline configs
CONF_BASE := conf/base.config
PARAMS_FULL := params/sarek_full.yml
PARAMS_ANNOTATE := params/sarek_annotate_vep_custom.yml

# Find VCFs and other inputs
MUTECT_VCF := $(shell find $(RESULTS_BASE)/variant_calling/mutect2/$(PAIR)/ -name "*.mutect2.filtered.vcf.gz" 2>/dev/null | head -1)
MANTA_VCF := $(shell find $(RESULTS_BASE)/variant_calling/manta/$(PAIR)/ -name "*.manta.somatic_sv.vcf.gz" 2>/dev/null | head -1)
CNVKIT_CNS := $(shell find $(RESULTS_BASE)/variant_calling/cnvkit/$(PAIR)/ -name "*.call.cns" 2>/dev/null | head -1)
ANNOTATED_VCF := $(shell find $(RESULTS_ANNOTATED)/annotation/$(PAIR)/ -name "*_VEP.ann.vcf.gz" 2>/dev/null | head -1)

# Outputs
VARIANT_TABLE := $(ANALYSIS_TABLES)/$(PAIR).variant_level.with_af.tsv
BURDEN_SUMMARY := $(ANALYSIS_TABLES)/$(PAIR).burden_summary.tsv
OBS_VARIANTS_TSV := $(ANALYSIS_CIRCOS)/$(PAIR).obs_variants.tsv
OBS_VARIANTS_BED := $(ANALYSIS_CIRCOS)/$(PAIR).obs_variants.bed
OVERLAP_TSV := $(ANALYSIS_CIRCOS)/$(PAIR).obs_variants.in_predicted.tsv
OVERLAP_STATS := $(ANALYSIS_TABLES)/$(PAIR).overlap_stats.tsv
SV_LINKS := $(ANALYSIS_CIRCLIZE)/$(PAIR).sv_links.tsv
CNV_SEGMENTS := $(ANALYSIS_CIRCLIZE)/$(PAIR).cnv_segments.tsv
CIRCOS_PLOT := $(ANALYSIS_FIGURES)/$(PAIR).circos.pdf

# Phony targets
.PHONY: all help clean clean-work stage3 annotate tables burden tracks plot
.PHONY: tracks-obs tracks-overlap tracks-sv tracks-cnv

# Default target
all: stage3 annotate tables burden tracks plot

# Help
help:
	@echo "WGS Off-Target Burden Analysis (CBE) - Makefile"
	@echo ""
	@echo "Usage:"
	@echo "  make PAIR=<pair_name> <target>"
	@echo ""
	@echo "Targets:"
	@echo "  all             - Run full workflow (stage3 → annotate → tables → burden → tracks → plot)"
	@echo "  stage3          - Run Mutect2 + Manta + CNVKit pipeline"
	@echo "  annotate        - Annotate variants with VEP + ClinVar + COSMIC"
	@echo "  tables          - Generate variant tables from annotated VCF"
	@echo "  burden          - Compute burden summary"
	@echo "  tracks          - Generate all circlize input tracks"
	@echo "  tracks-obs      - Generate observed variants track"
	@echo "  tracks-overlap  - Compute overlap with predicted sites"
	@echo "  tracks-sv       - Generate SV links track (Manta)"
	@echo "  tracks-cnv      - Generate CNV segments track (CNVKit)"
	@echo "  plot            - Generate Kim-style circular plot"
	@echo "  clean           - Remove analysis outputs (keep pipeline results)"
	@echo "  clean-work      - Remove Nextflow work directory"
	@echo ""
	@echo "Current PAIR: $(PAIR)"

# ------------------------------------------------------------------------------
# Pipeline Stages
# ------------------------------------------------------------------------------

stage3:
	@echo "==> Running Stage 3: Mutect2 + Manta + CNVKit"
	nextflow run nf-core/sarek -r 3.7.1 -profile docker \
	  -c $(CONF_BASE) \
	  -params-file $(PARAMS_FULL) \
	  -resume

annotate:
	@echo "==> Running annotation: VEP + ClinVar + COSMIC"
	nextflow run nf-core/sarek -r 3.7.1 -profile docker \
	  -c $(CONF_BASE) \
	  -params-file $(PARAMS_ANNOTATE) \
	  -resume

# ------------------------------------------------------------------------------
# Post-Processing: Variant Tables
# ------------------------------------------------------------------------------

tables: $(VARIANT_TABLE)

$(VARIANT_TABLE): $(ANNOTATED_VCF)
	@echo "==> Extracting variant tables for $(PAIR)"
	@mkdir -p $(ANALYSIS_TABLES)
	@# Variant-level table
	( \
	  printf '%s\n' "CHROM	POS	REF	ALT	FILTER	QUAL	VARIANT_KEY	SAMPLES_AF	Consequence	IMPACT	SYMBOL	Gene	Feature_type	Feature	BIOTYPE	EXON	INTRON	HGVSc	HGVSp	ClinVar	ClinVar_CLNSIG	ClinVar_CLNREVSTAT	ClinVar_CLNDN	ClinVar_ALLELEID	COSMIC_GS	COSMIC_GS_GENE	COSMIC_GS_LEGACY_ID	COSMIC_GS_HGVSG	COSMIC_GS_HGVSC	COSMIC_GS_HGVSP	COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT	COSMIC_TS	COSMIC_TS_GENE	COSMIC_TS_LEGACY_ID	COSMIC_TS_HGVSG	COSMIC_TS_HGVSC	COSMIC_TS_HGVSP	COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT"; \
	  bcftools +split-vep "$(ANNOTATED_VCF)" -s worst -u \
	    -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%QUAL\t%CHROM:%POS:%REF:%ALT\t[%AF]\t%Consequence\t%IMPACT\t%SYMBOL\t%Gene\t%Feature_type\t%Feature\t%BIOTYPE\t%EXON\t%INTRON\t%HGVSc\t%HGVSp\t%ClinVar\t%ClinVar_CLNSIG\t%ClinVar_CLNREVSTAT\t%ClinVar_CLNDN\t%ClinVar_ALLELEID\t%COSMIC_GS\t%COSMIC_GS_GENE\t%COSMIC_GS_LEGACY_ID\t%COSMIC_GS_HGVSG\t%COSMIC_GS_HGVSC\t%COSMIC_GS_HGVSP\t%COSMIC_GS_GENOME_SCREEN_SAMPLE_COUNT\t%COSMIC_TS\t%COSMIC_TS_GENE\t%COSMIC_TS_LEGACY_ID\t%COSMIC_TS_HGVSG\t%COSMIC_TS_HGVSC\t%COSMIC_TS_HGVSP\t%COSMIC_TS_TARGETED_SCREEN_SAMPLE_COUNT\n' \
	) > $(ANALYSIS_TABLES)/$(PAIR).variant_level.tsv
	@# Split sample AF
	awk 'BEGIN{FS=OFS="\t"} \
	  NR==1 {print $$0,"CLONE_AF","WT_AF"; next} \
	  { \
	    n=split($$8,a,","); \
	    clone_af=(n>=1 ? a[1] : "."); \
	    wt_af=(n>=2 ? a[2] : "."); \
	    print $$0,clone_af,wt_af \
	  }' $(ANALYSIS_TABLES)/$(PAIR).variant_level.tsv > $@
	@echo "    Created: $@"

# ------------------------------------------------------------------------------
# Burden Summary
# ------------------------------------------------------------------------------

burden: $(BURDEN_SUMMARY)

$(BURDEN_SUMMARY): $(VARIANT_TABLE)
	@echo "==> Computing burden summary for $(PAIR)"
	python scripts/build_burden_summary.py \
	  --in-tsv $(VARIANT_TABLE) \
	  --pair $(PAIR) \
	  --callable-bases-tsv $(ANALYSIS_TABLES)/callable_bases.tsv \
	  --clone-af-col CLONE_AF \
	  --out-tsv $@
	@echo "    Created: $@"

# ------------------------------------------------------------------------------
# Circlize Tracks
# ------------------------------------------------------------------------------

tracks: tracks-obs tracks-overlap tracks-sv tracks-cnv

tracks-obs: $(OBS_VARIANTS_TSV) $(OBS_VARIANTS_BED)

$(OBS_VARIANTS_TSV): $(MUTECT_VCF)
	@echo "==> Generating observed variants track for $(PAIR)"
	@mkdir -p $(ANALYSIS_CIRCOS)
	@# TSV: observed variants
	( \
	  printf "chr\tpos\tref\talt\tvariant_key\tclass\tsubstitution\n"; \
	  bcftools view -f PASS "$(MUTECT_VCF)" \
	    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\n' \
	    | awk 'BEGIN{OFS="\t"}{ \
	        key=$$1 ":" $$2 ":" $$3 ":" $$4; \
	        cls=(length($$3)==1 && length($$4)==1 && $$4 !~ /,/) ? "SNV" : "INDEL"; \
	        subst=(cls=="SNV") ? $$3 ">" $$4 : "."; \
	        print $$1,$$2,$$3,$$4,key,cls,subst \
	      }' \
	) > $@
	@echo "    Created: $@"

$(OBS_VARIANTS_BED): $(OBS_VARIANTS_TSV)
	@echo "==> Converting observed variants to BED"
	awk 'BEGIN{FS=OFS="\t"} NR>1{ \
	  chr=$$1; pos=$$2+0; key=$$5; cls=$$6; subst=$$7; \
	  start=pos-1; end=pos; \
	  print chr,start,end,key,cls,subst \
	}' $< > $@
	@echo "    Created: $@"

tracks-overlap: $(OVERLAP_TSV) $(OVERLAP_STATS)

$(OVERLAP_TSV): $(OBS_VARIANTS_BED)
	@echo "==> Computing overlap with predicted off-target sites"
	@if [ ! -f $(ANALYSIS_CIRCOS)/predict_off.bed ]; then \
	  echo "ERROR: Predicted off-target sites not found: $(ANALYSIS_CIRCOS)/predict_off.bed"; \
	  echo "       Run Cas-OFFinder and merge outputs first."; \
	  exit 1; \
	fi
	bedtools intersect -wa -wb \
	  -a $< \
	  -b $(ANALYSIS_CIRCOS)/predict_off.bed \
	  > $@
	@echo "    Created: $@ ($(shell wc -l < $@) overlaps)"

$(OVERLAP_STATS): $(OVERLAP_TSV) $(OBS_VARIANTS_TSV)
	@echo "==> Computing overlap statistics"
	python scripts/compute_overlap_stats.py \
	  --observed $(OBS_VARIANTS_TSV) \
	  --overlap $(OVERLAP_TSV) \
	  --predicted $(ANALYSIS_CIRCOS)/predict_off.bed \
	  --pair $(PAIR) \
	  --out $@
	@echo "    Created: $@"

tracks-sv: $(SV_LINKS)

$(SV_LINKS): $(MANTA_VCF)
	@echo "==> Generating SV links track (Manta)"
	@mkdir -p $(ANALYSIS_CIRCLIZE)
	@if [ -z "$(MANTA_VCF)" ]; then \
	  echo "WARNING: Manta VCF not found for $(PAIR). Skipping SV track."; \
	  touch $@; \
	else \
	  python scripts/manta_bnd_to_links.py \
	    --vcf "$(MANTA_VCF)" \
	    --out $@ \
	    --pass-only; \
	  echo "    Created: $@"; \
	fi

tracks-cnv: $(CNV_SEGMENTS)

$(CNV_SEGMENTS): $(CNVKIT_CNS)
	@echo "==> Generating CNV segments track (CNVKit)"
	@mkdir -p $(ANALYSIS_CIRCLIZE)
	@if [ -z "$(CNVKIT_CNS)" ]; then \
	  echo "WARNING: CNVKit CNS not found for $(PAIR). Skipping CNV track."; \
	  touch $@; \
	else \
	  python scripts/cnvkit_to_segments.py \
	    --cns "$(CNVKIT_CNS)" \
	    --out $@ \
	    --call-threshold -0.5 \
	    --loss-only; \
	  echo "    Created: $@"; \
	fi

# ------------------------------------------------------------------------------
# Circos Plot
# ------------------------------------------------------------------------------

plot: $(CIRCOS_PLOT)

$(CIRCOS_PLOT): $(OBS_VARIANTS_TSV) $(OVERLAP_TSV) $(SV_LINKS) $(CNV_SEGMENTS)
	@echo "==> Generating Kim-style circular plot for $(PAIR)"
	@mkdir -p $(ANALYSIS_FIGURES)
	Rscript scripts/plot_kim_circlize.R \
	  --pair $(PAIR) \
	  --chrom-sizes $(RESOURCES)/GRCh38.chrom.sizes \
	  --predicted $(ANALYSIS_CIRCOS)/predict_off.bed \
	  --observed $(OVERLAP_TSV) \
	  --sv-links $(SV_LINKS) \
	  --cnv-segments $(CNV_SEGMENTS) \
	  --out $@
	@echo "    Created: $@"

# ------------------------------------------------------------------------------
# Cleanup
# ------------------------------------------------------------------------------

clean:
	@echo "==> Cleaning analysis outputs (keeping pipeline results)"
	rm -rf $(ANALYSIS_TABLES)/* $(ANALYSIS_CIRCOS)/* $(ANALYSIS_CIRCLIZE)/* $(ANALYSIS_FIGURES)/*
	@echo "    Cleaned: analysis/"

clean-work:
	@echo "==> Removing Nextflow work directory"
	rm -rf work/ .nextflow*
	@echo "    Cleaned: work/ and .nextflow*"

# ------------------------------------------------------------------------------
# Info
# ------------------------------------------------------------------------------

info:
	@echo "Current configuration:"
	@echo "  PAIR:           $(PAIR)"
	@echo "  MUTECT_VCF:     $(MUTECT_VCF)"
	@echo "  ANNOTATED_VCF:  $(ANNOTATED_VCF)"
	@echo "  MANTA_VCF:      $(MANTA_VCF)"
	@echo "  CNVKIT_CNS:     $(CNVKIT_CNS)"
	@echo ""
	@echo "Output files:"
	@echo "  Variant table:  $(VARIANT_TABLE)"
	@echo "  Burden summary: $(BURDEN_SUMMARY)"
	@echo "  Overlap stats:  $(OVERLAP_STATS)"
	@echo "  SV links:       $(SV_LINKS)"
	@echo "  CNV segments:   $(CNV_SEGMENTS)"
	@echo "  Circos plot:    $(CIRCOS_PLOT)"
