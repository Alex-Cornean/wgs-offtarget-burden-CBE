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

# Depth threshold for callable bases (dp1 for smoke, dp15 for full-depth)
DP_THRESHOLD ?= dp1

# Directories
RESULTS_BASE ?= results_smoke_kim
RESULTS_ANNOTATED ?= results_smoke_annotated
ANALYSIS_TABLES := analysis/tables
ANALYSIS_CIRCOS := analysis/circos
ANALYSIS_CIRCLIZE := analysis/circlize_inputs
ANALYSIS_FIGURES := analysis/figures
RESOURCES := resources

# Pipeline configs
CONF_BASE := conf/base.config
PARAMS_FULL := params/sarek_smoke_kim_circos.yml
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
QC_SUMMARY := $(ANALYSIS_TABLES)/$(PAIR).qc_summary.tsv
QC_CODING := $(ANALYSIS_TABLES)/$(PAIR).coding_variants.tsv
ON_TARGET_BED := $(ANALYSIS_CIRCOS)/on_target.bed
PREDICTED_3MM := $(ANALYSIS_CIRCOS)/predict_off_3mm.bed
PREDICTED_3MM_UNMERGED := $(ANALYSIS_CIRCOS)/predict_off_3mm_unmerged.bed
PREDICTED_3MM_TRIPLE := $(ANALYSIS_CIRCOS)/predict_off_3mm_triple.bed
PREDICTED_3MM_TRIPLE_UNMERGED := $(ANALYSIS_CIRCOS)/predict_off_3mm_triple_unmerged.bed
CLASSIFIED_TSV := $(ANALYSIS_CIRCOS)/$(PAIR).classified_variants.tsv

# Cas-OFFinder raw files (g1=OCaR2, g2=TPC1, g3=TPC2)
CASOFFINDER_G1 := $(RESOURCES)/casoffinder/OCaR2-W76X_casoffinder_3mm_1DNA_1RNA.txt
CASOFFINDER_G2 := $(RESOURCES)/casoffinder/TPC1-e3-SD_casoffinder_3mm_1DNA_1RNA.txt
CASOFFINDER_G3 := $(RESOURCES)/casoffinder/TPC2-e5-SA_casoffinder_3mm_1DNA_1RNA.txt

# Editing window (evoBE4max: C3-10)
EDITING_WINDOW ?= 3,10

# Phony targets
.PHONY: all help clean clean-work stage3 annotate tables burden tracks plot qc classify zenodo-vcf
.PHONY: tracks-obs tracks-overlap tracks-sv tracks-cnv tracks-predicted tracks-predicted-triple

# Default target
all: stage3 annotate tables burden tracks-predicted tracks classify plot qc

# Help
help:
	@echo "WGS Off-Target Burden Analysis (CBE) - Makefile"
	@echo ""
	@echo "Usage:"
	@echo "  make PAIR=<pair_name> <target>"
	@echo ""
	@echo "Targets:"
	@echo "  all             - Run full workflow (stage3 → annotate → tables → burden → tracks → plot → qc)"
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
	@echo "  qc              - Generate QC summary + coding variants table"
	@echo "  zenodo-vcf      - Prepare Kim-filtered, normal-stripped VCFs for Zenodo"
	@echo "  tracks-predicted-triple - Predicted sites for g1+g2+g3 (triple KO pair)"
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
	  --callable-bases-tsv $(ANALYSIS_TABLES)/callable_bases_$(DP_THRESHOLD).tsv \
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
	@echo "    Kim et al. filters: biallelic, DP>=15, alt reads>=5, no germline"
	@mkdir -p $(ANALYSIS_CIRCOS)
	@# TSV: high-confidence somatic variants (Kim et al. 2025 criteria)
	@# Filters: PASS, biallelic, tumor DP>=15, tumor alt reads>=5, normal alt reads==0
	( \
	  printf "chr\tpos\tref\talt\tvariant_key\tclass\tsubstitution\n"; \
	  bcftools view -f PASS "$(MUTECT_VCF)" \
	    | bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t[%DP\t%AD\t]\n' \
	    | awk -F'\t' 'BEGIN{OFS="\t"}{ \
	        chr=$$1; pos=$$2; ref=$$3; alt=$$4; \
	        tDP=$$5; split($$6,tAD,","); nDP=$$7; split($$8,nAD,","); \
	        if (index(alt,",")>0) next; \
	        if (tDP+0 < 15) next; \
	        if (tAD[2]+0 < 5) next; \
	        if (nAD[2]+0 > 0) next; \
	        key=chr ":" pos ":" ref ":" alt; \
	        cls=(length(ref)==1 && length(alt)==1) ? "SNV" : "INDEL"; \
	        subst=(cls=="SNV") ? ref ">" alt : "."; \
	        print chr,pos,ref,alt,key,cls,subst \
	      }' \
	) > $@
	@echo "    Created: $@ ($$(tail -n +2 $@ | wc -l | tr -d ' ') variants)"

$(OBS_VARIANTS_BED): $(OBS_VARIANTS_TSV)
	@echo "==> Converting observed variants to BED"
	awk 'BEGIN{FS=OFS="\t"} NR>1{ \
	  chr=$$1; pos=$$2+0; key=$$5; cls=$$6; subst=$$7; \
	  start=pos-1; end=pos; \
	  print chr,start,end,key,cls,subst \
	}' $< > $@
	@echo "    Created: $@"

tracks-overlap: $(OVERLAP_TSV) $(OVERLAP_STATS)

$(OVERLAP_TSV): $(OBS_VARIANTS_BED) $(PREDICTED_3MM)
	@echo "==> Computing overlap with predicted off-target sites (<=3MM, no RNA bulge)"
	bedtools intersect -wa -wb \
	  -a $< \
	  -b $(PREDICTED_3MM) \
	  > $@
	@echo "    Created: $@ ($$(wc -l < $@ | tr -d ' ') overlaps)"

$(OVERLAP_STATS): $(OVERLAP_TSV) $(OBS_VARIANTS_TSV)
	@echo "==> Computing overlap statistics"
	python scripts/compute_overlap_stats.py \
	  --observed $(OBS_VARIANTS_TSV) \
	  --overlap $(OVERLAP_TSV) \
	  --predicted $(PREDICTED_3MM) \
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
	  python scripts/circos/manta_to_links.py \
	    --vcf "$(MANTA_VCF)" \
	    --outfile $@ \
	    --pass_only; \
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
# Predicted Off-Target Sites (Cas-OFFinder, <=3MM, no RNA bulge)
# ------------------------------------------------------------------------------

tracks-predicted: $(PREDICTED_3MM)

$(PREDICTED_3MM): $(CASOFFINDER_G1) $(CASOFFINDER_G3)
	@echo "==> Generating predicted off-target sites (<=3MM, no RNA bulge)"
	@mkdir -p $(ANALYSIS_CIRCOS) analysis/casoffinder_bed
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G1) --out analysis/casoffinder_bed/g1.3mm.bed \
	  --label g1 --max-mismatches 3 --bulge-types X,DNA --canonical-only
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G3) --out analysis/casoffinder_bed/g3.3mm.bed \
	  --label g3 --max-mismatches 3 --bulge-types X,DNA --canonical-only
	cat analysis/casoffinder_bed/g1.3mm.bed analysis/casoffinder_bed/g3.3mm.bed \
	  | bedtools sort > $(PREDICTED_3MM_UNMERGED)
	cat analysis/casoffinder_bed/g1.3mm.bed analysis/casoffinder_bed/g3.3mm.bed \
	  | bedtools sort | bedtools merge -c 4 -o distinct > $@
	@echo "    Created: $@ ($$(wc -l < $@ | tr -d ' ') merged windows from $$(wc -l < $(PREDICTED_3MM_UNMERGED) | tr -d ' ') sites)"

# Predicted Off-Target Sites — g1 + g2 + g3 (triple KO pair only)
# Usage: make PAIR=<tripleKO_pair> tracks-predicted-triple tracks classify plot qc \
#             PREDICTED_3MM=$(PREDICTED_3MM_TRIPLE) PREDICTED_3MM_UNMERGED=$(PREDICTED_3MM_TRIPLE_UNMERGED)

tracks-predicted-triple: $(PREDICTED_3MM_TRIPLE)

$(PREDICTED_3MM_TRIPLE): $(CASOFFINDER_G1) $(CASOFFINDER_G2) $(CASOFFINDER_G3)
	@echo "==> Generating predicted off-target sites — g1+g2+g3 (<=3MM, no RNA bulge)"
	@mkdir -p $(ANALYSIS_CIRCOS) analysis/casoffinder_bed
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G1) --out analysis/casoffinder_bed/g1.3mm.bed \
	  --label g1 --max-mismatches 3 --bulge-types X,DNA --canonical-only
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G2) --out analysis/casoffinder_bed/g2.3mm.bed \
	  --label g2 --max-mismatches 3 --bulge-types X,DNA --canonical-only
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G3) --out analysis/casoffinder_bed/g3.3mm.bed \
	  --label g3 --max-mismatches 3 --bulge-types X,DNA --canonical-only
	cat analysis/casoffinder_bed/g1.3mm.bed \
	    analysis/casoffinder_bed/g2.3mm.bed \
	    analysis/casoffinder_bed/g3.3mm.bed \
	  | bedtools sort > $(PREDICTED_3MM_TRIPLE_UNMERGED)
	cat analysis/casoffinder_bed/g1.3mm.bed \
	    analysis/casoffinder_bed/g2.3mm.bed \
	    analysis/casoffinder_bed/g3.3mm.bed \
	  | bedtools sort | bedtools merge -c 4 -o distinct > $@
	@echo "    Created: $@ ($$(wc -l < $@ | tr -d ' ') merged windows from $$(wc -l < $(PREDICTED_3MM_TRIPLE_UNMERGED) | tr -d ' ') sites)"

# ------------------------------------------------------------------------------
# Variant Classification (Tiered CBE Attribution)
# ------------------------------------------------------------------------------

classify: $(CLASSIFIED_TSV)

$(CLASSIFIED_TSV): $(OBS_VARIANTS_TSV) $(PREDICTED_3MM_UNMERGED)
	@echo "==> Classifying variants into CBE off-target tiers for $(PAIR)"
	@echo "    Editing window: C$(EDITING_WINDOW)"
	python scripts/classify_variants.py \
	  --obs-variants $(OBS_VARIANTS_TSV) \
	  --predicted-unmerged $(PREDICTED_3MM_UNMERGED) \
	  --editing-window $(EDITING_WINDOW) \
	  --pair $(PAIR) \
	  --out $@
	@echo "    Created: $@"

# ------------------------------------------------------------------------------
# Circos Plot
# ------------------------------------------------------------------------------

plot: $(CIRCOS_PLOT)

$(CIRCOS_PLOT): $(CLASSIFIED_TSV) $(SV_LINKS) $(CNV_SEGMENTS)
	@echo "==> Generating Kim-style circular plot for $(PAIR)"
	@mkdir -p $(ANALYSIS_FIGURES)
	Rscript scripts/plot_kim_circlize.R \
	  --pair $(PAIR) \
	  --chrom-sizes $(RESOURCES)/GRCh38.chrom.sizes \
	  --predicted $(PREDICTED_3MM) \
	  --observed $(CLASSIFIED_TSV) \
	  --sv-links $(SV_LINKS) \
	  --cnv-segments $(CNV_SEGMENTS) \
	  --on-targets $(ON_TARGET_BED) \
	  --out $@
	@echo "    Created: $@"

# ------------------------------------------------------------------------------
# QC Report
# ------------------------------------------------------------------------------

qc: $(QC_SUMMARY) $(QC_CODING)

$(QC_SUMMARY) $(QC_CODING): $(VARIANT_TABLE) $(OBS_VARIANTS_TSV) $(OVERLAP_TSV) $(CLASSIFIED_TSV)
	@echo "==> Generating QC report for $(PAIR)"
	@mkdir -p $(ANALYSIS_TABLES)
	python scripts/build_qc_report.py \
	  --pair $(PAIR) \
	  --variant-table $(VARIANT_TABLE) \
	  --obs-variants $(OBS_VARIANTS_TSV) \
	  --overlap-tsv $(OVERLAP_TSV) \
	  --predicted-bed $(PREDICTED_3MM) \
	  --on-target-bed $(ON_TARGET_BED) \
	  --classified-tsv $(CLASSIFIED_TSV) \
	  --out-summary $(QC_SUMMARY) \
	  --out-coding $(QC_CODING)
	@echo "    Created: $(QC_SUMMARY)"
	@echo "    Created: $(QC_CODING)"

# ------------------------------------------------------------------------------
# Cleanup
# ------------------------------------------------------------------------------

# ------------------------------------------------------------------------------
# Zenodo VCF Deposit
# ------------------------------------------------------------------------------

zenodo-vcf:
	@echo "==> Preparing Kim-filtered VCFs for Zenodo deposition"
	@echo "    Applying Kim et al. 2025 filters + stripping normal sample column"
	bash scripts/prepare_zenodo_vcf.sh $(RESULTS_ANNOTATED)
	@echo "    Upload analysis/zenodo/*.vcf.gz + README_zenodo.md to Zenodo"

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
# Sensitivity Analyses (separate from main pipeline)
# ------------------------------------------------------------------------------

SENSITIVITY_DIR := analysis/sensitivity
REFERENCE_FASTA := /Users/alexcornean/Documents/02_Projects/14_WGS/Homo_sapiens.GRCh38.dna.primary_assembly.fa

# 4MM Cas-OFFinder files (user must provide these — run offline Cas-OFFinder on Helix)
CASOFFINDER_G1_4MM := $(RESOURCES)/casoffinder/OCaR2-W76X_casoffinder_4mm_1DNA_1RNA.txt
CASOFFINDER_G2_4MM := $(RESOURCES)/casoffinder/TPC1-e3-SD_casoffinder_4mm_1DNA_1RNA.txt
CASOFFINDER_G3_4MM := $(RESOURCES)/casoffinder/TPC2-e5-SA_casoffinder_4mm_1DNA_1RNA.txt

.PHONY: sensitivity-4mm homology-check safety-table sensitivity-all

sensitivity-all: homology-check safety-table

sensitivity-4mm:
	@echo "==> Running 4MM sensitivity analysis"
	@mkdir -p $(SENSITIVITY_DIR)/casoffinder_bed
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G1_4MM) --out $(SENSITIVITY_DIR)/casoffinder_bed/g1.4mm.bed \
	  --label g1 --max-mismatches 4 --bulge-types X,DNA --canonical-only
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G2_4MM) --out $(SENSITIVITY_DIR)/casoffinder_bed/g2.4mm.bed \
	  --label g2 --max-mismatches 4 --bulge-types X,DNA --canonical-only
	python scripts/casoffinder_to_bed.py \
	  --in $(CASOFFINDER_G3_4MM) --out $(SENSITIVITY_DIR)/casoffinder_bed/g3.4mm.bed \
	  --label g3 --max-mismatches 4 --bulge-types X,DNA --canonical-only
	cat $(SENSITIVITY_DIR)/casoffinder_bed/g1.4mm.bed $(SENSITIVITY_DIR)/casoffinder_bed/g3.4mm.bed \
	  | bedtools sort > $(SENSITIVITY_DIR)/predict_off_4mm_unmerged.bed
	cat $(SENSITIVITY_DIR)/casoffinder_bed/g1.4mm.bed $(SENSITIVITY_DIR)/casoffinder_bed/g3.4mm.bed \
	  | bedtools sort | bedtools merge -c 4 -o distinct > $(SENSITIVITY_DIR)/predict_off_4mm.bed
	python scripts/classify_variants.py \
	  --obs-variants $(ANALYSIS_CIRCOS)/O2-sKO_1.obs_variants.tsv \
	  --predicted-unmerged $(SENSITIVITY_DIR)/predict_off_4mm_unmerged.bed \
	  --editing-window $(EDITING_WINDOW) --pair O2-sKO_1 \
	  --out $(SENSITIVITY_DIR)/O2-sKO_1.classified_4mm.tsv
	python scripts/classify_variants.py \
	  --obs-variants $(ANALYSIS_CIRCOS)/O2T2-dKO.obs_variants.tsv \
	  --predicted-unmerged $(SENSITIVITY_DIR)/predict_off_4mm_unmerged.bed \
	  --editing-window $(EDITING_WINDOW) --pair O2T2-dKO \
	  --out $(SENSITIVITY_DIR)/O2T2-dKO.classified_4mm.tsv
	python scripts/compare_sensitivity.py \
	  --classified-3mm $(ANALYSIS_CIRCOS)/O2-sKO_1.classified_variants.tsv \
	                   $(ANALYSIS_CIRCOS)/O2T2-dKO.classified_variants.tsv \
	  --classified-4mm $(SENSITIVITY_DIR)/O2-sKO_1.classified_4mm.tsv \
	                   $(SENSITIVITY_DIR)/O2T2-dKO.classified_4mm.tsv \
	  --predicted-3mm $(ANALYSIS_CIRCOS)/predict_off_3mm_unmerged.bed \
	  --predicted-4mm $(SENSITIVITY_DIR)/predict_off_4mm_unmerged.bed \
	  --out $(SENSITIVITY_DIR)/sensitivity_comparison.tsv
	@echo "    4MM sensitivity analysis complete"

homology-check:
	@echo "==> Running orthogonal guide homology check on HIGH-impact variants"
	@mkdir -p $(SENSITIVITY_DIR)
	python scripts/check_guide_homology.py \
	  --coding-variants $(ANALYSIS_TABLES)/O2-sKO_1.coding_variants.tsv \
	                    $(ANALYSIS_TABLES)/O2T2-dKO.coding_variants.tsv \
	  --guides g1:CATAGTCCCAGGCCACCTTC g3:AACCCTGCAAGATAGACGGG \
	  --reference $(REFERENCE_FASTA) \
	  --out $(SENSITIVITY_DIR)/guide_homology_check.tsv
	@echo "    Homology check complete"

safety-table: homology-check
	@echo "==> Building consolidated safety variant table"
	python scripts/build_safety_table.py \
	  --coding-variants $(ANALYSIS_TABLES)/O2-sKO_1.coding_variants.tsv \
	                    $(ANALYSIS_TABLES)/O2T2-dKO.coding_variants.tsv \
	  --depth-tables $(ANALYSIS_TABLES)/O2-sKO_1.classified_with_depth.tsv \
	                 $(ANALYSIS_TABLES)/O2T2-dKO.classified_with_depth.tsv \
	  --homology $(SENSITIVITY_DIR)/guide_homology_check.tsv \
	  --out $(SENSITIVITY_DIR)/safety_variants.tsv
	@echo "    Safety table complete"

plot-homology:
	@echo "==> Generating guide homology visualization"
	Rscript scripts/plot_guide_homology.R \
	  --homology $(SENSITIVITY_DIR)/guide_homology_check.tsv \
	  --outdir $(ANALYSIS_FIGURES)
	@echo "    Guide homology plot complete"

plot-spectrum-r:
	@echo "==> Generating mutation spectrum (R version)"
	Rscript scripts/plot_mutation_spectrum.R \
	  --classified $(ANALYSIS_CIRCOS)/O2-sKO_1.classified_variants.tsv \
	               $(ANALYSIS_CIRCOS)/O2T2-dKO.classified_variants.tsv \
	  --trinuc-summary $(ANALYSIS_TABLES)/O2-sKO_1.trinuc_context_summary.tsv \
	                   $(ANALYSIS_TABLES)/O2T2-dKO.trinuc_context_summary.tsv \
	  --labels "O2-sKO_1" "O2T2-dKO" \
	  --outdir $(ANALYSIS_FIGURES)
	@echo "    Mutation spectrum (R) complete"

plot-panels:
	@echo "==> Generating manuscript panels"
	Rscript scripts/plot_manuscript_panels.R \
	  --depth-o2 $(ANALYSIS_TABLES)/O2-sKO_1.classified_with_depth.tsv \
	  --depth-o2t2 $(ANALYSIS_TABLES)/O2T2-dKO.classified_with_depth.tsv \
	  --odds-ratio $(ANALYSIS_TABLES)/odds_ratio_summary.tsv \
	  --outdir $(ANALYSIS_FIGURES)
	@echo "    Manuscript panels complete"

figures: plot-panels plot-homology plot-spectrum-r
	@echo "==> All figures generated"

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
	@echo "  QC summary:     $(QC_SUMMARY)"
	@echo "  Coding variants:$(QC_CODING)"
