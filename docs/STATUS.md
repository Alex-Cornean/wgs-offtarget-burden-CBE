# Project Status Summary

**Last Updated:** 2026-03-06

---

## ✅ Completed Work

### Pipeline Validation
- [x] Stage 0: Test profile validation (`-profile test,docker`)
- [x] Stage 1-3: Local smoke tests with downsampled data
  - Mutect2 tumor/normal calling
  - Manta SV calling
  - CNVKit CNV calling

### Variant Annotation
- [x] VEP v115 annotation with custom databases
  - ClinVar (GRCh38, chr-prefixed)
  - COSMIC v103 (GenomeScreens + TargetedScreens, chr-prefixed)
- [x] Contig normalization (1→chr1, 2→chr2, etc.)
- [x] Annotation verification (CSQ fields confirmed)

### Post-Processing
- [x] Variant table extraction (bcftools +split-vep)
  - Transcript-level tables (one row per transcript)
  - Variant-level tables (one row per variant, worst consequence)
  - Sample AF splitting (CLONE_AF, WT_AF)
- [x] Callable bases computation (mosdepth, DP≥15)
  - Sample-level callable bases
  - Pair-level callable bases (min of clone/WT)
- [x] Burden summary script (`scripts/build_burden_summary.py`)
  - Raw counts (n_total, n_snv, n_indel, n_ct, n_ga)
  - VAF statistics (mean, median, p10, p90)
  - Normalized burden (per callable Gb)
- [x] Observed variants track generation
  - TSV format (chr, pos, ref, alt, variant_key, class, substitution)
  - BED format (0-based, half-open intervals)
- [x] Predicted off-target windows
  - Cas-OFFinder outputs converted to BED
  - Merged across guides
  - Optional slop expansion (±50bp)
- [x] Overlap analysis (observed vs. predicted)
  - bedtools intersect
  - Basic output file created

---

## 🚧 Remaining Tasks

### 1. Overlap Statistics (High Priority)
**Script:** Create `scripts/compute_overlap_stats.py`

**Inputs:**
- `analysis/circos/${PAIR}.obs_variants.in_predicted.tsv`
- `analysis/circos/${PAIR}.obs_variants.tsv` (total observed)

**Outputs:**
- `analysis/tables/${PAIR}.overlap_stats.tsv`

**Metrics to compute:**
```python
{
  "pair": PAIR,
  "n_total_observed": int,
  "n_overlap_predicted": int,
  "n_overlap_cbe_like": int,  # C>T or G>A
  "frac_overlap_all": float,
  "frac_overlap_cbe": float,
  "n_predicted_sites": int,
  "n_predicted_with_hit": int
}
```

**Command:**
```bash
python scripts/compute_overlap_stats.py \
  --observed "analysis/circos/${PAIR}.obs_variants.tsv" \
  --overlap "analysis/circos/${PAIR}.obs_variants.in_predicted.tsv" \
  --predicted "analysis/circos/predict_off.bed" \
  --pair ${PAIR} \
  --out "analysis/tables/${PAIR}.overlap_stats.tsv"
```

---

### 2. SV Links Track (Manta)
**Script:** Already exists at `scripts/manta_bnd_to_links.py` (verify exists)

**Input:** Manta somatic SV VCF
```bash
MANTA_VCF=$(find results_full/variant_calling/manta/${PAIR}/ -name "*.somatic_sv.vcf.gz")
```

**Output:** `analysis/circlize_inputs/${PAIR}.sv_links.tsv`

**Schema:**
```
chr1    pos1    chr2    pos2    sv_type
```

**Command:**
```bash
python scripts/manta_bnd_to_links.py \
  --vcf "$MANTA_VCF" \
  --out "analysis/circlize_inputs/${PAIR}.sv_links.tsv" \
  --pass-only
```

---

### 3. CNV Segments Track (CNVKit)
**Script:** Create `scripts/cnvkit_to_segments.py`

**Input:** CNVKit call file
```bash
CNS=$(find results_full/variant_calling/cnvkit/${PAIR}/ -name "*.call.cns")
```

**Output:** `analysis/circlize_inputs/${PAIR}.cnv_segments.tsv`

**Schema:**
```
chr    start    end    call    log2
```

**Filters:**
- Loss only: `log2 < -0.5` (or `call == "loss"`)
- Both loss/gain: include all non-neutral

**Command:**
```bash
python scripts/cnvkit_to_segments.py \
  --cns "$CNS" \
  --out "analysis/circlize_inputs/${PAIR}.cnv_segments.tsv" \
  --call-threshold -0.5 \
  --loss-only
```

---

### 4. Kim-Style Circular Plot (R/circlize)
**Script:** Create `scripts/plot_kim_circlize.R`

**Required R packages:**
```r
install.packages(c("circlize", "RColorBrewer", "ComplexHeatmap"))
```

**Inputs:**
- `resources/GRCh38.chrom.sizes`
- `analysis/circos/predict_off.bed` (predicted off-target windows)
- `analysis/circos/${PAIR}.obs_variants.in_predicted.tsv` (observed at predicted)
- `analysis/circlize_inputs/${PAIR}.sv_links.tsv` (SV links)
- `analysis/circlize_inputs/${PAIR}.cnv_segments.tsv` (CNV segments)

**Output:** `analysis/figures/${PAIR}.circos.pdf`

**Layers (Kim et al. 2025 style):**
1. Ideogram (chromosomes)
2. Predicted off-target windows (outer track, gray rectangles)
3. Observed edits at predicted sites (points, color by C>T vs. other)
4. CNV segments (inner track, loss = blue)
5. SV links (inner connections)

**Command:**
```bash
Rscript scripts/plot_kim_circlize.R \
  --pair ${PAIR} \
  --chrom-sizes resources/GRCh38.chrom.sizes \
  --predicted analysis/circos/predict_off.bed \
  --observed analysis/circos/${PAIR}.obs_variants.in_predicted.tsv \
  --sv-links analysis/circlize_inputs/${PAIR}.sv_links.tsv \
  --cnv-segments analysis/circlize_inputs/${PAIR}.cnv_segments.tsv \
  --out analysis/figures/${PAIR}.circos.pdf
```

---

### 5. Makefile Automation
**File:** Create `Makefile` at repo root

**Targets:**
```makefile
# Define pair (override with `make PAIR=xxx target`)
PAIR ?= 240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt

# Main targets
.PHONY: all stage3 annotate tracks plot burden clean

all: stage3 annotate tracks plot burden

# Run full pipeline (Mutect2 + Manta + CNVKit)
stage3:
	nextflow run nf-core/sarek -r 3.7.1 -profile docker \
	  -c conf/base.config \
	  -params-file params/sarek_full.yml \
	  -resume

# Annotate with VEP + ClinVar + COSMIC
annotate:
	nextflow run nf-core/sarek -r 3.7.1 -profile docker \
	  -c conf/base.config \
	  -params-file params/sarek_annotate_vep_custom.yml \
	  -resume

# Generate all circlize input tracks
tracks: tracks-obs tracks-sv tracks-cnv tracks-overlap

tracks-obs:
	bash scripts/generate_obs_track.sh $(PAIR)

tracks-sv:
	python scripts/manta_bnd_to_links.py \
	  --vcf results_full/variant_calling/manta/$(PAIR)/*.somatic_sv.vcf.gz \
	  --out analysis/circlize_inputs/$(PAIR).sv_links.tsv \
	  --pass-only

tracks-cnv:
	python scripts/cnvkit_to_segments.py \
	  --cns results_full/variant_calling/cnvkit/$(PAIR)/*.call.cns \
	  --out analysis/circlize_inputs/$(PAIR).cnv_segments.tsv \
	  --call-threshold -0.5 \
	  --loss-only

tracks-overlap:
	python scripts/compute_overlap_stats.py \
	  --observed analysis/circos/$(PAIR).obs_variants.tsv \
	  --overlap analysis/circos/$(PAIR).obs_variants.in_predicted.tsv \
	  --predicted analysis/circos/predict_off.bed \
	  --pair $(PAIR) \
	  --out analysis/tables/$(PAIR).overlap_stats.tsv

# Generate Kim-style circular plot
plot:
	Rscript scripts/plot_kim_circlize.R \
	  --pair $(PAIR) \
	  --chrom-sizes resources/GRCh38.chrom.sizes \
	  --predicted analysis/circos/predict_off.bed \
	  --observed analysis/circos/$(PAIR).obs_variants.in_predicted.tsv \
	  --sv-links analysis/circlize_inputs/$(PAIR).sv_links.tsv \
	  --cnv-segments analysis/circlize_inputs/$(PAIR).cnv_segments.tsv \
	  --out analysis/figures/$(PAIR).circos.pdf

# Compute burden summary
burden:
	python scripts/build_burden_summary.py \
	  --in-tsv analysis/tables/$(PAIR).variant_level.with_af.tsv \
	  --pair $(PAIR) \
	  --callable-bases-tsv analysis/tables/callable_bases.tsv \
	  --clone-af-col CLONE_AF \
	  --out-tsv analysis/tables/$(PAIR).burden_summary.tsv

# Clean intermediate files
clean:
	rm -rf work/ .nextflow*
```

**Usage:**
```bash
# Run full pipeline for specific pair
make PAIR=240702-hiPSC-O2ko-O8_vs_240702-hiPSC-wt all

# Or step-by-step
make stage3
make annotate
make tracks
make plot
make burden
```

---

### 6. Helix Cluster Deployment
**Priority:** After local validation complete

**Steps:**
1. Transfer resources to cluster storage
   - GATK resources (gnomAD, PoN)
   - ClinVar/COSMIC databases (chr-prefixed)
   - Reference genome FASTA + index
   - Cas-OFFinder predictions

2. Set environment variables
   ```bash
   export APPTAINER_CACHEDIR="/work/<project>/apptainer_cache"
   export NXF_HOME="/work/<project>/nextflow_home"
   export NXF_WORK="/scratch/<project>/work"
   ```

3. Create Helix-specific config (`conf/helix.config`)
   - See [FULL_PROTOCOL.md](protocols/FULL_PROTOCOL.md#cluster-deployment-helix) for details

4. Run pilot (one pair, stub run first)
   ```bash
   nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
     -c conf/helix.config \
     -params-file params/sarek_pilot.yml \
     -stub-run
   ```

5. Scale to full cohort after validation

---

## Known Issues & Solutions

### Issue 1: Empty Overlap Files (Subsampled Data)
**Status:** Expected behavior
**Cause:** Heavy downsampling (1/100 depth) + small predicted set
**Solution:** Run full-depth analysis on cluster

### Issue 2: VEP Path Resolution
**Status:** ✅ Solved
**Solution:** Use absolute paths in `vep_custom_args` OR mount `${projectDir}` in Docker

### Issue 3: Sample Naming (P1_ prefix)
**Status:** ✅ Solved
**Solution:** Strip prefix when looking up in callable bases table

### Issue 4: COSMIC Contig Naming
**Status:** ✅ Solved
**Solution:** Renamed contigs (1→chr1) using `bcftools annotate --rename-chrs`

### Issue 5: macOS awk `sub` variable
**Status:** ✅ Solved
**Solution:** Renamed variable to `subst` (avoid built-in function name)

---

## Next Steps (Priority Order)

1. **Compute overlap statistics** (1 hour)
   - Create `scripts/compute_overlap_stats.py`
   - Run on existing overlap file

2. **Extract SV links** (2 hours)
   - Verify `scripts/manta_bnd_to_links.py` exists
   - Run on Manta VCF

3. **Extract CNV segments** (2 hours)
   - Create `scripts/cnvkit_to_segments.py`
   - Run on CNVKit CMS files

4. **Create circlize plot** (4-6 hours)
   - Write `scripts/plot_kim_circlize.R`
   - Test on one pair locally

5. **Create Makefile** (2 hours)
   - Automate full workflow
   - Test on smoke data

6. **Deploy to Helix** (1-2 days)
   - Transfer resources
   - Configure for SLURM + Apptainer
   - Run pilot pair
   - Scale to full cohort

---

## Timeline Estimate

- **Remaining local work:** 2-3 days (overlap stats, SV/CNV tracks, plotting, Makefile)
- **Cluster deployment:** 1-2 days (setup, pilot, validation)
- **Full cohort run:** 2-5 days (depending on queue and data size)

**Total:** ~1-2 weeks to completion

---

## Documentation Files

1. **[README.md](../README.md)** — GitHub landing page (short, clean overview)
2. **[FULL_PROTOCOL.md](protocols/FULL_PROTOCOL.md)** — Complete reproducibility guide
3. **[STATUS.md](STATUS.md)** — This file (current status, remaining tasks)

---

**Last Updated:** 2026-03-06
