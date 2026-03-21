#!/bin/bash
#SBATCH --partition=cpu-single
#SBATCH --time=120:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --job-name=sarek_wgs
#SBATCH --output=logs/sarek_%j.out
#SBATCH --error=logs/sarek_%j.err
#
# SLURM submission script for nf-core/sarek on Helix.
#
# This runs the Nextflow head process (lightweight).
# Individual pipeline tasks are submitted as separate SLURM jobs by Nextflow.
#
# Usage:
#   sbatch submit_sarek.sh                              # default: params/sarek_helix.yml
#   sbatch submit_sarek.sh params/sarek_helix.yml       # variant calling
#   sbatch submit_sarek.sh params/sarek_helix_annotate.yml  # annotation only

set -euo pipefail

# Load required modules
module load devel/java_jdk/1.18
module load system/singularity/3.11.3

# Resolve workspace path
export WS_CBE="$(ws_find wgs_cbe)"
if [ -z "$WS_CBE" ]; then
  echo "ERROR: workspace 'wgs_cbe' not found. Create it with: ws_allocate wgs_cbe 30"
  exit 1
fi

# Set Nextflow / Singularity directories inside workspace
export SINGULARITY_CACHEDIR="${WS_CBE}/singularity_cache"
export NXF_WORK="${WS_CBE}/nxf_work"
export NXF_HOME="${HOME}/.nextflow"

mkdir -p "$SINGULARITY_CACHEDIR" "$NXF_WORK" logs

PARAMS_FILE="${1:-params/sarek_helix.yml}"

echo "================================================="
echo "  nf-core/sarek v3.7.1 on Helix"
echo "  Started:   $(date)"
echo "  Params:    ${PARAMS_FILE}"
echo "  Workspace: ${WS_CBE}"
echo "  WorkDir:   ${NXF_WORK}"
echo "  SIF cache: ${SINGULARITY_CACHEDIR}"
echo "================================================="

nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/helix.config \
  -params-file "${PARAMS_FILE}" \
  -with-trace -with-report -with-timeline \
  -resume

echo "================================================="
echo "  Pipeline completed: $(date)"
echo "================================================="
