# Helix Cluster Deployment Guide

**IMPORTANT:** This file contains cluster-specific paths and configurations.
**DO NOT commit this file to version control** (it's in .gitignore).

---

## Helix Cluster Overview

**Documentation:**
- Login: https://wiki.bwhpc.de/e/Helix/Login
- Hardware: https://wiki.bwhpc.de/e/Helix/Hardware
- Software: https://wiki.bwhpc.de/e/Helix/Software
- Slurm: https://wiki.bwhpc.de/e/Helix/Slurm

**Key Constraints:**
- **Login nodes:** DO NOT run compute-intensive tasks. Use for job submission, light compilation only
- **Compute partitions:**
  - `devel`: 1 task, 10 min max, 2GB mem/CPU
  - `cpu-single`: 1 task, 30 min default, 120h max
  - `cpu-multi`: 2 nodes default, 48h max (exclusive)
- **Containers:** Use Apptainer/Singularity (not Docker)

---

## Environment Setup

### 1. Set Environment Variables

Add to `~/.bashrc` or `~/.bash_profile`:

```bash
# Nextflow/Apptainer cache directories (UPDATE PATHS)
export APPTAINER_CACHEDIR="/work/<YOUR_PROJECT>/apptainer_cache"
export NXF_HOME="/work/<YOUR_PROJECT>/nextflow_home"
export NXF_WORK="/scratch/<YOUR_PROJECT>/work"

# Add to PATH if needed
export PATH=$PATH:$NXF_HOME/bin
```

### 2. Create Directories

```bash
mkdir -p $APPTAINER_CACHEDIR
mkdir -p $NXF_HOME
mkdir -p $NXF_WORK
mkdir -p /work/<YOUR_PROJECT>/wgs-offtarget-burden-CBE
```

---

## Data Transfer

### 1. Transfer Resources

```bash
# From local machine to Helix
rsync -avz --progress resources/ \
  <username>@helix.bwservices.uni-heidelberg.de:/work/<YOUR_PROJECT>/wgs-offtarget-burden-CBE/resources/

# Or use scp
scp -r resources/ <username>@helix:~/wgs-offtarget-burden-CBE/
```

### 2. Transfer FASTQs

```bash
# Transfer input data
rsync -avz --progress data/ \
  <username>@helix:/scratch/<YOUR_PROJECT>/data/
```

---

## Nextflow Configuration

### conf/helix.config

The cluster Nextflow config is already created at `conf/helix.config` (gitignored).
It configures SLURM executor, Singularity/Apptainer, and process-specific resource allocations.

To review or edit:
```bash
cat conf/helix.config
```

---

## Running the Pipeline

### 1. Interactive Session (for testing)

```bash
# Request interactive node
srun --partition=cpu-single --time=2:00:00 --cpus-per-task=4 --mem=16G --pty bash

# Activate environment
source ~/.bashrc

# Run test
nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/helix.config \
  -params-file params/sarek_pilot.yml \
  -stub-run
```

### 2. Submit Batch Job

The SLURM submission script is already created at `submit_sarek.sh` (executable).
It accepts a params file as argument.

```bash
# Variant calling (full-depth)
mkdir -p logs
sbatch submit_sarek.sh params/sarek_helix.yml

# Annotation (after variant calling completes)
sbatch submit_sarek.sh params/sarek_helix_annotate.yml
```

### 3. Parameter Files

| File | Purpose |
|------|---------|
| `params/sarek_helix.yml` | Full-depth variant calling (Mutect2 + Manta + CNVKit) |
| `params/sarek_helix_annotate.yml` | VEP annotation with ClinVar + COSMIC |
| `samplesheets/helix_full.csv` | Input samplesheet with cluster FASTQ paths |

**Before running:** Replace all `<YOUR_PROJECT>` placeholders in these files with your actual Helix project path.

---

## Monitoring Jobs

```bash
# List your jobs
squeue -u $USER

# Job details
scontrol show job <job_id>

# Job accounting
sacct -j <job_id> --format=JobID,JobName,State,Elapsed,MaxRSS,MaxVMSize

# Cancel job
scancel <job_id>

# Tail Nextflow log
tail -f logs/sarek_<job_id>.out
```

---

## Storage Management

### Check Quotas

```bash
# Check work/ disk usage
du -sh /work/<YOUR_PROJECT>/*

# Check scratch/ disk usage
du -sh /scratch/<YOUR_PROJECT>/*

# Quota info (if available)
# quota -s
```

### Clean Up

```bash
# Remove work directory after successful run
rm -rf /scratch/<YOUR_PROJECT>/work/

# Keep only final results
rsync -avz results_full/ /work/<YOUR_PROJECT>/results_full_final/
```

---

## Troubleshooting

### Container Pull Failures

```bash
# Pre-pull containers to cache
nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/helix.config \
  -params-file params/sarek_pilot.yml \
  --download_cache true \
  -stub-run
```

### Out of Memory (OOM) Errors

Check SLURM logs:
```bash
sacct -j <job_id> --format=JobID,MaxRSS,State
```

Increase memory in `conf/helix.config` for specific processes.

### Time Limit Exceeded

```bash
# Check elapsed time
sacct -j <job_id> --format=JobID,Elapsed,Timelimit,State

# Extend time limits in conf/helix.config
# Use -resume to continue from last checkpoint
```

---

## Best Practices

1. **Test with stub run first**
2. **Run one pilot pair before scaling**
3. **Monitor disk usage regularly**
4. **Use `-resume` for interrupted runs**
5. **Keep work/ on fast scratch storage**
6. **Archive final results to /work/ long-term storage**
7. **Clean up work/ after successful runs**

---

## Contact

For Helix-specific issues, contact bwHPC support:
https://wiki.bwhpc.de/e/BwHPC_Helpdesk

---

**Last Updated:** 2026-03-17
