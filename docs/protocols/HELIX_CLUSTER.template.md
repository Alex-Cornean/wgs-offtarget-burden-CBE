# Helix Cluster Deployment Guide (TEMPLATE)

**IMPORTANT:** This is a template file.
**To use:** Copy this file to `HELIX_CLUSTER.md` and fill in your specific paths and credentials.
**DO NOT commit `HELIX_CLUSTER.md`** (it's in .gitignore).

```bash
cp docs/protocols/HELIX_CLUSTER.template.md docs/protocols/HELIX_CLUSTER.md
# Then edit HELIX_CLUSTER.md with your specific details
```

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
# Nextflow/Apptainer cache directories
# TODO: Replace <YOUR_PROJECT> and <YOUR_USERNAME> with your actual values
export APPTAINER_CACHEDIR="/work/<YOUR_PROJECT>/apptainer_cache"
export NXF_HOME="/work/<YOUR_PROJECT>/nextflow_home"
export NXF_WORK="/scratch/<YOUR_PROJECT>/work"

# Add to PATH if needed
export PATH=$PATH:$NXF_HOME/bin
```

### 2. Create Directories

```bash
# TODO: Replace <YOUR_PROJECT> with your actual project name
mkdir -p $APPTAINER_CACHEDIR
mkdir -p $NXF_HOME
mkdir -p $NXF_WORK
mkdir -p /work/<YOUR_PROJECT>/wgs-offtarget-burden-CBE
```

---

## Data Transfer

### 1. Transfer Resources

```bash
# TODO: Replace <username> and <YOUR_PROJECT> with your actual values
# From local machine to Helix
rsync -avz --progress resources/ \
  <username>@helix.bwservices.uni-heidelberg.de:/work/<YOUR_PROJECT>/wgs-offtarget-burden-CBE/resources/
```

### 2. Transfer FASTQs

```bash
# TODO: Replace <username> and <YOUR_PROJECT> with your actual values
rsync -avz --progress data/ \
  <username>@helix:/scratch/<YOUR_PROJECT>/data/
```

---

## Nextflow Configuration

### conf/helix.config

Create this file with your specific resource allocations:

```groovy
process {
  executor = 'slurm'
  queue = 'cpu-single'  // or 'cpu-multi' for large jobs

  resourceLimits = [
    cpus: 64,           // Adjust based on your allocation
    memory: 256.GB,     // Adjust based on your allocation
    time: 120.h         // Adjust based on partition limits
  ]

  // Process-specific overrides (adjust as needed)
  withName: /.*BWAMEM1_MEM.*/ {
    cpus = 32
    memory = 128.GB
    time = 48.h
    queue = 'cpu-single'
  }

  withName: /.*MUTECT2.*/ {
    cpus = 16
    memory = 64.GB
    time = 72.h
    queue = 'cpu-single'
  }

  withName: /.*MANTA.*/ {
    cpus = 8
    memory = 32.GB
    time = 24.h
  }

  withName: /.*CNVKIT.*/ {
    cpus = 4
    memory = 16.GB
    time = 12.h
  }

  withName: /.*VEP.*/ {
    cpus = 8
    memory = 32.GB
    time = 48.h
  }
}

singularity {
  enabled = true
  autoMounts = true
  cacheDir = "${APPTAINER_CACHEDIR}"
}

workDir = "${NXF_WORK}"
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

Create `submit_sarek.sh`:

```bash
#!/bin/bash
#SBATCH --partition=cpu-single
#SBATCH --time=120:00:00
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --job-name=sarek_full
#SBATCH --output=logs/sarek_%j.out
#SBATCH --error=logs/sarek_%j.err

# Load environment
source ~/.bashrc

# Run Nextflow
nextflow run nf-core/sarek -r 3.7.1 -profile singularity \
  -c conf/helix.config \
  -params-file params/sarek_full.yml \
  -with-trace -with-report -with-timeline \
  -resume
```

Submit:
```bash
mkdir -p logs
sbatch submit_sarek.sh
```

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
# TODO: Replace <YOUR_PROJECT> with your actual project name

# Check work/ disk usage
du -sh /work/<YOUR_PROJECT>/*

# Check scratch/ disk usage
du -sh /scratch/<YOUR_PROJECT>/*
```

### Clean Up

```bash
# TODO: Replace <YOUR_PROJECT> with your actual project name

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

**Last Updated:** 2026-03-06
