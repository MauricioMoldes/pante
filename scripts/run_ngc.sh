#!/bin/sh
# Nextflow head job for the NGC SLURM nodes. Submit from login-01:
#
#   cd /ngc/projects2/gm/people/mauqua/pante_bundle
#   mkdir -p logs
#   sbatch pante/scripts/run_ngc.sh pante/conf/params_hprc_pilot.yaml
#
# The head job only schedules work (2 cores, 16 GB); every pipeline step is
# its own SLURM job. Re-submitting the same command resumes (-resume).
#
#SBATCH -A gm_kb
#SBATCH -p compute
#SBATCH -J pante-head
#SBATCH -c 2
#SBATCH --mem=16G
#SBATCH -t 30-00:00:00
#SBATCH -o logs/%x_%j.out
#SBATCH -e logs/%x_%j.err

set -eu

PARAMS=${1:?usage: sbatch run_ngc.sh <params.yaml>}

# Bundle root = the directory sbatch was run from
BUNDLE=${SLURM_SUBMIT_DIR:-$(pwd)}
cd "${BUNDLE}"

# Java: use the bundled runtime if present, else the system one (needs >= 17)
if [ -x "${BUNDLE}/jre/bin/java" ]; then
  export JAVA_HOME="${BUNDLE}/jre"
  export PATH="${JAVA_HOME}/bin:${PATH}"
fi
java -version 2>&1 | head -1

export PATH="${BUNDLE}/bin:${PATH}"
export NXF_OFFLINE=true
export NXF_HOME="${BUNDLE}/.nextflow"
export NXF_ANSI_LOG=false
export NXF_OPTS='-Xms1g -Xmx12g'
export NXF_DISABLE_CHECK_LATEST=true

nextflow -version

nextflow run "${BUNDLE}/pante/main.nf" \
  -profile singularity,ngc,human \
  -params-file "${PARAMS}" \
  -work-dir "${BUNDLE}/work" \
  -resume
