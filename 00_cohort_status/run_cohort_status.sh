#!/bin/bash
#SBATCH --job-name=cohort_status
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=8G
#SBATCH --time=00:30:00
#SBATCH --output=logs/cohort_status_%j.out
#SBATCH --error=logs/cohort_status_%j.err

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
mkdir -p "${SCRIPT_DIR}/logs"

PYTHON=/home/smmortazavi/micromamba/envs/bioinf2/bin/python

${PYTHON} "${SCRIPT_DIR}/summarize_cohorts.py"
