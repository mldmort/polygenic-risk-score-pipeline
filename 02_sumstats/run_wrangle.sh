#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=2:00:00
#SBATCH -o logs/wrangle_%j.log
#SBATCH -e logs/wrangle_%j.log
#SBATCH --job-name=wrangle_sumstats

PYTHON=/home/smmortazavi/micromamba/envs/bioinf2/bin/python
BASE=/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/02_sumstats

cd ${BASE}

echo "[$(date)] Starting on $(hostname)"
echo "[$(date)] Args: $@"

${PYTHON} wrangle.py \
  --sources sources.yaml \
  --raw-dir ../resources/raw_GWAS \
  --out-dir input \
  $@

echo "[$(date)] Done"
