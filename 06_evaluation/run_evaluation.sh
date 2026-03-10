#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-23:00:00
#SBATCH -o logs/evaluation_%j.log
#SBATCH -e logs/evaluation_%j.log
#SBATCH --job-name=pgs_eval

PYTHON=/home/smmortazavi/micromamba/envs/bioinf2/bin/python
BASE=/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/06_evaluation

cd ${BASE}

echo "[$(date)] Starting PGS evaluation on $(hostname)"

${PYTHON} evaluate_pgs.py --n-boot 0 --seed 42

echo "[$(date)] Done"
