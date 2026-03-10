#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH -o logs/plot_eval_%j.log
#SBATCH -e logs/plot_eval_%j.log
#SBATCH --job-name=plot_eval

PYTHON=/home/smmortazavi/micromamba/envs/bioinf2/bin/python
BASE=/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/06_evaluation

cd ${BASE}
mkdir -p logs results/plots

echo "[$(date)] Generating plots on $(hostname)"

${PYTHON} plot_evaluation.py \
    --input ${BASE}/results/evaluation_summary_noboot.tsv \
    --out-dir ${BASE}/results/plots

echo "[$(date)] Done"
