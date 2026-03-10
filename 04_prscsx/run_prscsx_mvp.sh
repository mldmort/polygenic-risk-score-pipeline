#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-22
#SBATCH -o logs/prscsx_mvp_%A_%a.log
#SBATCH -e logs/prscsx_mvp_%A_%a.log
#SBATCH --job-name=prscsx_mvp

set -euo pipefail

BASE="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow"
PRSCSX="${BASE}/resources/PRScsx/PRScsx.py"
PYTHON="/home/smmortazavi/micromamba/envs/prscs/bin/python"

REF_DIR="${BASE}/resources/prscs_resources"
BIM_PREFIX="${BASE}/resources/target_bim/sfari_merged"
INPUT_DIR="${BASE}/04_prscsx/input"

# Same as before but replace PGC3 AFR with MVP AFR (larger N)
SST_FILES="${INPUT_DIR}/scz_eur.txt,${INPUT_DIR}/scz_mvp_afr.txt,${INPUT_DIR}/scz_eas.txt,${INPUT_DIR}/scz_amr.txt"

# NEFF: EUR=123451, MVP_AFR~19428, EAS=27086, AMR=3527
N_GWAS="123451,19428,27086,3527"

POP="EUR,AFR,EAS,AMR"
OUT_DIR="${BASE}/04_prscsx/output/scz_mvp"
OUT_NAME="scz_mvp"
CHR=${SLURM_ARRAY_TASK_ID}

export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export OMP_NUM_THREADS=1

mkdir -p "$OUT_DIR" "${BASE}/04_prscsx/logs"

echo "========================================"
echo "PRS-CSx (MVP AFR): ${OUT_NAME} chr${CHR}"
echo "========================================"
echo "Start:      $(date)"
echo "Host:       $(hostname)"
echo "N_gwas:     ${N_GWAS}"
echo "========================================"

ALL_DONE=true
for p in EUR AFR EAS AMR META; do
    if ! ls ${OUT_DIR}/${OUT_NAME}_${p}_*_chr${CHR}.txt 1>/dev/null 2>&1; then
        ALL_DONE=false
        break
    fi
done

if [[ "$ALL_DONE" == "true" ]]; then
    echo "[SKIP] chr${CHR} already complete"
    exit 0
fi

${PYTHON} ${PRSCSX} \
    --ref_dir=${REF_DIR} \
    --bim_prefix=${BIM_PREFIX} \
    --sst_file=${SST_FILES} \
    --n_gwas=${N_GWAS} \
    --pop=${POP} \
    --chrom=${CHR} \
    --out_dir=${OUT_DIR} \
    --out_name=${OUT_NAME} \
    --meta=True \
    --seed=42

echo ""
echo "========================================"
echo "COMPLETE: chr${CHR}"
echo "End:      $(date)"
echo "========================================"
