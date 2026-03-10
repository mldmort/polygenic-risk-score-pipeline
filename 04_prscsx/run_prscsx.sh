#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --array=1-22
#SBATCH -o logs/prscsx_%A_%a.log
#SBATCH -e logs/prscsx_%A_%a.log
#SBATCH --job-name=prscsx_scz

#===============================================================================
# PRS-CSx Pipeline — Multi-ancestry joint modeling
#
# Runs PRS-CSx per chromosome (array jobs 1-22) using GWAS summary statistics
# from multiple ancestries jointly.
#
# Usage:
#   sbatch run_prscsx.sh
#===============================================================================

set -euo pipefail

#-------------------------------------------------------------------------------
# CONFIG
#-------------------------------------------------------------------------------
BASE="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow"
PRSCSX="${BASE}/resources/PRScsx/PRScsx.py"
PYTHON="/home/smmortazavi/micromamba/envs/prscs/bin/python"

# LD reference: use UKBB panels (larger, better resolution)
REF_DIR="${BASE}/resources/prscs_resources"
LD_TYPE="ukbb"  # "ukbb" or "1kg"

# Target BIM
BIM_PREFIX="${BASE}/resources/target_bim/sfari_merged"

# Summary statistics (PRS-CSx format: SNP A1 A2 BETA SE)
INPUT_DIR="${BASE}/04_prscsx/input"
SST_FILES="${INPUT_DIR}/scz_eur.txt,${INPUT_DIR}/scz_afr.txt,${INPUT_DIR}/scz_eas.txt,${INPUT_DIR}/scz_amr.txt"

# Effective sample sizes (NEFF = 4*Ncase*Ncon/(Ncase+Ncon))
# EUR: 52017/75889, AFR: 5998/3826, EAS: 12305/15058, AMR: 1234/3090
N_GWAS="123451,9344,27086,3527"

# Populations (must match order of sst_file and n_gwas)
POP="EUR,AFR,EAS,AMR"

# Output
OUT_DIR="${BASE}/04_prscsx/output/scz"
OUT_NAME="scz"

# Chromosome from array task
CHR=${SLURM_ARRAY_TASK_ID}

#-------------------------------------------------------------------------------
# Limit numpy/scipy threads to avoid oversubscription
#-------------------------------------------------------------------------------
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export OMP_NUM_THREADS=1

#-------------------------------------------------------------------------------
# RUN
#-------------------------------------------------------------------------------
mkdir -p "$OUT_DIR" "${BASE}/04_prscsx/logs"

echo "========================================"
echo "PRS-CSx: ${OUT_NAME} chr${CHR}"
echo "========================================"
echo "Start:      $(date)"
echo "Host:       $(hostname)"
echo "LD type:    ${LD_TYPE}"
echo "Pops:       ${POP}"
echo "N_gwas:     ${N_GWAS}"
echo "========================================"

# Check if this chromosome is already done (all pop files exist)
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
echo "Output files:"
ls -lh ${OUT_DIR}/${OUT_NAME}_*_chr${CHR}.txt 2>/dev/null || echo "  (no output found)"
echo "========================================"
