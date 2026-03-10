#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=12
#SBATCH --mem=48G
#SBATCH --time=06:00:00
#SBATCH -o logs/%x_%A_%a.log
#SBATCH -e logs/%x_%A_%a.log

#===============================================================================
# SBayesRC Pipeline — Two Modes
#
# Mode 1 (ancestry-matched): ancestry-specific sumstats + ancestry-specific LD
# Mode 2 (primary sumstats):  primary meta-analysis sumstats + ancestry-specific LD
#
# Usage:
#   sbatch --job-name=sbayesrc_mode1 --array=1-$(wc -l < jobs_mode1.tsv) run_sbayesrc.sh mode1
#   sbatch --job-name=sbayesrc_mode2 --array=1-$(wc -l < jobs_mode2.tsv) run_sbayesrc.sh mode2
#
# Job files (TSV, no header):
#   jobs_mode1.tsv: <sumstats_file> <ld_panel_name> <output_prefix>
#   jobs_mode2.tsv: <sumstats_file> <ld_panel_name> <output_prefix>
#===============================================================================

set -euo pipefail

MODE=${1:?Usage: run_sbayesrc.sh <mode1|mode2>}

#-------------------------------------------------------------------------------
# CONFIG
#-------------------------------------------------------------------------------
BASE="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow"
SUMSTATS_DIR="${BASE}/02_sumstats/input"
LD_DIR="${BASE}/resources/sbayesrc_resources"
ANNOT="${LD_DIR}/annot_baseline2.2.txt"
SIF="/expanse/projects/sebat1/s3/data/sebat/resources/sbayesrc_v0.2.6.sif"

OUT_BASE="${BASE}/03_sbayesrc/output/${MODE}"
TIDY_DIR="${OUT_BASE}/tidy"
WEIGHTS_DIR="${OUT_BASE}/weights"

JOB_FILE="${BASE}/03_sbayesrc/jobs_${MODE}.tsv"

#-------------------------------------------------------------------------------
# SETUP
#-------------------------------------------------------------------------------
module load singularitypro
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}

mkdir -p "$TIDY_DIR" "$WEIGHTS_DIR" "${BASE}/03_sbayesrc/logs"

# Read job parameters
LINE=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$JOB_FILE")
GWAS_FILE=$(echo "$LINE" | cut -f1)
LD_PANEL=$(echo "$LINE" | cut -f2)
OUT_NAME=$(echo "$LINE" | cut -f3)

GWAS_PATH="${SUMSTATS_DIR}/${GWAS_FILE}"
LDM="${LD_DIR}/${LD_PANEL}"

#-------------------------------------------------------------------------------
# CHECK
#-------------------------------------------------------------------------------
echo "========================================"
echo "SBayesRC — ${MODE}"
echo "========================================"
echo "Start:      $(date)"
echo "Host:       $(hostname)"
echo "Task ID:    ${SLURM_ARRAY_TASK_ID}"
echo "Sumstats:   ${GWAS_PATH}"
echo "LD panel:   ${LDM}"
echo "Output:     ${OUT_NAME}"
echo "Threads:    ${OMP_NUM_THREADS}"
echo "========================================"

if [[ ! -f "$GWAS_PATH" ]]; then
    echo "[ERROR] Sumstats not found: $GWAS_PATH"
    exit 1
fi

if [[ ! -d "$LDM" ]]; then
    echo "[ERROR] LD panel not found: $LDM"
    exit 1
fi

if [[ -f "${WEIGHTS_DIR}/${OUT_NAME}.snpRes" ]]; then
    echo "[SKIP] ${OUT_NAME} already complete"
    exit 0
fi

#-------------------------------------------------------------------------------
# STEP 1: Impute missing SNPs
#-------------------------------------------------------------------------------
echo ""
echo "[$(date)] Step 1: Imputing summary statistics..."

if [[ -f "${TIDY_DIR}/${OUT_NAME}.imputed.ma" ]]; then
    echo "[$(date)] Using existing imputed file"
    GWAS_FOR_SBAYESRC="${TIDY_DIR}/${OUT_NAME}.imputed.ma"
else
    IMPUTE_LOG="${TIDY_DIR}/${OUT_NAME}.impute.log"
    singularity exec --bind /expanse/projects/sebat1 "$SIF" \
        gctb --ldm-eigen "$LDM" \
             --gwas-summary "$GWAS_PATH" \
             --impute-summary \
             --out "${TIDY_DIR}/${OUT_NAME}" 2>&1 | tee "$IMPUTE_LOG"

    if [[ -f "${TIDY_DIR}/${OUT_NAME}.imputed.ma" ]]; then
        GWAS_FOR_SBAYESRC="${TIDY_DIR}/${OUT_NAME}.imputed.ma"
    elif grep -q "No SNP needs to be imputed" "$IMPUTE_LOG"; then
        echo "[$(date)] No imputation needed — using original file"
        GWAS_FOR_SBAYESRC="$GWAS_PATH"
    else
        echo "[$(date)] ERROR: Imputation failed"
        exit 1
    fi
fi

echo "[$(date)] Step 1 complete: $(wc -l < "$GWAS_FOR_SBAYESRC") SNPs"

#-------------------------------------------------------------------------------
# STEP 2: SBayesRC
#-------------------------------------------------------------------------------
echo ""
echo "[$(date)] Step 2: Running SBayesRC..."

singularity exec --bind /expanse/projects/sebat1 "$SIF" \
    gctb --ldm-eigen "$LDM" \
         --gwas-summary "$GWAS_FOR_SBAYESRC" \
         --sbayes RC \
         --annot "$ANNOT" \
         --out "${WEIGHTS_DIR}/${OUT_NAME}" \
         --thread "${SLURM_CPUS_PER_TASK}"

if [[ ! -f "${WEIGHTS_DIR}/${OUT_NAME}.snpRes" ]]; then
    echo "[$(date)] ERROR: SBayesRC failed"
    exit 1
fi

#-------------------------------------------------------------------------------
# DONE
#-------------------------------------------------------------------------------
echo ""
echo "========================================"
echo "COMPLETE: ${OUT_NAME}"
echo "End:      $(date)"
echo "Output:   ${WEIGHTS_DIR}/${OUT_NAME}.snpRes"
echo "========================================"
