#!/bin/bash
#SBATCH --account=ddp195
#SBATCH --partition=ind-shared
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00
#SBATCH -o logs/scoring_%j.log
#SBATCH -e logs/scoring_%j.log
#SBATCH --job-name=pgs_scoring

#===============================================================================
# PGS Scoring — compute raw PGS values for all samples
#
# Scores all samples in the merged genotype file using SBayesRC weights
# (Mode 1: ancestry-matched, Mode 2: primary sumstats) and PRS-CSx weights.
#
# Usage:
#   sbatch run_scoring.sh
#===============================================================================

set -euo pipefail

PLINK2=~/bin/plink2
BASE="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow"
GENO="/expanse/projects/sebat1/s3/data/sebat/sfari_merged_genotypes/sfari_merged-merge"
SCORE_DIR="${BASE}/05_scoring/scores"

mkdir -p "${SCORE_DIR}/sbayesrc_mode1" "${SCORE_DIR}/sbayesrc_mode2" "${SCORE_DIR}/prscsx" \
         "${BASE}/05_scoring/logs"

echo "[$(date)] Starting PGS scoring on $(hostname)"
echo ""

#-------------------------------------------------------------------------------
# SBayesRC Mode 1: ancestry-matched sumstats + ancestry-matched LD
#-------------------------------------------------------------------------------
echo "=== SBayesRC Mode 1 ==="
WEIGHTS_M1="${BASE}/03_sbayesrc/output/mode1/weights"

for snpres in ${WEIGHTS_M1}/*.snpRes; do
    trait=$(basename "$snpres" .snpRes)
    outfile="${SCORE_DIR}/sbayesrc_mode1/${trait}"

    if [[ -f "${outfile}.sscore" ]]; then
        echo "  [SKIP] ${trait} — already scored"
        continue
    fi

    echo "  [Scoring] ${trait}..."
    ${PLINK2} \
        --pfile ${GENO} \
        --score ${snpres} 2 5 8 header center list-variants no-mean-imputation \
        --threads 4 \
        --memory 28000 \
        --out ${outfile}
    echo "  [Done] ${trait}"
done

echo ""

#-------------------------------------------------------------------------------
# SBayesRC Mode 2: primary sumstats + ancestry-specific LD
#-------------------------------------------------------------------------------
echo "=== SBayesRC Mode 2 ==="
WEIGHTS_M2="${BASE}/03_sbayesrc/output/mode2/weights"

for snpres in ${WEIGHTS_M2}/*.snpRes; do
    trait=$(basename "$snpres" .snpRes)
    outfile="${SCORE_DIR}/sbayesrc_mode2/${trait}"

    if [[ -f "${outfile}.sscore" ]]; then
        echo "  [SKIP] ${trait} — already scored"
        continue
    fi

    echo "  [Scoring] ${trait}..."
    ${PLINK2} \
        --pfile ${GENO} \
        --score ${snpres} 2 5 8 header center list-variants no-mean-imputation \
        --threads 4 \
        --memory 28000 \
        --out ${outfile}
    echo "  [Done] ${trait}"
done

echo ""

#-------------------------------------------------------------------------------
# PRS-CSx
#-------------------------------------------------------------------------------
echo "=== PRS-CSx ==="
PRSCSX_DIR="${BASE}/04_prscsx/output/scz"

# PRS-CSx outputs per-chromosome files: {name}_{POP}_pst_eff_a1_b0.5_phiauto_chr{1-22}.txt
# Format: CHR  SNP  POS  A1  A2  EFFECT
# Need to concatenate per-population across chromosomes, then score

for pop in EUR AFR EAS AMR META; do
    outfile="${SCORE_DIR}/prscsx/scz_${pop}"
    concat="${SCORE_DIR}/prscsx/scz_${pop}_weights.txt"

    if [[ -f "${outfile}.sscore" ]]; then
        echo "  [SKIP] scz_${pop} — already scored"
        continue
    fi

    # Concatenate all 22 chromosomes
    echo "  [Concat] scz_${pop}..."
    cat ${PRSCSX_DIR}/scz_${pop}_pst_eff_a1_b0.5_phiauto_chr*.txt > ${concat}
    n_snps=$(wc -l < ${concat})
    echo "  [Concat] ${n_snps} SNPs total"

    # Score: PRS-CSx format is: CHR(1) SNP(2) POS(3) A1(4) A2(5) EFFECT(6)
    echo "  [Scoring] scz_${pop}..."
    ${PLINK2} \
        --pfile ${GENO} \
        --score ${concat} 2 4 6 no-mean-imputation center \
        --threads 4 \
        --memory 28000 \
        --out ${outfile}
    echo "  [Done] scz_${pop}"
done

#-------------------------------------------------------------------------------
# PRS-CSx MVP (MVP AFR replacing PGC3 AFR)
#-------------------------------------------------------------------------------
echo "=== PRS-CSx MVP ==="
PRSCSX_MVP_DIR="${BASE}/04_prscsx/output/scz_mvp"

# Check if PRS-CSx MVP results exist
if ! ls ${PRSCSX_MVP_DIR}/scz_mvp_EUR_pst_eff_a1_b0.5_phiauto_chr1.txt 1>/dev/null 2>&1; then
    echo "  [SKIP] PRS-CSx MVP results not ready yet"
else
    for pop in EUR AFR EAS AMR META; do
        outfile="${SCORE_DIR}/prscsx/scz_mvp_${pop}"
        concat="${SCORE_DIR}/prscsx/scz_mvp_${pop}_weights.txt"

        if [[ -f "${outfile}.sscore" ]]; then
            echo "  [SKIP] scz_mvp_${pop} — already scored"
            continue
        fi

        echo "  [Concat] scz_mvp_${pop}..."
        cat ${PRSCSX_MVP_DIR}/scz_mvp_${pop}_pst_eff_a1_b0.5_phiauto_chr*.txt > ${concat}
        n_snps=$(wc -l < ${concat})
        echo "  [Concat] ${n_snps} SNPs total"

        echo "  [Scoring] scz_mvp_${pop}..."
        ${PLINK2} \
            --pfile ${GENO} \
            --score ${concat} 2 4 6 no-mean-imputation center \
            --threads 4 \
            --memory 28000 \
            --out ${outfile}
        echo "  [Done] scz_mvp_${pop}"
    done
fi

echo ""
echo "[$(date)] All scoring complete."
echo ""
echo "=== Output files ==="
find ${SCORE_DIR} -name "*.sscore" -exec ls -lh {} \;


