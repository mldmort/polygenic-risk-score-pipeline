#!/bin/bash
set -euo pipefail
IN="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/02_sumstats/input/scz_mvp_afr.ma"
OUT="/expanse/projects/sebat1/miladm/UCSD/PGS_workflow/04_prscsx/input/scz_mvp_afr.txt"

echo -e "SNP\tA1\tA2\tBETA\tSE" > "$OUT"
awk -F'\t' 'NR>1{print $1"\t"$2"\t"$3"\t"$5"\t"$6}' "$IN" >> "$OUT"
echo "Done: $(wc -l < "$OUT") lines"
