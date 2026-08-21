#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p assoc
GENO_PREFIX="${1:?Usage: $0 <plink_bfile_prefix> <output_subdir>}"
OUT_SUBDIR="${2:?Usage: $0 <plink_bfile_prefix> <output_subdir>}"

mkdir -p "assoc/${OUT_SUBDIR}/additive" "assoc/${OUT_SUBDIR}/recessive"

# additive
head -1 "$PHENOTYPE_FILE" | cut -f3- | tr '\t' '\n' | nl > assoc/parse_pheno.txt

while read -r no trait; do
  "$GCTA_BIN" --bfile "$GENO_PREFIX" \
    --grm "$GRM_PREFIX" \
    --qcovar "$AGE_COVAR" --covar "$SEX_COVAR" \
    --pheno "$PHENOTYPE_FILE" \
    --mlma --mpheno "$no" --threads "$N_THREADS" \
    --out "assoc/${OUT_SUBDIR}/additive/${trait}"
done < assoc/parse_pheno.txt

# recessive recoding
$PLINK1_BIN --bfile "$GENO_PREFIX" --recode12 --out assoc/temp_recode12
$PLINK1_BIN --bfile "$GENO_PREFIX" --freq --out assoc/orig_freq_check

awk '{
    printf "%s %s %s %s %s %s", $1, $2, $3, $4, $5, $6;
    for (i=7; i<=NF; i+=2) {
        if ($i==0 || $(i+1)==0)      printf " 0 0";
        else if ($i==1 && $(i+1)==1) printf " 2 2";
        else                          printf " 1 1";
    }
    printf "\n";
}' assoc/temp_recode12.ped > assoc/recessive.ped
cp assoc/temp_recode12.map assoc/recessive.map

$PLINK1_BIN --file assoc/recessive --make-bed --freq --out assoc/recessive_geno

# recessive
while read -r no trait; do
  "$GCTA_BIN" --bfile assoc/recessive_geno \
    --grm "$GRM_PREFIX" \
    --qcovar "$AGE_COVAR" --covar "$SEX_COVAR" \
    --pheno "$PHENOTYPE_FILE" \
    --mlma --mpheno "$no" --threads "$N_THREADS" \
    --out "assoc/${OUT_SUBDIR}/recessive/${trait}"
done < assoc/parse_pheno.txt
