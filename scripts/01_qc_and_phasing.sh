#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p qc
INPUT_VCF="${1:?Usage: $0 <input_joint_genotyped_vcf.gz>}"

# site QC
for chr in $(seq 1 22); do
  bcftools filter -e 'QUAL<30 || F_MISSING > 0.1' \
    <(bcftools view -r "chr${chr}" "$INPUT_VCF") -Ou \
  | bcftools view -m2 -M2 -v snps -Ou \
  | bcftools view -T "^${BLACKLIST_BED}" -Oz -o "qc/chr${chr}.siteqc.vcf.gz"
done

bcftools concat -Oz -o qc/siteqc.vcf.gz qc/chr{1..22}.siteqc.vcf.gz
bcftools index qc/siteqc.vcf.gz
bcftools annotate -a "$DBSNP_VCF" -c ID -Oz -o qc/siteqc.rsid.vcf.gz qc/siteqc.vcf.gz
bcftools index qc/siteqc.rsid.vcf.gz

# MAF filter, then sample QC
bcftools view -q 0.05:minor -Oz -o qc/maf_filtered.vcf.gz qc/siteqc.rsid.vcf.gz
bcftools index qc/maf_filtered.vcf.gz

$PLINK1_BIN --vcf qc/maf_filtered.vcf.gz \
  --keep-allele-order --make-bed --double-id \
  --het --missing \
  --out qc/maf_filtered

Rscript - "qc/maf_filtered" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
prefix <- args[1]

het <- read.table(paste0(prefix, ".het"), header = TRUE)
het_mean <- mean(het$F); het_sd <- sd(het$F)
fail_het <- subset(het, F < het_mean - 3 * het_sd | F > het_mean + 3 * het_sd)

imiss <- read.table(paste0(prefix, ".imiss"), header = TRUE)
fail_miss <- subset(imiss, F_MISS > 0.10)

fail <- unique(rbind(fail_miss[, c("FID", "IID")], fail_het[, c("FID", "IID")]))
write.table(fail[, 1], paste0(prefix, ".samples_to_remove.txt"),
            row.names = FALSE, col.names = FALSE, quote = FALSE, sep = "\t")
RSCRIPT

bcftools view -S "^qc/maf_filtered.samples_to_remove.txt" \
  -Oz -o qc/final.vcf.gz qc/maf_filtered.vcf.gz
bcftools index qc/final.vcf.gz

# phasing
mkdir -p phased
for chr in $(seq 1 22); do
  java -Xmx32g -jar "$BEAGLE_JAR" \
    chrom="$chr" \
    gt=qc/final.vcf.gz \
    map="${RECOMB_MAP_DIR}/plink.chr${chr}.GRCh38.map" \
    out="phased/chr${chr}.phased" \
    nthreads="$N_THREADS"
  bcftools index "phased/chr${chr}.phased.vcf.gz"
done
