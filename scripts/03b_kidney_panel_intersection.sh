#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p kidney_panel

PRIORITIZED_SNV_INDEL="${1:?Usage: $0 <prioritized_snv_indel.txt> <sv_final.vcf.gz>}"
SV_VCF="${2:?Usage: $0 <prioritized_snv_indel.txt> <sv_final.vcf.gz>}"

# SNVs/indels: gene-symbol + coordinate match
awk -F'\t' '
NR==FNR {
  chr[$4]=$1; start[$4]=$2; end[$4]=$3
  next
}
FNR==1 { print; next }
{
  n = split($7, genes, /[;,]/)
  for (i=1; i<=n; i++) {
    g = genes[i]
    if (!(g in chr)) continue
    c = $1; sub(/^chr/, "", c)
    if (c == chr[g] && ($2+0) >= start[g] && ($3+0) <= end[g]) { print; break }
  }
}' "$KIDNEYOME_PANEL_BED" "$PRIORITIZED_SNV_INDEL" \
  > kidney_panel/snv_indel_kidney_panel.txt

# SVs: padded coordinate overlap, MAF filter
awk -F'\t' -v OFS='\t' '{print "chr"$1, $2-10000, $3+10000}' \
  "$KIDNEYOME_PANEL_BED" > kidney_panel/panel_padded10kb.bed

bcftools view -R kidney_panel/panel_padded10kb.bed \
  -Oz -o kidney_panel/sv_kidney_panel.vcf.gz "$SV_VCF"
bcftools index kidney_panel/sv_kidney_panel.vcf.gz

$PLINK1_BIN --vcf <(bcftools view kidney_panel/sv_kidney_panel.vcf.gz) \
  --double-id --make-bed --maf 0.01 --chr 1-22 --missing \
  --out kidney_panel/sv_kidney_panel
