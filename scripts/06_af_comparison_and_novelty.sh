#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p novelty
INPUT_VCF="${1:?Usage: $0 <joint_genotyped_vcf.gz>}"

# QC
bcftools view --threads "$N_THREADS" \
  -T "^${BLACKLIST_BED}" \
  -r $(seq -s, -f 'chr%g' 1 22) \
  -Ou "$INPUT_VCF" \
| bcftools norm --threads "$N_THREADS" -f "$REF_FASTA" -m -any -Ou \
| bcftools filter --threads "$N_THREADS" -e 'QUAL<30 || QD<2 || MQ<20' \
  -Oz -o novelty/site_qc.vcf.gz
bcftools index novelty/site_qc.vcf.gz

bcftools +setGT --threads "$N_THREADS" novelty/site_qc.vcf.gz \
  -Oz -o novelty/geno_qc.vcf.gz \
  -- -t q -n . -i 'FMT/GQ<20 || FMT/DP<10'
bcftools index novelty/geno_qc.vcf.gz

bcftools +fill-tags --threads "$N_THREADS" novelty/geno_qc.vcf.gz \
  -Oz -o novelty/tagged.vcf.gz -- -t AC,AN,AF,MAF,F_MISSING
bcftools index novelty/tagged.vcf.gz

bcftools filter --threads "$N_THREADS" -e 'F_MISSING>0.1 || MAF=0' \
  -Oz -o novelty/final.vcf.gz novelty/tagged.vcf.gz
bcftools index novelty/final.vcf.gz

# annotation vs. gnomAD / dbSNP / ClinVar / 1000G
perl "${ANNOVAR_DIR}/convert2annovar.pl" -format vcf4 novelty/tagged.vcf.gz \
  -outfile novelty/for_annovar -includeinfo

perl "${ANNOVAR_DIR}/table_annovar.pl" novelty/for_annovar \
  "$ANNOVAR_HUMANDB" -buildver hg38 \
  -out novelty/annotated \
  -protocol gnomad41_genome,avsnp151,clinvar_20250721,ALL.sites.2015_08 \
  -operation f,f,f,f \
  -remove -polish -nastring .

# novelty tally
ANNOT="novelty/annotated.hg38_multianno.txt"

awk -F'\t' '
NR>1 {
  total++
  gnomad_novel  = ($6==".")
  dbsnp_novel   = ($25==".")
  clinvar_novel = ($26==".")
  kg1_novel     = ($39==".")

  if (gnomad_novel)  n_gnomad++
  if (dbsnp_novel)   n_dbsnp++
  if (clinvar_novel) n_clinvar++
  if (kg1_novel)     n_1kg++
  if (gnomad_novel && dbsnp_novel && clinvar_novel && kg1_novel) n_all4++
}
END {
  print "Total variants:                    " total
  print "Absent from gnomAD:                " n_gnomad+0
  print "Absent from dbSNP:                 " n_dbsnp+0
  print "Absent from ClinVar:               " n_clinvar+0
  print "Absent from 1000 Genomes:          " n_1kg+0
  print "Absent from all four databases:    " n_all4+0
  printf "Fraction absent from all four:     %.1f%%\n", 100*n_all4/total
}' "$ANNOT"
