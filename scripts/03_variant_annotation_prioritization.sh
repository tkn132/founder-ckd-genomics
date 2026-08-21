#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p annotation
INPUT_VCF="${1:?Usage: $0 <high_confidence_snv_indel_vcf.gz>}"

# normalize
bcftools norm -f "$REF_FASTA" -c s -Oz -o annotation/norm.vcf.gz "$INPUT_VCF"
bcftools index annotation/norm.vcf.gz

# frequency filter (cohort common, gnomAD rare/absent)
bcftools +fill-tags annotation/norm.vcf.gz -Ou -- -t AF,AC,AN \
  | bcftools filter -i 'INFO/AF>=0.01' -Oz -o annotation/cohort_common.vcf.gz
bcftools index annotation/cohort_common.vcf.gz

perl "${ANNOVAR_DIR}/table_annovar.pl" annotation/cohort_common.vcf.gz \
  "$ANNOVAR_HUMANDB" -buildver hg38 \
  -out annotation/cohort_common.gnomad \
  -protocol gnomad41_genome -operation f \
  -remove -polish -vcfinput -nastring .

awk -F"\t" 'NR==1 || $6=="." || ($6+0)<1e-02' \
  annotation/cohort_common.gnomad.hg38_multianno.txt \
  > annotation/candidate_variants.txt

# refGene / ClinVar / InterVar annotation
cut -f1-5 annotation/candidate_variants.txt > annotation/candidate.avinput

perl "${ANNOVAR_DIR}/table_annovar.pl" annotation/candidate.avinput \
  "$ANNOVAR_HUMANDB" -buildver hg38 \
  -out annotation/candidate.refgene_clinvar_intervar \
  -protocol refGene,clinvar_20250721,intervar_20250721 \
  -operation g,f,f \
  -remove -polish -nastring .

ANNOT="annotation/candidate.refgene_clinvar_intervar.hg38_multianno.txt"
head -1 "$ANNOT" > annotation/tier_kept.txt

# tier 1: ClinVar / InterVar P-LP
awk -F'\t' '$15 ~ /^(Likely_pathogenic|Pathogenic|Pathogenic\/Likely_pathogenic)/ && $15 !~ /Conflicting/' \
  "$ANNOT" >> annotation/tier_kept.txt

# tier 2: predicted LoF
awk -F'\t' '$9=="stopgain" || $9=="frameshift deletion" || $9=="frameshift insertion"' \
  "$ANNOT" >> annotation/tier_kept.txt
awk -F'\t' '$6=="exonic;splicing" || $6=="splicing"' \
  "$ANNOT" >> annotation/tier_kept.txt
awk -F'\t' '$24=="Pathogenic" || $24=="Likely pathogenic"' \
  "$ANNOT" >> annotation/tier_kept.txt

# tier 3: in silico damaging missense
awk -F'\t' '$9=="nonsynonymous SNV"' "$ANNOT" | cut -f1-5 \
  > annotation/nonsynonymous.avinput

perl "${ANNOVAR_DIR}/table_annovar.pl" annotation/nonsynonymous.avinput \
  "$ANNOVAR_HUMANDB" -buildver hg38 \
  -out annotation/nonsynonymous.dbnsfp \
  -protocol dbnsfp47a -operation f \
  -remove -polish -nastring .

awk -F'\t' '
NR==1 { print; next }
{
  pp2  = ($17=="D" || $17=="P") ? 1 : 0
  sift = ($8=="D") ? 1 : 0
  mt   = ($24=="D" || $24=="A") ? 1 : 0
  vote = pp2 + sift + mt
  strong = (($49!="." && $49!="" && $49+0>0.8) ||
            ($97!="." && $97!="" && $97+0>24) ||
            ($92=="Pathogenic" || $92=="Likely_pathogenic"))
  if (vote>=2 || strong) print
}' annotation/nonsynonymous.dbnsfp.hg38_multianno.txt \
  > annotation/tier_missense.txt
