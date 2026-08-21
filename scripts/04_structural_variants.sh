#!/bin/bash
set -euo pipefail
source "$(dirname "$0")/../config.sh"

cd "$WORK_DIR"
mkdir -p sv
INPUT_SV_VCF="${1:?Usage: $0 <survivor_merged_sv_vcf.gz>}"

# cleanup
bcftools norm -f "$REF_FASTA" -c w -m -any -Oz -o sv/tmp.vcf.gz "$INPUT_SV_VCF" \
  2> sv/ref_mismatch.log
grep REF_MISMATCH sv/ref_mismatch.log | cut -f2,3 > sv/ref_mismatch_sites.txt

bcftools view -T "^sv/ref_mismatch_sites.txt" -Oz -o sv/filter1.vcf.gz "$INPUT_SV_VCF"
bcftools index sv/filter1.vcf.gz

bcftools view -e 'INFO/SVTYPE="INV" || INFO/SVTYPE="TRA"' \
  sv/filter1.vcf.gz -Oz -o sv/filter2.vcf.gz
bcftools index sv/filter2.vcf.gz

bcftools view -i 'INFO/END>=POS || INFO/END="."' \
  sv/filter2.vcf.gz -Oz -o sv/filter3.vcf.gz
bcftools index sv/filter3.vcf.gz

bcftools view -e 'INFO/SVTYPE="INS" && ALT~"^<"' \
  sv/filter3.vcf.gz -Oz -o sv/filter4.vcf.gz
bcftools index sv/filter4.vcf.gz

bcftools norm -m -any -Oz -o sv/filter5.vcf.gz sv/filter4.vcf.gz
bcftools index sv/filter5.vcf.gz

bcftools query -f'%CHROM\t%POS\t%REF\t%ALT\n' sv/filter5.vcf.gz \
| awk -F'\t' '{
    ref=$3; alts=$4
    if (alts ~ /\./) { print $1"\t"$2; next }
    n=split(alts,a,",")
    for(i=1;i<=n;i++){
      alt=a[i]
      if (alt ~ /^</) continue
      if (substr(ref,1,1) != substr(alt,1,1)) { print $1"\t"$2; break }
    }
  }' | sort -u > sv/bad_padding_sites.txt

bcftools view -T "^sv/bad_padding_sites.txt" -Oz -o sv/filter6.vcf.gz sv/filter5.vcf.gz
bcftools index sv/filter6.vcf.gz

bcftools view -R "$KIDNEYOME_PANEL_BED" sv/filter6.vcf.gz -Oz -o sv/kidney_panel.vcf.gz
bcftools index sv/kidney_panel.vcf.gz

bcftools view -i '(INFO/SVTYPE="DEL" || INFO/SVTYPE="DUP") && ALT~"^<"' \
  sv/kidney_panel.vcf.gz -Oz -o sv/kidney_panel_delup.vcf.gz
bcftools view -G -Oz -o sv/sites_only.vcf.gz sv/kidney_panel_delup.vcf.gz
bcftools index sv/sites_only.vcf.gz

# Paragraph re-genotyping
mkdir -p sv/graphs sv/runs sv/manifests
python3 "$(command -v vcf2paragraph.py)" -r "$REF_FASTA" \
  sv/sites_only.vcf.gz sv/graphs/svs.graphs.json

tail -n +2 "$SAMPLE_MANIFEST" | while IFS=$'\t' read -r id path depth readlen; do
  mf="sv/manifests/${id}.tsv"
  od="sv/runs/${id}"
  mkdir -p "$od"
  printf "id\tpath\tdepth\tread length\n%s\t%s\t%s\t150\n" "$id" "$path" "$depth" > "$mf"

  M=$(awk -v d="$depth" 'BEGIN{m=20*d; if(m<1)m=1; printf "%d",(m==int(m)?m:int(m)+1)}')

  python3 "$(command -v multigrmpy.py)" \
    -i sv/sites_only.vcf.gz -m "$mf" -r "$REF_FASTA" -o "$od" \
    -t "$N_THREADS" -M "$M"
done

# merge, mask, clean
find sv/runs -maxdepth 2 -name genotypes.vcf.gz | sort > sv/genotypes.list
while read -r v; do bcftools index -f "$v"; done < sv/genotypes.list

bcftools merge -m all -Oz -o sv/merged.vcf.gz -l sv/genotypes.list
bcftools index sv/merged.vcf.gz

bcftools +setGT sv/merged.vcf.gz -Oz -o sv/merged.masked.vcf.gz \
  -- -t q -n . -i 'FMT/FT!="PASS"'
bcftools view -i 'COUNT(GT!=".")>0' sv/merged.masked.vcf.gz \
  -Oz -o sv/final.vcf.gz
bcftools index sv/final.vcf.gz
