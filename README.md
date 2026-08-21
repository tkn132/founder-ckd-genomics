# Analysis pipeline

Scripts for a population-genomic variant discovery, prioritization, and association-testing pipeline.

## Structure

```
scripts/
  01_qc_and_phasing.sh
  02_haplotype_ibd.R
  03_variant_annotation_prioritization.sh
  03b_kidney_panel_intersection.sh
  04_structural_variants.sh
  05_association_testing.sh
  06_af_comparison_and_novelty.sh
```

Set paths in `config.sh` before running.
