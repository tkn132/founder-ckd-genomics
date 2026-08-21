#!/bin/bash
# environment config — set before running

export WORK_DIR="/path/to/working/directory"
export REF_FASTA="/path/to/reference/hg38.fa"
export BLACKLIST_BED="/path/to/hg38-blacklist.v2.bed"
export DBSNP_VCF="/path/to/dbsnp/GRCh38.p14.ucsc.vcf.gz"
export RECOMB_MAP_DIR="/path/to/plink.GRCh38.map"
export ANNOVAR_DIR="/path/to/annovar"
export ANNOVAR_HUMANDB="${ANNOVAR_DIR}/humandb"
export GNOMAD_DIR="/path/to/gnomad/v4.1"
export KIDNEYOME_PANEL_BED="/path/to/gene_panel.bed"
export SAMPLE_MANIFEST="/path/to/sample_manifest.tsv"
export PHENOTYPE_FILE="/path/to/phenotypes.tsv"
export GRM_PREFIX="${WORK_DIR}/grm/cohort"
export AGE_COVAR="/path/to/qcovar.age.txt"
export SEX_COVAR="/path/to/covar.sex.txt"

export BEAGLE_JAR="/path/to/beagle.jar"
export IBDCLUSTER_JAR="/path/to/ibd-cluster.jar"
export GCTA_BIN="/path/to/gcta64"
export PLINK1_BIN="plink"
export PLINK2_BIN="/path/to/plink2"

export N_THREADS=8
