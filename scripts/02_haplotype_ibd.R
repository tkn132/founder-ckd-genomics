#!/usr/bin/env Rscript
# haplotype IBD segment processing
# TODO: placeholder logic, pending a corrected version — do not use as-is

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
chr <- as.integer(args[1])

ibd <- read.table(paste0("ibdclust/chr", chr, ".ibdclust"),
                   header = TRUE, check.names = FALSE)

ibd_long <- ibd %>%
  pivot_longer(cols = -(CHROM:CM), names_to = "person_id", values_to = "haplotypes") %>%
  separate(haplotypes, into = c("hap1", "hap2"), sep = "\\|", convert = TRUE) %>%
  pivot_longer(cols = c(hap1, hap2), names_to = "hap_type", values_to = "hap_label")

ibd_groups <- ibd_long %>%
  group_by(CHROM, POS, hap_label) %>%
  summarise(individuals = paste(person_id, collapse = ","), .groups = "drop")

ibd_shared <- ibd_groups %>%
  filter(lengths(strsplit(individuals, ",")) > 1)

ibd_segments <- ibd_shared %>%
  arrange(CHROM, hap_label, POS) %>%
  group_by(CHROM, hap_label, individuals) %>%
  mutate(run_id = rleid(individuals)) %>%
  group_by(CHROM, hap_label, individuals, run_id) %>%
  summarise(
    start_pos     = min(POS),
    end_pos       = max(POS),
    n_sites       = n(),
    n_individuals = length(strsplit(individuals[1], ",")[[1]]),
    .groups = "drop"
  )

write.table(ibd_segments, paste0("ibdclust/chr", chr, ".ibdclust.processed.txt"),
            row.names = FALSE, quote = FALSE, sep = "\t")
