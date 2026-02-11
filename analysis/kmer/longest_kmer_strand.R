#!/usr/bin/env Rscript
# =============================================================================
# Script: longest_kmer_strand.R
# Description: Determines the strand orientation of longest k-mer matches by
#              comparing genomic k-mer sequences against probe sequences. For
#              zero-mutation cases, uses exact matching via join. For non-zero
#              mutations, computes Hamming distances to find the best probe match
#              and infers strand from whether the match is sense or antisense.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript longest_kmer_strand.R "<input_file_path> <gse> <k_min> <k_max>"
#
# Arguments (space-separated in single string):
#   input_file_path  - Path to longest k-mer FASTA file
#   gse              - GEO series accession (e.g., GSE162221)
#   k_min            - Minimum k-mer length (e.g., 7)
#   k_max            - Maximum k-mer length (e.g., 20)
#
# Input Files:
#   - Longest k-mer FASTA: {peaks}/longest_kmer/fasta/{sample}.fa
#   - Probe FASTA: {species}/probes/{gse}.{probe_target}.{level}.probes[.shuffle.N].fa
#
# Output Files:
#   - Strand-sorted BED: {peaks}/longest_kmer/bed/{sample}.strand_sort.bed
#     6-column BED format (chr, start, end, name, score, strand)
#
# Dependencies: Biostrings, readr, magrittr, tidyr, stringr, tibble, dplyr,
#               purrr, GetoptLong
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LIBRARY LOADING
# -----------------------------------------------------------------------------

library(Biostrings)
library(readr)
library(magrittr)
library(tidyr)
library(stringr)
library(tibble)
library(dplyr)
library(purrr)
library(GetoptLong)

# -----------------------------------------------------------------------------
# 2. HELPER FUNCTIONS
# -----------------------------------------------------------------------------

# Function to calculate Hamming distance between two DNA sequences
hamming_distance <- function(seq1, seq2) {
  sum(charToRaw(seq1) != charToRaw(seq2))
}

# Adapted from the ecolitk Bioconductor package by Laurent Gautier.
# Original package: https://bioconductor.org/packages/ecolitk
# License: GPL (>= 2)
wstringapply <- function(x, SIZE, SLIDE, FUN, ...) {
  n <- (nchar(x) - SIZE + 1) %/% SLIDE
  res <- vector("list", length = n)
  for (i in seq(0, n-1, length=n)) {
    w.x <- substring(x, i * SLIDE + 1, i * SLIDE + SIZE)
    res[[i+1]] <- FUN(w.x, ...)
  }
  return(res)
}

# -----------------------------------------------------------------------------
# 3. ARGUMENT PARSING
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly=TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if(length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if(length(args) == 4) {
  # CLI mode: Direct positional arguments
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 4 arguments')
  q(save = "no", status = 1)
}
print(argv)

input_file_path <- argv[1]
gse <- argv[2]
k_min <- as.integer(argv[3])
k_max <- as.integer(argv[4])
sample_probe_name_split <- basename(input_file_path) %>% str_replace('\\.fa', '') %>% str_split('\\.') %>% unlist
probe_target <- sample_probe_name_split[2]
probe_level <- sample_probe_name_split[3]
mutations <- str_extract(sample_probe_name_split[length(sample_probe_name_split)], '^\\d')

if(any(sample_probe_name_split == 'shuffle')){
  shuffle_rep <<- qq('@{sample_probe_name_split[length(sample_probe_name_split)-2]}.@{sample_probe_name_split[length(sample_probe_name_split)-1]}')
  probe_level_shuffle_rep <<- qq('@{probe_target}.@{probe_level}.@{shuffle_rep}')
  probe_basename <<- qq('@{gse}.@{probe_target}.@{probe_level}.probes.@{shuffle_rep}.fa')
} else {
  probe_level_shuffle_rep <<- qq('@{probe_target}.@{probe_level}')
  probe_basename <<- qq('@{gse}.@{probe_target}.@{probe_level}.probes.fa')
  print(probe_basename)
}

# -----------------------------------------------------------------------------
# 4. READ AND PROCESS FASTA FILES
# -----------------------------------------------------------------------------

# Define output file
output_file <- str_replace(input_file_path, '/fasta/', '/bed/') %>%
  str_replace(., '\\.fa$', '.strand_sort.bed')

# Read and process longest kmer fasta file
lk_fasta <- readDNAStringSet(input_file_path)

lk_fasta_table <- tibble(
  sequence = as.character(lk_fasta),
  name = names(lk_fasta),
  width = width(lk_fasta)
  ) %>%
  group_by(sequence, width) %>%
  summarise(
    names = list(name),
    .groups = "drop"
  )

# Read and process probe fasta file
probe_fasta_file <- readDNAStringSet(qq('@{str_extract(getwd(), ".*(?=/peaks)")}/probes/@{probe_basename}'))

# Generate all kmers across all k_lengths
k_lengths <- k_min:k_max
probe_fasta_table <- bind_rows(lapply(k_lengths, function(k) {
  probe_fasta_list <- lapply(as.character(probe_fasta_file), wstringapply, k, 1, str_sub)
  bind_rows(lapply(seq_along(probe_fasta_list), function(i) {
    tibble(
      sequence = unlist(probe_fasta_list[[i]]),
      probe_target_level = names(probe_fasta_file)[i],
      seq_num = seq_along(probe_fasta_list[[i]]),
      width = k
    )
  }))
})) %>%
  mutate(
    probe_target_level_frag = qq('@{probe_target_level}.window@{seq_num}.k@{width}', collapse = F)
  )

# -----------------------------------------------------------------------------
# 5. STRAND DETERMINATION AND OUTPUT
# -----------------------------------------------------------------------------

if(mutations == 0){
  # Zero mutations: exact match via left join determines strand
  left_join(lk_fasta_table, probe_fasta_table, by = c('sequence', 'width')) %>%
    mutate(strand = ifelse(is.na(probe_target_level), '+', '-')) %>%
    unnest(names) %>%
    separate(names, into = c('chr', 'start', 'end'), sep = '[:-]', remove = FALSE, convert = T) %>%
    mutate(
      start = start,
      end = end,
      score = '.',
      name = qq('@{probe_level_shuffle_rep}', collapse = F)
    ) %>%
    select(chr, start, end, name, score, strand) %>%
    arrange(chr, start) %>%
    write_tsv(output_file, col_names = F)
} else {
  # Non-zero mutations: use Hamming distance to determine strand
  print('processing longest kmer strand with mutations tolerance')

  lk_hamming_table <<- left_join(
    distinct(lk_fasta_table, sequence, width) %>% dplyr::rename('lk_sequence' = 'sequence'),
    distinct(probe_fasta_table, sequence, width, probe_target_level_frag) %>% dplyr::rename('probe_sequence' = 'sequence'),
    by = 'width', relationship = 'many-to-many'
    ) %>%
    rowwise %>%
    mutate(hamming = hamming_distance(probe_sequence, lk_sequence)) %>%
    ungroup %>%
    group_by(lk_sequence) %>%
    # Per kmer sequence keep only the minimal hamming distance match
    slice_min(order_by = hamming, n = 1, with_ties = FALSE) %>%
    ungroup %>%
    # Strand based on whether mutation tolerance equals hamming distance
    mutate(
      strand = ifelse(hamming == mutations, '-', '+')
    ) %>%
    select(lk_sequence, width, strand, probe_target_level_frag) %>%
    dplyr::rename('sequence' = 'lk_sequence')

  left_join(lk_fasta_table, lk_hamming_table %>% select(-width), by = c('sequence')) %>%
    unnest(names) %>%
    separate(names, into = c('chr', 'start', 'end'), sep = '[:-]', remove = FALSE, convert = T) %>%
    mutate(
      start = start,
      end = end,
      score = '.',
      name = qq('@{probe_level_shuffle_rep}', collapse = F)
      ) %>%
    select(chr, start, end, name, score, strand) %>%
    arrange(chr, start) %>%
    write_tsv(output_file, col_names = F)
  }

print('completed!')
