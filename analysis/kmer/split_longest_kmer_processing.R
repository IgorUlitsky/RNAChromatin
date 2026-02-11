#!/usr/bin/env Rscript
# =============================================================================
# Script: split_longest_kmer_processing.R
# Description: Processes a single split chunk of interlaced k-mer count data
#              to find the longest matching k-mer for each peak. This script
#              is called by split_longest_kmer.sh for parallel processing of
#              large peak sets.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   Rscript split_longest_kmer_processing.R "<filepath> <k_min> <k_max>"
#
# Arguments (space-separated in single string):
#   filepath - Path to split interlaced k-mer count file
#   k_min    - Minimum k-mer length (e.g., 7)
#   k_max    - Maximum k-mer length (e.g., 20)
#
# Input Files:
#   - Split interlaced file: longest_kmer/{sample}.kcounts.{muts}muts.interlaced.{chunk}.txt
#   - Header file: longest_kmer/{sample}.header.txt
#
# Output Files:
#   - Summary TSV: longest_kmer/summary/{sample}.kcounts.{muts}muts.interlaced.summary.{chunk}.txt
#   - BED file: longest_kmer/bed/{sample}.kcounts.{muts}muts.interlaced.{chunk}.bed
#   - Position RDS: longest_kmer/positions/{sample}.kcounts.{muts}muts.interlaced.positions.{chunk}.RDS
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong, purrr, furrr
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LIBRARY LOADING
# -----------------------------------------------------------------------------

library(stringr)
library(tidyr)
library(dplyr)
library(magrittr)
library(readr)
library(GetoptLong)
library(purrr)

# -----------------------------------------------------------------------------
# 2. FUNCTION DEFINITIONS
# -----------------------------------------------------------------------------

#' Process a chunk of interlaced k-mer count data
#'
#' For each peak sequence, finds the longest k-mer (highest k value) that has
#' at least one hit from any probe.
#'
#' @param chunk Data frame chunk from read_tsv_chunked
#' @param pos Position in file (for chunked reading)
#' @param sample_name Sample identifier
#' @param k_min Minimum k-mer length
#' @param k_max Maximum k-mer length
#' @param mutations Mutation tolerance value
#' @return Tibble with longest k-mer info per peak and probe
process_chunk_lk <- function(chunk, pos, sample_name, k_min, k_max, mutations) {
  chunk %>%
    group_by(Seq) %>%
    mutate(k = k_min:k_max) %>%
    ungroup() %>%
    pivot_longer(
      cols = -c(k, Seq, Length),
      names_to = c('query_probe_rep', '.value'),
      names_pattern = '(.*) (.*)'
    ) %>%
    mutate(counts = as.numeric(counts)) %>%
    group_by(Seq, query_probe_rep) %>%
    # Ensure (Seq, query_probe_rep, k = k_min-1) exists
    complete(k = (k_min - 1):k_max) %>%
    filter(counts != 0 | is.na(counts)) %>%
    slice_max(order_by = k, n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    filter(!is.na(query_probe_rep)) %>%
    mutate(
      sample = sample_name,
      mutations = mutations
    )
}

# -----------------------------------------------------------------------------
# 3. ARGUMENT PARSING
# -----------------------------------------------------------------------------

# Debug examples (commented out):
# arg_temp <- '/path/to/chirp/human/peaks/test/longest_kmer/GSM4947065.kcounts.1muts.interlaced.02.txt 7 20'
# argv <- unlist(str_split(string = arg_temp, pattern = ' '))

print(commandArgs(trailingOnly = TRUE))
args <- commandArgs(trailingOnly = TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if (length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if (length(args) == 3) {
  # CLI mode: Direct positional arguments
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 3 arguments')
  q(save = "no", status = 1)
}

print(argv)
filepath <- argv[1]
k_min <- as.integer(argv[2])
k_max <- as.integer(argv[3])

print(qq('file: @{filepath} | k range: @{k_min}:@{k_max}'))

# -----------------------------------------------------------------------------
# 4. CONFIGURATION / DERIVED PATHS
# -----------------------------------------------------------------------------

# Extract sample name and mutation level from filename
sample_name <- str_extract(basename(filepath), '.*(?=\\.kcounts)')
muts <- as.numeric(str_extract(basename(filepath), '\\d+(?=muts)'))

# Define output paths
output_dir <- dirname(filepath)
output_bed <- str_replace(basename(filepath), '\\.txt$', '.bed')
output_summary <- str_replace(basename(filepath), 'interlaced', 'interlaced.summary')
output_rds <- str_replace(basename(filepath), 'interlaced', 'interlaced.positions') %>%
  str_replace('\\.txt$', '.RDS')

# Create output directories
dir.create(path = qq('@{output_dir}/summary/'), recursive = TRUE, showWarnings = FALSE)
dir.create(path = qq('@{output_dir}/bed/'), recursive = TRUE, showWarnings = FALSE)
dir.create(path = qq('@{output_dir}/positions/'), recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# 5. MAIN PROCESSING
# -----------------------------------------------------------------------------

# Read column names from header file
file_colnames <- colnames(read_tsv(qq('@{output_dir}/@{sample_name}.header.txt'), col_types = cols()))

# Process split longest k-mer file in chunks
lk_table <- read_tsv_chunked(
  file = filepath,
  col_names = file_colnames,
  col_types = cols(.default = 'character'),
  callback = DataFrameCallback$new(function(chunk, pos) {
    process_chunk_lk(chunk, pos, sample_name, k_min, k_max, muts)
  }),
  chunk_size = 1400,
  show_col_types = FALSE,
  progress = TRUE
)

print('processed longest kmer input file!')

# Check if any probes are even/odd pairs
any_paired_probes <- any(str_detect(unique(lk_table$query_probe_rep), 'even|odd'))

message('proceeding to write output files...')

# -----------------------------------------------------------------------------
# 6. OUTPUT GENERATION
# -----------------------------------------------------------------------------

# Write split summary table for even/odd probe sets
if (any_paired_probes) {
  lk_table %>%
    mutate(
      type = ifelse(str_detect(query_probe_rep, pattern = 'shuffle'), 'shuffle', 'non-shuffle'),
      query_probe = ifelse(type == 'shuffle', str_replace(string = query_probe_rep, pattern = '\\.shuffle\\..*', ''), query_probe_rep),
      shuffle_rep = as.numeric(str_extract(query_probe_rep, pattern = '\\d+$')),
      probe_target = str_extract(query_probe_rep, pattern = '.*?(?=\\.)'),
      probe_level = str_extract(query_probe_rep, pattern = '(?<=\\.).*?(?=\\s|$|\\.)')
    ) %>%
    filter(str_detect(probe_level, 'even|odd')) %>%
    distinct() %>%
    pivot_wider(id_cols = c(Seq, probe_target, type, shuffle_rep), names_from = probe_level, values_from = k) %>%
    count(probe_target, type, shuffle_rep, even, odd) %>%
    complete(probe_target, shuffle_rep, even = (k_min - 1):k_max, odd = (k_min - 1):k_max) %>%
    mutate(
      type = ifelse(is.na(shuffle_rep), 'non-shuffle', 'shuffle'),
      shuffle_rep = ifelse(is.na(shuffle_rep), 'non-shuffle', qq('shuffle @{shuffle_rep}', collapse = FALSE)),
      shuffle_rep = factor(shuffle_rep, levels = c("non-shuffle", paste0("shuffle ", 1:10))),
      mutations = muts
    ) %>%
    write_tsv(file = qq('@{output_dir}/summary/@{output_summary}'), col_names = TRUE)
}

print(qq('longest kmer summary file saved to @{output_dir}/summary/@{output_summary}'))

# Write split BED file of longest k-mer positions
lk_table %>%
  filter(k != 6) %>%
  separate(Seq, into = c('chr', 'start', 'end'), sep = ':|-', convert = TRUE) %>%
  arrange(query_probe_rep, desc(k)) %>%
  separate_rows(positions, sep = ', ', convert = TRUE) %>%
  mutate(
    start = start + positions,
    end = start + k,
    name = qq('@{query_probe_rep}_@{k}_@{mutations}', collapse = FALSE)
  ) %>%
  select(chr, start, end, name) %>%
  write_tsv(file = qq('@{output_dir}/bed/@{output_bed}'), col_names = FALSE)

print(qq('longest kmer bed file saved to @{output_dir}/bed/@{output_bed}'))

# Write RDS position file for k-mer analysis
lk_table %>%
  filter(k != 6) %>%
  separate(Seq, into = c('chr', 'start', 'end'), sep = ':|-', convert = TRUE) %>%
  mutate(
    Length = end - start,
    hits_count = map_int(str_split(positions, ', '), length)
  ) %>%
  rowwise() %>%
  mutate(
    Length = str_c(rep(Length, times = hits_count), collapse = ', '),
    k = str_c(rep(k, times = hits_count), collapse = ', ')
  ) %>%
  group_by(sample, mutations, query_probe_rep) %>%
  summarise(
    Length = str_c(Length, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    k = str_c(k, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    positions = str_c(positions, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    .groups = 'drop'
  ) %>%
  mutate(
    relative_position_list = furrr::future_map2(positions, Length, ~ .x / .y),
    center_distance_list = furrr::future_map2(positions, Length, ~ abs(.x - (.y / 2)))
  ) %>%
  relocate(Length, .after = 'query_probe_rep') %>%
  saveRDS(., file = qq('@{output_dir}/positions/@{output_rds}'))

print(qq('longest kmer position table saved to @{output_dir}/positions/@{output_rds}'))
print('finished!')
