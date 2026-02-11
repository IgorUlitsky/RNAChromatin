#!/usr/bin/env Rscript
# =============================================================================
# Script: longest_kmer_processing.R
# Description: Identifies the longest matching k-mer from probe sequences for
#              each peak. This analysis helps determine the maximum probe-derived
#              sequence match found in ChIRP/RAP peaks, which can indicate
#              the strength and specificity of RNA-chromatin interactions.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript longest_kmer_processing.R <work_directory> <peak_directory> <sample> <probe_target> \
#                                     <k_min> <k_max> <mutations>
#
# Arguments:
#   work_directory     - Base working directory (e.g., /path/to/chirp/human/)
#   peak_directory     - Peak directory type: 'current', 'published', or 'pairs'
#   sample      - Sample identifier (e.g., GSM4947063)
#   probeTarget - Target gene name (e.g., GSE162221.HEK293.ANRIL.1)
#   kMin        - Minimum k-mer length to consider (e.g., 7)
#   kMax        - Maximum k-mer length to consider (e.g., 20)
#   mutations   - Comma-separated mutation tolerances (e.g., "0,1")
#
# Input Files:
#   - K-mer count files: {work_directory}peaks/{peak_directory}/kmer/{sample}.kcounts.{k}.txt
#   - For mutation tolerance > 0: {sample}.kcounts.{k}.{mut}muts.txt
#
# Output Files:
#   - Summary table: longest_kmer/summary/{sample}.longest_kmer.summary.txt
#     Contains count distributions of even/odd longest k-mer combinations
#   - BED file: longest_kmer/bed/{sample}.longest_kmer.bed
#     Genomic coordinates of longest k-mer matches
#   - Position RDS: longest_kmer/positions/{sample}.longest_kmer.positions.RDS
#     Detailed position data for downstream analysis
#
# Algorithm:
#   1. For each mutation tolerance level:
#      a. Interlace k-mer count files across all k values
#      b. Process in chunks to find longest k-mer with hits for each peak
#   2. Generate summary of even/odd probe k-mer length distributions
#   3. Create BED file with genomic coordinates of k-mer matches
#   4. Calculate relative positions within peaks for visualization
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
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

# Debug example (commented out) - replace ${CHIRP_PROJECT_DIR} with your project directory:
# arg_temp <- '${CHIRP_PROJECT_DIR}human/ current GSM4947063 GSE162221.HEK293.ANRIL.1 7 20 0,1'
# argv <- unlist(str_split(string = arg_temp, pattern = ' '))

args <- commandArgs(trailingOnly=TRUE)

if(length(args) == 1 & length(unlist(str_split(string = args[1], pattern = ' '))) == 7){
  print('single argument string, splitting to assign argument variables')
  argv <- unlist(str_split(string = args[1], pattern = ' '))
  print(argv)
  work_directory <- argv[1]
  peak_directory <- argv[2]
  sample <- argv[3]
  probe_target <- argv[4]
  k_min <- as.integer(argv[5])
  k_max <- as.integer(argv[6])
  mutations <- as.integer(unlist(str_split(argv[7], ',')))
} else if(length(args) == 7) {
  print('argument input already split, assigning arguments to variables')
  work_directory <- args[1]
  peak_directory <- args[2]
  sample <- args[3]
  probe_target <- args[4]
  k_min <- as.integer(args[5])
  k_max <- as.integer(args[6])
  mutations <- as.integer(unlist(str_split(args[7], ',')))
} else {
  print('improper argument input')
  q(save = "no", status = 1)
}

# -----------------------------------------------------------------------------
# 3. CONFIGURATION / DIRECTORY SETUP
# -----------------------------------------------------------------------------

# Create output directories for results
dir.create(path = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/summary/'), recursive = T, showWarnings = F)
dir.create(path = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/bed/'), recursive = T, showWarnings = F)
dir.create(path = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/positions/'), recursive = T, showWarnings = F)

# -----------------------------------------------------------------------------
# 4. FUNCTION DEFINITIONS
# -----------------------------------------------------------------------------

#' Process a chunk of interlaced k-mer count data
#'
#' For each peak sequence, finds the longest k-mer (highest k value) that has
#' at least one hit from any probe. This is done by:
#' 1. Expanding k values across the chunk
#' 2. Pivoting to get probe-specific counts
#' 3. For each (Seq, probe) combination, keeping only the longest k with hits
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
      cols = -c(k, Seq),
      names_to = c('query_probe_rep', '.value'),
      names_pattern = '(.*) (.*)'
    ) %>%
    mutate(counts = as.numeric(counts)) %>%
    group_by(Seq, query_probe_rep) %>%
    # Ensure (Seq, query_probe_rep, k = k_min-1) exists
    complete(k = (k_min-1):k_max) %>%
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
# 5. MAIN PROCESSING
# -----------------------------------------------------------------------------

# Initialize empty tibbles to accumulate results across mutation levels
lk_summary_table <<- tibble()  # Summary statistics for paired probes
lk_table <<- tibble()          # Full longest k-mer data per peak

# Process each mutation tolerance level
# For each level, interlace k-mer count files and find longest matches
expand_grid(sample, mutations, k = k_min:k_max) %>%
  rowwise %>%
  mutate(
    # files to be be interlaced
    file_path = qq('@{work_directory}/peaks/@{peak_directory}/kmer/@{sample}.kcounts.@{k}@{switch(EXPR = mutations+1, NULL, str_c(".", mutations, "muts"))}.txt'),
    # interlaced file path
    interlaced_file = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/@{sample}.kcounts.@{mutations}muts.interlaced.txt')
  ) %>%
  ungroup %>%
  group_by(mutations) %>%
  group_walk(~({
    # creating interlaced kcount file across sample per given mutation
    concatenated_files <- str_c(.x$file_path, collapse = ' ')
    # interlacing files
    system(qq("paste -d '\n' @{concatenated_files} | tail -n +14 > @{unique(.x$interlaced_file)}"), wait = T)
    print(qq('interlaced file created: @{unique(.$interlaced_file)}'))

    lk_table_temp <<- read_tsv_chunked(
      file = unique(.x$interlaced_file),
      col_types = cols(.default = 'character'),
      callback = DataFrameCallback$new(function(chunk, pos) process_chunk_lk(chunk, pos, unique(.x$sample), k_min, k_max, .y$mutations)),
      chunk_size = 21000,
      show_col_types = F,
      progress = T
    )

    print('here')

    lk_table <<- bind_rows(lk_table, lk_table_temp)

    # deleting interlaced kcount file
    system(qq("rm -f @{unique(.x$interlaced_file)}"), wait = T)
    any_paired_probes <<- any(str_detect(unique(lk_table$query_probe_rep), 'even|odd'))
    if(any_paired_probes){
      lk_summary_table_temp <<- lk_table_temp %>%
        mutate(
          type = ifelse(str_detect(query_probe_rep, pattern = 'shuffle'), 'shuffle', 'non-shuffle'),
          query_probe = ifelse(type == 'shuffle', str_replace(string = query_probe_rep, pattern = '\\.shuffle\\..*', ''), query_probe_rep),
          shuffle_rep = as.numeric(str_extract(query_probe_rep, pattern = '\\d+$')),
          probe_target = str_extract(query_probe_rep, pattern = '.*?(?=\\.)'), # extracting the probe_target
          probe_level = str_extract(query_probe_rep, pattern = '(?<=\\.).*?(?=\\s|$|\\.)') # extracting the probe level (even|odd|single)
        ) %>%
        filter(str_detect(probe_level, 'even|odd')) %>% # keeping only even and odd level probes, as single probes cannot be plotted this way
        distinct() %>%
        pivot_wider(id_cols = c(Seq, probe_target, type, shuffle_rep), names_from = probe_level, values_from = k) %>%
        count(probe_target, type, shuffle_rep, even, odd) %>% # counting even-odd longest kmer combinations
        complete(probe_target, shuffle_rep, even = (k_min-1):k_max, odd = (k_min-1):k_max) %>%
        mutate(
          type = ifelse(is.na(shuffle_rep), 'non-shuffle', 'shuffle'),
          shuffle_rep = ifelse(is.na(shuffle_rep), 'non-shuffle', qq('shuffle @{shuffle_rep}', collapse = F)),
          shuffle_rep = factor(shuffle_rep, levels = c("non-shuffle", paste0("shuffle ", 1:10)))
        ) %>%
        group_by(probe_target, type, shuffle_rep) %>%
        mutate(
          pct = 100*n/sum(n),
          mutations = .y$mutations
        )
      lk_summary_table <<- bind_rows(lk_summary_table, lk_summary_table_temp)
    }
  })
  )

# -----------------------------------------------------------------------------
# 6. OUTPUT GENERATION
# -----------------------------------------------------------------------------

# Save longest k-mer summary (only for paired even/odd probes)
# This summary shows the distribution of longest k-mer lengths for each
# even/odd combination, useful for assessing probe pair agreement
if(any_paired_probes){
  write_tsv(lk_summary_table, file = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/summary/@{sample}.longest_kmer.summary.txt'), col_names = T)
  print(qq('longest kmer summary table saved to: @{work_directory}/peaks/@{peak_directory}/longest_kmer/summary/@{sample}.longest_kmer.summary.txt'))
} else {
  print(qq('no paired level probes detected (even or odds)'))
}

# Generate BED file with genomic coordinates of longest k-mer matches
# Filter out minimum k (k=6) as these are likely noise
# Convert positions to genomic coordinates for visualization in genome browsers
lk_table %>%
  filter(k != 6) %>%
  separate(Seq, into = c('chr', 'start', 'end'), sep = ':|-', convert = T) %>%
  arrange(query_probe_rep, desc(k)) %>%
  separate_rows(positions, sep = ', ', convert = T) %>%
  mutate(
    start = start + positions,
    end = start + k,
    name = qq('@{query_probe_rep}_@{k}_@{mutations}', collapse = F)
  ) %>%
  select(chr,start, end, name) %>%
  write_tsv(file = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/bed/@{sample}.longest_kmer.bed'), col_names = F)

print(qq('longest kmer bed file saved to @{work_directory}/peaks/@{peak_directory}/longest_kmer/bed/@{sample}.longest_kmer.bed'))


# Generate position table for downstream visualization
# Contains relative positions (0-1 scale) and distances from peak centers
# Used by k-mer analysis scripts for position density plots
lk_table <- lk_table %>%
  filter(k != 6, str_detect(query_probe_rep, probe_target)) %>%
  separate(Seq, into = c('chr', 'start', 'end'), sep = ':|-', convert = T) %>%
  mutate(
    length = end-start,
    hits_count = map_int(str_split(positions, ', '), length)
  ) %>%
  rowwise() %>%
  mutate(
    length = str_c(rep(length, times = hits_count), collapse = ', '),
    k = str_c(rep(k, times = hits_count), collapse = ', ')
  ) %>%
  group_by(sample, mutations, query_probe_rep) %>%
  summarise(
    length = str_c(length, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    k = str_c(k, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    positions = str_c(positions, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
    .groups = 'drop'
  ) %>%
  mutate(
    # Shift to midpoint: Start + (k / 2)
    # Using current_k ensures it works for k=16, k=20, etc.
    midpoint_positions = map(positions, ~ .x + (current_k / 2)),
    
    # Use midpoint_positions for calculations
    relative_position_list = furrr::future_map2(midpoint_positions, Length, ~ .x / .y),
    center_distance_list = furrr::future_map2(midpoint_positions, Length, ~ abs(.x - (.y / 2)))
  ) %>%
  relocate(length, .after = 'query_probe_rep') %>%
  saveRDS(., file = qq('@{work_directory}/peaks/@{peak_directory}/longest_kmer/positions/@{sample}.longest_kmer.positions.RDS'))

print(qq('longest kmer position table saved to @{work_directory}/peaks/@{peak_directory}/longest_kmer/positions/@{sample}.longest_kmer.positions.RDS'))
print('finished!')