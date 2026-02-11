#!/usr/bin/env Rscript
# =============================================================================
# Script: process_kmer_read_intersection.R
# Description: Processes BED files of reads intersecting with k-mer positions.
#              For each intersecting read, computes the distance between the
#              read start and the k-mer position, then summarises read counts
#              by k-mer length, mutation tolerance, and distance. Outputs a
#              cumulative summary table per query probe replicate.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript process_kmer_read_intersection.R "<intersecting_reads_bed_file>"
#
# Arguments:
#   intersecting_reads_bed_file  - Path to BED file of reads intersecting k-mers
#
# Input Files:
#   - Intersecting reads BED: Output from bedtools intersect of BAM and k-mer BED
#
# Output Files:
#   - Summary TSV: {input_basename}.summary.tsv
#     Columns: k, mutations, kmer_start_read_distance, individual_sum,
#              cumulative_sum, query_probe_rep
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong, purrr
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

args <- commandArgs(trailingOnly=TRUE)

# Handle both LSF (quoted string) and CLI (direct argument) modes
if(length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if(length(args) == 1) {
  # CLI mode: Direct positional argument
  print('CLI mode: using direct argument')
  argv <- args
} else {
  print('improper argument input - expected 1 argument')
  q(save = "no", status = 1)
}

intersecting_reads_bed_file <- argv[1]
out_file <- str_replace(intersecting_reads_bed_file, '\\.bed$', '.summary.tsv')
print(qq('input file: @{intersecting_reads_bed_file}
         output file: @{out_file}'))

# -----------------------------------------------------------------------------
# 3. CHUNK PROCESSING FUNCTION
# -----------------------------------------------------------------------------

intersect_colnames <- c('chr', 'start_intersect', 'end_intersect', 'read_name', 'rm_mapq', 'strand', 'start_read', 'end_read', 'rm_RGB', 'rm_unknown','rm_read_length', 'rm_1', 'rm_chr', 'start_kmer', 'end_kmer', 'name_kmer')

process_chunk <- function(df, pos) {
  df %>%
    select(-contains('rm_')) %>%
    mutate(read_beginning = ifelse(strand == '+', start_read, end_read)) %>%
    separate(read_name, sep = '/', into = c('read_name', 'read_pair_num')) %>%
    separate(name_kmer, sep = '_(?=[012789])', into = c('query_probe_rep', 'k', 'mutations'), remove = TRUE, convert = TRUE)
}

# -----------------------------------------------------------------------------
# 4. MAIN PROCESSING
# -----------------------------------------------------------------------------

read_tsv_chunked(
  intersecting_reads_bed_file,
  DataFrameCallback$new(process_chunk),
  col_names = intersect_colnames,
  chunk_size = 100000,
  progress = T
) %>%
  group_by(query_probe_rep) %>%
  mutate(group_id = cur_group_id()) %>%
  ungroup %>%
  group_by(query_probe_rep, group_id) %>%
  group_walk(~({
    print(.y$group_id)
    .x %>%
      group_by(read_name, mutations, k) %>%
      mutate(
        start_read_all = min(start_read),
        end_read_all = max(end_read),
        kmer_intersect_read_distance = case_when(
          strand == '+' ~ start_intersect-read_beginning,
          strand == '-' ~ read_beginning-end_intersect
        )
      ) %>%
      # Keep read whose end is nearest to the beginning for read pairs
      slice_min(order_by = kmer_intersect_read_distance, n = 1, with_ties = T) %>%
      ungroup %>%
      mutate(
        start_read = start_read_all,
        end_read = end_read_all,
        read_length = end_read-start_read
      ) %>%
      mutate(
        kmer_start_read_distance = case_when(
          strand == '+' ~ start_kmer-read_beginning,
          strand == '-' ~ read_beginning-end_kmer
        )
      ) %>%
      count(k, mutations, kmer_start_read_distance, name = 'individual_sum') %>%
      arrange(kmer_start_read_distance, desc(k), mutations) %>%
      group_by(kmer_start_read_distance, mutations) %>%
      mutate(
        cumulative_sum = cumsum(individual_sum),
        query_probe_rep = .y$query_probe_rep
      ) %>%
      {if(.y$group_id == 1) write_tsv(., file = out_file, col_names = T, append = F) else write_tsv(., file = out_file, col_names = F, append = T)}
    print(qq('finished @{.y$group_id}: @{.y$query_probe_rep}'))
  }))

print(qq('@{out_file} created!'))
