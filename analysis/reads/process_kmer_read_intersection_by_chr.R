#!/usr/bin/env Rscript
# =============================================================================
# Script: process_kmer_read_intersection_by_chr.R
# Description: Processes k-mer/read intersection data from BED files, computing
#              read-to-kmer distances and cumulative read counts. This is the
#              chromosome-stratified version of process_kmer_read_intersection.R,
#              which splits results by a target chromosome pattern (e.g., chrX)
#              vs rest.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   Rscript process_kmer_read_intersection_by_chr.R "<bed_file> <chr_pattern>"
#   Rscript process_kmer_read_intersection_by_chr.R <bed_file> <chr_pattern>
#
# Arguments:
#   bed_file     - Path to intersecting reads BED file (from bedtools intersect)
#   chr_pattern  - Chromosome pattern to stratify by (default: "chrX")
#
# Input Files:
#   - BED file with columns: chr, start_intersect, end_intersect, read_name,
#     mapq, strand, start_read, end_read, RGB, unknown, read_length, 1,
#     chr_kmer, start_kmer, end_kmer, name_kmer
#
# Output Files:
#   - {bed_file_prefix}.{chr_pattern}.summary.tsv
#     Columns: k, mutations, kmer_start_read_distance, chr_category,
#              individual_sum, cumulative_sum, query_probe_rep
#
# Processing Logic:
#   1. Reads BED file in chunks (100k rows) for memory efficiency
#   2. Parses read names and k-mer identifiers
#   3. For read pairs intersecting the same k-mer, keeps the read closest
#      to the k-mer intersection point
#   4. Computes distances from read start to k-mer position
#   5. Stratifies counts by chromosome category (target chr vs rest)
#   6. Accumulates cumulative sums across k values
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

# Debug example - replace ${CHIRP_PROJECT_DIR} with your project directory:
# args <- '${CHIRP_PROJECT_DIR}human/peaks/current/longest_kmer/intersecting_reads/GSM4563972.longest_kmer.bed chrX'
args <- commandArgs(trailingOnly = TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if (length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if (length(args) >= 1 && length(args) <= 2) {
  # CLI mode: Direct positional arguments
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 1-2 arguments: bed_file [chr_pattern]')
  q(save = "no", status = 1)
}

intersecting_reads_bed_file <- argv[1]
chr_pattern <- ifelse(length(argv) >= 2, argv[2], "chrX")
out_file <- str_replace(intersecting_reads_bed_file, '\\.bed$', qq('.@{chr_pattern}.summary.tsv'))
print(qq('input file: @{intersecting_reads_bed_file}
         output file: @{out_file}
         chr pattern: @{chr_pattern}'))

# -----------------------------------------------------------------------------
# 3. COLUMN DEFINITIONS
# -----------------------------------------------------------------------------

intersect_colnames <- c('chr', 'start_intersect', 'end_intersect', 'read_name', 'rm_mapq', 'strand', 'start_read', 'end_read', 'rm_RGB', 'rm_unknown', 'rm_read_length', 'rm_1', 'rm_chr', 'start_kmer', 'end_kmer', 'name_kmer')

# -----------------------------------------------------------------------------
# 4. CHUNK PROCESSING FUNCTION
# -----------------------------------------------------------------------------

process_chunk <- function(df, pos) {
  df %>%
    select(-contains('rm_')) %>%
    mutate(read_beginning = ifelse(strand == '+', start_read, end_read)) %>%
    separate(read_name, sep = '/', into = c('read_name', 'read_pair_num')) %>%
    separate(name_kmer, sep = '_(?=[012789])', into = c('query_probe_rep', 'k', 'mutations'), remove = TRUE, convert = TRUE)
}

# -----------------------------------------------------------------------------
# 5. MAIN PROCESSING
# -----------------------------------------------------------------------------

read_tsv_chunked(
  intersecting_reads_bed_file,
  DataFrameCallback$new(process_chunk),
  col_names = intersect_colnames,
  chunk_size = 100000,
  progress = T
) %>%
  mutate(
    chr_category = ifelse(str_detect(chr, chr_pattern), chr_pattern, 'rest')
  ) %>%
  group_by(query_probe_rep) %>%
  mutate(group_id = cur_group_id()) %>%
  ungroup %>%
  group_by(query_probe_rep, group_id) %>%
  group_walk(~({
    print(.y$group_id)
    .x %>%
      group_by(read_name, mutations, k) %>% # grouping according to the read and the kmer it intersects (a single read can intersect with more than one kmer)
      mutate(
        start_read_all = min(start_read), # returns absolute start for read pairs (where read pairs listed)
        end_read_all = max(end_read), # returns absolute end for read pairs (where both reads are listed)
        kmer_intersect_read_distance = case_when( # distance between read beginning and the kmer intersection
          strand == '+' ~ start_intersect - read_beginning,
          strand == '-' ~ read_beginning - end_intersect
        )
      ) %>%
      # in cases where read pairs intersect with the kmer, the read whose end is nearest to the beginning of the read is kept
      # the start and end of the read is then redefined according to the absolute start and end
      slice_min(order_by = kmer_intersect_read_distance, n = 1, with_ties = T) %>%
      ungroup %>%
      mutate(
        start_read = start_read_all,
        end_read = end_read_all,
        read_length = end_read - start_read
      ) %>%
      mutate(
        kmer_start_read_distance = case_when( # distance between read beginning and the kmer start/end
          strand == '+' ~ start_kmer - read_beginning,
          strand == '-' ~ read_beginning - end_kmer
        )
      ) %>%
      count(k, mutations, kmer_start_read_distance, chr_category, name = 'individual_sum') %>% # counting the number of reads per k and per kmer start position relative to read
      arrange(chr_category, kmer_start_read_distance, desc(k), mutations) %>%
      group_by(chr_category, kmer_start_read_distance, mutations) %>%
      mutate(
        cumulative_sum = cumsum(individual_sum),
        query_probe_rep = .y$query_probe_rep
      ) %>%
      {if(.y$group_id == 1) write_tsv(., file = out_file, col_names = T, append = F) else write_tsv(., file = out_file, col_names = F, append = T)}
    print(qq('finished @{.y$group_id}: @{.y$query_probe_rep}'))
  }))

print(qq('@{out_file} created!'))
