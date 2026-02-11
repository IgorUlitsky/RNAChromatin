#!/usr/bin/env Rscript
# =============================================================================
# Script: kmer_goi_hits_analysis.R
# Description: Analyzes k-mer hits within genes of interest (GOI) for
#              RNA-chromatin peak data. For each k-mer length and mutation
#              tolerance, computes the ratio of k-mer hits falling within
#              GOI regions vs total hits, using GenomicRanges overlap detection.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript kmer_goi_hits_analysis.R "<input_file_path> <work_directory> <plot_directory> \
#                                      <target_transcript> <sample_name> <k_min> <k_max> <mutations>"
#
# Arguments (space-separated in single string):
#   input_file_path    - Path to input TSV file with sample metadata
#   work_directory     - Base working directory (e.g., /path/to/chirp/)
#   plot_directory     - Directory to save output plots
#   target_transcript  - Target transcript name (e.g., NEAT1)
#   sample_name        - Sample name identifier (e.g., GSE162221.HEK293.ANRIL.1)
#   k_min              - Minimum k-mer length (e.g., 7)
#   k_max              - Maximum k-mer length (e.g., 20)
#   mutations          - Comma-separated mutation tolerances (e.g., "0,1")
#
# Input Files:
#   - Input TSV: Contains sample, species, peak_directory, sample_type columns
#   - K-mer count files: {workDir}/{species}/peaks/{peakDir}/kmer/*.kcounts.*.txt
#   - GOI BED file: {workDir}/{species}/transcripts/{target_transcript}.bed
#
# Output Files:
#   - Count table: {plotDir}/count/{sampleName}_counts.txt
#     Contains per-probe k-mer hit counts with GOI intersection ratios
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong,
#               ggplot2, hrbrthemes, purrr, GenomicRanges, IRanges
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
library(ggplot2)
library(hrbrthemes)
library(purrr)
library(GenomicRanges)
library(IRanges)

# -----------------------------------------------------------------------------
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly=TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if(length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if(length(args) == 8) {
  # CLI mode: Direct positional arguments
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 8 arguments')
  q(save = "no", status = 1)
}
print(argv)

input_file_path <- argv[1]
work_directory <- argv[2]
plot_directory <- argv[3]
print(qq('plots saved to: @{plot_directory}'))
source(qq('@{work_directory}/code/utils/functions.R'))
target_transcript <- argv[4]
sample_name <- argv[5]
sample_name_split <- sample_name %>%
  sample_name_restore() %>%
  str_split(pattern = '\\.') %>% unlist
k_min <- as.integer(argv[6])
k_max <- as.integer(argv[7])
mutations <- as.integer(unlist(str_split(argv[8], ',')))
species <- basename(dirname(dirname(plot_directory)))
goi_bed <- qq('@{work_directory}/@{species}/transcripts/@{target_transcript}.bed')

# -----------------------------------------------------------------------------
# 3. INPUT TABLE LOADING
# -----------------------------------------------------------------------------

input_table <- read_tsv(file = qq('@{input_file_path}'), col_names = T) %>%
  mutate(
    sample_type = factor(sample_type, levels = c('even', 'odd', 'single','intersect', 'union', 'published')),
    sample_category = case_when(
      str_detect(sample_type, 'even|odd|single') ~ 'raw',
      str_detect(sample_type, 'intersect|union|published') ~ 'processed'
    )
  )

# -----------------------------------------------------------------------------
# 4. GOI BED FILE LOADING
# -----------------------------------------------------------------------------

print(qq('Reading GOI bed file: @{goi_bed}'))

if (!file.exists(goi_bed)) {
  stop(qq('GOI bed file does not exist: @{goi_bed}'))
}

# Read the bed file (standard 3-column format: chr, start, end)
goi_bed_table <- read_tsv(goi_bed, col_names = c("chr", "start", "end"), show_col_types = FALSE)

# Create GRanges object for GOI
goi_ranges <- GRanges(
  seqnames = goi_bed_table$chr,
  ranges = IRanges(start = goi_bed_table$start, end = goi_bed_table$end)
)

print(qq('Loaded @{length(goi_ranges)} GOI intervals'))

# -----------------------------------------------------------------------------
# 5. HELPER FUNCTIONS
# -----------------------------------------------------------------------------

#' Parse sequence coordinates and check GOI intersection
#' @param seq_strings Character vector of "chr:start-end" format strings
#' @return Logical vector indicating GOI overlap for each sequence
parse_seq_and_check_goi <- function(seq_strings) {
  # Parse chromosome:start-end format
  parsed <- str_match(seq_strings, "^(chr[^:]+):(\\d+)-(\\d+)$")

  if (any(is.na(parsed[,1]))) {
    warning("Some sequences could not be parsed")
  }

  # Create GRanges object for sequences
  seq_ranges <- GRanges(
    seqnames = parsed[,2],
    ranges = IRanges(start = as.numeric(parsed[,3]), end = as.numeric(parsed[,4]))
  )

  # Find overlaps with GOI
  overlaps <- findOverlaps(seq_ranges, goi_ranges)
  goi_intersect <- seq_along(seq_ranges) %in% queryHits(overlaps)

  return(goi_intersect)
}

#' Process a chunk of k-mer count data with GOI intersection
#' @param df Data frame chunk from read_tsv_chunked
#' @param pos Chunk position
#' @param sample_name Current sample name
#' @param k Current k-mer length
#' @param mutations Current mutation tolerance
#' @return Summarised tibble with hit counts grouped by GOI intersection
process_chunk_count <- function(df, pos, sample_name, k, mutations) {
  df_with_goi <- df %>%
    mutate(goi_intersect = parse_seq_and_check_goi(Seq))

  df_with_goi %>%
    select(contains('counts'), goi_intersect) %>%
    mutate(
      sample = sample_name,
      k = k,
      mutations = mutations
    ) %>%
    pivot_longer(
      cols = contains('counts'),
      names_to = c('query_probe_rep', '.value'),
      names_pattern = '(.*) (.*)'
    ) %>%
    group_by(sample, k, mutations, query_probe_rep, goi_intersect) %>%
    summarise(
      hits = sum(counts != 0),
      group_peak_count = n(),
      .groups = 'drop'
    )
}

# -----------------------------------------------------------------------------
# 6. K-COUNT INPUT TABLE
# -----------------------------------------------------------------------------

kcount_input_table <- input_table %>%
  expand_grid(
    k = k_min:k_max,
    mutations = mutations
  ) %>%
  rowwise() %>%
  mutate(
    file_path = qq('@{work_directory}/@{species}/peaks/@{peak_directory}/kmer/@{sample}.kcounts.@{k}@{switch(EXPR = mutations+1, NULL, str_c(".", mutations, "muts"))}.txt')
  ) %>%
  ungroup %>%
  arrange(mutations,k)

# Initialize result container
kmer_rep_table_full <- tibble()

# -----------------------------------------------------------------------------
# 7. MAIN PROCESSING LOOP
# -----------------------------------------------------------------------------

kcount_input_table %>%
  rowwise() %>%
  group_walk(~({
    current_kmer_rep_table_full <<- tibble()
    current_mutations <<- .$mutations
    current_k <<- .$k
    file_path <<- .$file_path
    current_sample_name <<- str_extract(basename(file_path), "^(.*?)(?=\\.kcounts)")

    print(qq('Started processing @{current_k}-mers allowing for @{current_mutations} mutations for @{current_sample_name}'))

    # Read and process file in chunks
    if (!file.exists(file_path)) {
      print(qq('Skipping @{current_sample_name} as file does not exist'))
      return()
    } else if (length(system(qq("sed -n '2p' @{file_path}"), intern = TRUE)) == 0) {
      print(qq('Skipping @{current_sample_name} as file has only 1 or 0 lines'))
      return()
    }

    chunk_result <<- read_tsv_chunked(
      file_path,
      callback = DataFrameCallback$new(function(df, pos)
        process_chunk_count(df, pos, current_sample_name, current_k, current_mutations)),
      chunk_size = 10000,
      show_col_types = F
    )

    current_kmer_rep_table_full <<- bind_rows(current_kmer_rep_table_full, chunk_result) %>%
      group_by(sample, query_probe_rep, k, mutations) %>%
      mutate(
        peak_count = sum(group_peak_count)
      ) %>%
      ungroup %>%
      group_by(sample, query_probe_rep, k, mutations, peak_count, goi_intersect) %>%
      mutate(
        hits = sum(hits),
        group_peak_count = sum(group_peak_count)
      ) %>%
      distinct()

    # Append chunk result
    kmer_rep_table_full <<- bind_rows(kmer_rep_table_full, current_kmer_rep_table_full)
  }))

# -----------------------------------------------------------------------------
# 8. OUTPUT
# -----------------------------------------------------------------------------

dir.create(path = qq('@{plot_directory}/count/'), showWarnings = T, recursive = T)

print(head(kmer_rep_table_full))
print(input_table)

if(!file.exists(qq('@{plot_directory}/count/@{sample_name}_counts.txt'))){
  kmer_rep_table_full %>%
    distinct() %>%
    group_by(sample, k, mutations, query_probe_rep) %>%
    mutate(
      ratio = ifelse(any(goi_intersect), hits[goi_intersect]/sum(hits), NA)
    ) %>%
    filter(!is.na(ratio)) %>%
    left_join(., input_table) %>%
    write_tsv(file = qq('@{plot_directory}/count/@{sample_name}_counts.txt'), col_names = T)
} else {
  print('file has been previously generated!')
}
