#!/usr/bin/env Rscript
# =============================================================================
# Script: longest_kmer_summary_merge.R
# Description: Merges split longest k-mer summary files into a single TSV file.
#              This script is called after split_longest_kmer.sh processes large
#              peak sets in parallel chunks.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   Rscript longest_kmer_summary_merge.R <sample_name>
#
# Arguments:
#   sample_name - Sample identifier (e.g., GSM4947063)
#
# Input Files:
#   - Split summary files: longest_kmer/summary/{sample}.kcounts.{muts}muts.interlaced.summary.{chunk}.txt
#
# Output Files:
#   - Merged summary TSV: longest_kmer/summary/{sample}.longest_kmer.summary.txt
#
# Dependencies: dplyr, readr, GetoptLong, stringr
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LIBRARY LOADING
# -----------------------------------------------------------------------------

library(dplyr)
library(readr)
library(GetoptLong)
library(stringr)

# -----------------------------------------------------------------------------
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

# Handle both LSF (quoted string) and CLI (direct argument) modes
if (length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if (length(args) == 1) {
  # CLI mode: Direct positional argument
  print('CLI mode: using direct argument')
  argv <- args
} else {
  print('improper argument input - expected 1 argument')
  q(save = "no", status = 1)
}

print(argv)
sample_name <- argv[1]

# -----------------------------------------------------------------------------
# 3. MAIN PROCESSING
# -----------------------------------------------------------------------------

# Find all split summary files for this sample
file_list <- list.files(
  path = 'longest_kmer/summary',
  pattern = qq('@{sample_name}.*interlaced\\.summary.*\\.txt$'),
  full.names = TRUE
)

# Read all files and merge by summing counts
read_tsv(file_list, col_names = TRUE, show_col_types = FALSE) %>%
  group_by(probe_target, shuffle_rep, even, odd, type, mutations) %>%
  summarise(n = sum(n, na.rm = TRUE), .groups = 'drop') %>%
  group_by(mutations, probe_target, shuffle_rep) %>%
  mutate(
    pct = n / sum(n),
    n = ifelse(n == 0, NA, n),
    pct = ifelse(pct == 0, NA, pct)
  ) %>%
  ungroup() %>%
  arrange(mutations, probe_target, shuffle_rep, even, odd) %>%
  relocate(mutations, .after = last_col()) %>%
  write_tsv(qq('longest_kmer/summary/@{sample_name}.longest_kmer.summary.txt'))

# -----------------------------------------------------------------------------
# 4. OUTPUT
# -----------------------------------------------------------------------------

print(qq('merged summary saved to: longest_kmer/summary/@{sample_name}.longest_kmer.summary.txt'))
print('completed!')
