#!/usr/bin/env Rscript
# =============================================================================
# Script: longest_kmer_positions_merge.R
# Description: Merges split longest k-mer position files into a single RDS file.
#              This script is called after split_longest_kmer.sh processes large
#              peak sets in parallel chunks.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   Rscript longest_kmer_positions_merge.R <sample_name>
#
# Arguments:
#   sample_name - Sample identifier (e.g., GSM4947063)
#
# Input Files:
#   - Split position RDS files: longest_kmer/positions/{sample}.kcounts.{muts}muts.interlaced.positions.{chunk}.RDS
#
# Output Files:
#   - Merged positions RDS: longest_kmer/positions/{sample}.longest_kmer.positions.RDS
#
# Dependencies: dplyr, purrr, readr, GetoptLong, stringr
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LIBRARY LOADING
# -----------------------------------------------------------------------------

library(dplyr)
library(purrr)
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

print(qq('working directory: @{getwd()}'))

# Find all split position RDS files for this sample
file_list <- list.files(
  path = "longest_kmer/positions",
  pattern = qq("@{sample_name}\\.kcounts\\.\\d+muts\\.interlaced\\.positions\\.\\d+\\.RDS$"),
  full.names = TRUE
)
print(file_list)

# Merge list columns by grouping across all split files
final_data <- bind_rows(lapply(file_list, readRDS)) %>%
  group_by(sample, mutations, query_probe_rep) %>%
  summarise(
    Length = list(unlist(Length)),
    k = list(unlist(k)),
    positions = list(unlist(positions)),
    relative_position_list = list(unlist(relative_position_list)),
    center_distance_list = list(unlist(center_distance_list)),
    .groups = "drop"
  )

# -----------------------------------------------------------------------------
# 4. OUTPUT
# -----------------------------------------------------------------------------

# Save the merged data as an RDS file
saveRDS(final_data, qq('longest_kmer/positions/@{sample_name}.longest_kmer.positions.RDS'))

print(qq('merged positions saved to: longest_kmer/positions/@{sample_name}.longest_kmer.positions.RDS'))
print("completed!")
