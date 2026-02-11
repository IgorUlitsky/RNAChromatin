#!/usr/bin/env Rscript
# =============================================================================
# Script: common_peak_calling.R
# Description: Identifies common and very common peaks across independent
#              RNA-chromatin studies by counting how many studies each merged peak
#              appears in.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   Rscript common_peak_calling.R <work_directory> <common_threshold> <very_common_threshold>
#   Rscript common_peak_calling.R "<work_directory> <common_threshold> <very_common_threshold>"
#
# Arguments:
#   work_directory         - Path to peak directory containing peakVSmerged/
#   common_threshold       - Minimum number of independent studies for "common" peaks (inclusive)
#   very_common_threshold  - Minimum number of independent studies for "very common" peaks (exclusive, > threshold)
#
# Input Files:
#   - peakVSmerged/merged_peaks.vs.all.boolean.txt - Boolean matrix of peak-sample intersections
#
# Output Files:
#   - very_common_peaks.bed          - BED file of peaks found in > very_common_threshold studies
#   - common_peaks.bed               - BED file of peaks found in >= common_threshold and <= very_common_threshold studies
#   - data/common_peaks.RData        - R data file with full peak tables
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong, ggplot2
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

# -----------------------------------------------------------------------------
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

print(commandArgs(trailingOnly = TRUE))
args <- commandArgs(trailingOnly = TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if (length(args) == 1 && grepl(' ', args[[1]])) {
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if (length(args) == 3) {
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 3 arguments: work_directory common_threshold very_common_threshold')
  q(save = "no", status = 1)
}

work_directory <- argv[1]
common_threshold <- as.integer(argv[2])
very_common_threshold <- as.integer(argv[3])

print(qq('work directory: @{work_directory}'))
print(qq('common threshold: >= @{common_threshold} studies'))
print(qq('very common threshold: > @{very_common_threshold} studies'))

# -----------------------------------------------------------------------------
# 3. MAIN PROCESSING
# -----------------------------------------------------------------------------

setwd(work_directory)
print('processing main table')
vs_all <- read_tsv(file = qq('@{work_directory}/peakVSmerged/merged_peaks.vs.all.boolean.txt'), col_names = T) %>%
  pivot_longer(cols = -c(chr, start, end),
               names_to = c('gse', 'sample'),
               names_pattern = '(.*)\\.(.*)') %>%
  filter(value) %>%
  group_by(chr, start, end) %>%
  mutate(
    hits = n(),
    n_experiments = length(unique(gse)),
    peak_count = cur_group_id()
  )
print('writing common and very common peak bed files')
# writing beds of very common and common peaks
vs_all_count <- vs_all %>% distinct(chr, start, end, hits, n_experiments, peak_count)

vs_all_count %>% filter(n_experiments > very_common_threshold) %>% select(chr, start, end, n_experiments) %>% write_tsv(file = qq('very_common_peaks.bed'), col_names = F) # writing very_common_peaks.bed
vs_all_count %>% filter(n_experiments <= very_common_threshold & n_experiments >= common_threshold) %>% select(chr, start, end, n_experiments) %>% write_tsv(file = qq('common_peaks.bed'), col_names = F) # writing common_peaks.bed

print('saving data')
save(list = c('vs_all', 'vs_all_count'), file = qq('@{work_directory}/data/common_peaks.RData'))