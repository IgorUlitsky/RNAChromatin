#!/usr/bin/env Rscript
# =============================================================================
# Script: motif_across_transcript.R
# Description: Visualizes the distribution of discovered motifs (from HOMER or
#              STREME) across target transcript sequences. Shows where probe-
#              derived motifs are found along the RNA, which can reveal binding
#              site enrichment patterns.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript motif_across_transcript.R <input_table> <output_dir> <motif_program> <cutoff>
#
# Arguments:
#   input_table   - Path to TSV file containing sample metadata
#   output_dir    - Base output directory (chirp directory root)
#   motif_program - Which motif tool output to use: 'homer' or 'streme'
#   cutoff        - p-value/q-value cutoff for filtering motifs
#
# Input Files:
#   - Input TSV: Sample metadata with paths to FIMO results
#   - FIMO outputs: Motif locations along transcript sequences
#   - Plotting theme: {output_dir}auxiliary/plotting_theme.rds
#
# Output:
#   - PDF plots showing motif density along transcript positions
#   - Density curves for different probe types (even/odd/single)
#   - Faceted by sample and peak source
#
# Visualization:
#   - X-axis: Position along transcript (5' to 3')
#   - Y-axis: Density of motif occurrences
#   - Colors: Distinguish even/odd/single probe motifs
#   - Ribbons: Show variability across shuffled controls
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong,
#               ggplot2, cowplot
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
library(cowplot)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_motif_across_transcript.R"

# =============================================================================
# CONFIGURATION
# =============================================================================
# Note: This script receives its configuration via command-line arguments
# (input_table, output_directory, motif_program, cutoff) rather than from
# the standard config/paths.R pattern. The output_directory argument serves
# as the project_directory equivalent.
# =============================================================================

# -----------------------------------------------------------------------------
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

input_table_file <- args[1]
output_directory <- args[2]
motif_program <- args[3]
cutoff <- as.numeric(args[4])

print(input_table_file)
print(output_directory)
print(motif_program)
print(cutoff)


# loading functions -------------------------------------------------------

# loading functions
source(qq('@{output_directory}code/utils/functions.R'))

# Set theme
theme_set(my_theme)

# defining inputs ---------------------------------------------------------

if(file.exists(input_table_file)){
  input_table <- read_tsv(file = input_table_file, col_names = T) %>%
    mutate(motif_origin = motif_program)
} else {
  stop('missing input table')
}

species <- unique(input_table$species)
target_transcript <- unique(input_table$target_transcript)
gse <- unique(input_table$gse)
motif_origin <- unique(input_table$motif_origin)

# defining input files ----------------------------------------------------
transcript_fasta_file <- list.files(qq('@{output_directory}/@{species}/transcripts'), pattern = qq('@{target_transcript}.fa$'), full.names = T)
probe_blat_files <- list.files(qq('@{output_directory}/@{species}/probes/blat/blat_transcript'), pattern = qq('@{gse}.*.@{target_transcript}.psl'), full.names = T)

# reading transcript fasta ------------------------------------------------

if(!rlang::is_empty(transcript_fasta_file)){
  transcript_fasta <- Biostrings::readDNAStringSet(filepath = transcript_fasta_file); transcript_fasta
  # transcript fasta file
  transcript_fasta_file <- list.files(qq('@{output_directory}/@{species}/transcripts'), pattern = qq('@{target_transcript}.fa'), full.names = T)
  # probe blat across transcript fasta file
  probe_blat_files <- list.files(qq('@{output_directory}/@{species}/probes/blat/blat_transcript'), pattern = qq('@{gse}.*.@{target_transcript}.psl'), full.names = T)
  # fimo files
  fimo_files <- input_table %>% 
    mutate(
      fimo_file = qq('@{output_directory}/@{species}/peaks/@{peak_directory}/fimo/@{motif_origin}/@{sample}/fimo.tsv', collapse = F),
      fimo_file_exists = file.exists(fimo_file) 
    ) %>%
    filter(fimo_file_exists) %>%
    pull(fimo_file)
  
  
  # reading BLAT files ------------------------------------------------------
  blat_cols <- c('match', 'mismatch', 'repMatch', 'Ns', 'qGapCount', 'qGapBases', 'tGapCount', 'tGapBases', 'strand', 'qName', 'qSize', 'qStart', 'qEnd', 'tName', 'tSize', 'tStart', 'tEnd', 'blockCount', 'blockSizes', 'qStarts', 'tStarts')
  
  if(any(file.exists(probe_blat_files))){
    probe_blat_table <- read_tsv(probe_blat_files[file.exists(probe_blat_files)], skip = 5, col_names = blat_cols, id = 'file_name') %>%
      mutate(
        file_name = str_extract(file_name, "[^/]+$"),
        file_name = str_split(file_name, pattern = '\\.'),
        gse = unlist(lapply(file_name, '[[', 1)),
        probe_target = unlist(lapply(file_name, '[[', 2)),
        probe_level = unlist(lapply(file_name, '[[', 3)),
        target_transcript = unlist(lapply(file_name, '[[', 4)),
      ) %>%
      select(-file_name) %>%
      dplyr::rename(w_start = tStart, w_end = tEnd, probe_name = qName) %>%
      select(gse, probe_target, target_transcript, w_start, w_end, probe_name, probe_level)
  }
  
  if(exists('probe_blat_table')){
    probe_blat_table <- input_table %>%
      select(gse, sample, probe_target, target_transcript) %>% #, probe_type
      left_join(., probe_blat_table, by = c('gse', 'probe_target', 'target_transcript'), relationship = 'many-to-many')  
  } else {
    probe_blat_table <- input_table %>%
      select(gse, sample, probe_target, target_transcript)
  }
  
  print('probe_blat_table')
  print(probe_blat_table)
  
  # reading FIMO files ------------------------------------------------------
  
  fimo_original <- read_tsv(fimo_files, col_names = T, id = 'sample') %>% # reading fimo results table
    dplyr::rename(target_transcript = sequence_name, end = stop) %>%
    mutate(
      # gsm = str_extract(gsm, pattern = 'GSM\\d+'), # extracting gsm
      sample = str_extract(sample, pattern = '(?<=/fimo/streme/|/fimo/homer/|/fimo/meme/).*?(?=/fimo\\.tsv$)'), # extracting sample
      motif = str_replace(motif_id, pattern = '\\d+-', replacement = '') # extracting nucleotide sequence
    ) %>%
    filter(!is.na(target_transcript)) %>% # removing empty lines from original files
    mutate(name = str_c(sample, '_', str_extract(motif_id, '^\\d+'))) %>% # naming each motif by the gsm accession and its ID
    select(sample, target_transcript, start, end, name, score, strand)
  
  print('fimo_original')
  print(fimo_original)
  
  # creating transcript position matrix -------------------------------------
  # a data frame with a row for each position of the transcript and for each sample is created
  transcript_window <- expand_grid(
    target_transcript = transcript_fasta@ranges@NAMES[1],
    sample = unique(probe_blat_table$sample),
    position = 1:transcript_fasta@ranges@width[1]
  )
  
  print('transcript_window')
  print(transcript_window)
  
  # motif per position counting ---------------------------------------------
  # based on the cutoff value, the number of motifs which intersect a given position are tallied
  fimo <- fimo_original %>%
    rowwise %>%
    mutate(
      position = str_c(seq(from = start, to = end, by = 1), collapse = ','),
    ) %>%
    ungroup %>%
    separate_rows(position, sep = ',', convert = T) %>%
    filter(score > cutoff) %>%
    select(-name, -end, -start) %>%
    group_by(sample, position) %>%
    mutate(m_count = n()) %>%
    ungroup %>%
    select(-score, -strand) %>%
    distinct()
  
  print('fimo')
  print(fimo)
  
  # transcript_window (row per transcript position X all samples) is joined with the motif tally per sample
  fimo_transcript_table <- left_join(transcript_window, fimo, by = c('sample', 'target_transcript', 'position')) %>%
    mutate(
      m_count = ifelse(is.na(m_count), 0, m_count)
    )
  
  print('fimo_transcript_table')
  print(fimo_transcript_table)
  
  # final data frame --------------------------------------------------------
  # the final data frame is created using probe BLAT information and motif tally per position
  if(ncol(probe_blat_table) > 4){
    fimo_transcript_table_2 <- probe_blat_table %>%
      rowwise %>%
      mutate(w_start_all = str_c(seq(from = w_start+1, to = w_end, by = 1), collapse = ',')) %>%
      separate_rows(w_start_all, sep = ',', convert = T) %>%
      mutate(position = w_start_all) %>%
      select(-c(w_start, w_end, w_start_all)) %>%
      left_join(fimo_transcript_table, ., by = c('sample', 'target_transcript', 'position')) %>%
      left_join(input_table %>% select(sample, probe_type)) %>%
      mutate(
        fill_color = case_when(
          # probe_type == 'zhang' ~ 'orchid4',
          probe_type == 'all' ~ '#E0E0E2',
          probe_type == 'single' ~ '#721817',
          probe_type == 'even' ~ '#2B4162',
          probe_type == 'odd' ~ '#FA9F42' 
        )
      )
  } else {
    fimo_transcript_table_2 <- left_join(fimo_transcript_table, input_table %>% select(sample, probe_target, probe_type), by = 'sample') %>%
      mutate(
        probe_level = NA,
        fill_color = case_when(
          # probe_type == 'zhang' ~ 'orchid4',
          probe_type == 'all' ~ '#E0E0E2',
          probe_type == 'single' ~ '#721817',
          probe_type == 'even' ~ '#2B4162',
          probe_type == 'odd' ~ '#FA9F42'
        )
      )
  }
  
  # defining plotting colors ------------------------------------------------
  probe_color <- c('#E0E0E2', '#721817','#2B4162','#FA9F42') # 'orchid4'
  names(probe_color) <- c('all', 'single', 'even', 'odd') # 'zhang'
  
  
  
  # plotting ----------------------------------------------------------------
  # motif coverage across the transcript
  motif_coverage_plot <- ggplot(fimo_transcript_table_2) +
    geom_col(data = fimo_transcript_table_2, mapping = aes(x = position, y = m_count)) +
    {if(nrow(probe_blat_table) > 0 & ncol(probe_blat_table) > 4)scale_fill_manual(values = probe_color)} +
    # {if(nrow(probe_blat_table) > 0)scale_fill_manual(values = c('firebrick2', 'steelblue2', 'orange'))} +
    {if(nrow(probe_blat_table) > 0 & ncol(probe_blat_table) > 4)geom_rect(data = probe_blat_table, mapping = aes(xmin = w_start+1, xmax = w_end, ymin = 0, ymax = Inf, fill = probe_level, alpha = 0.02))} +
    geom_col(data = fimo_transcript_table_2, mapping = aes(x = position, y = m_count)) +
    facet_grid(rows = vars(sample)) +
    ylab(label = '# motifs') +
    xlab(label = 'nucleotide position') +
    labs(title = 'motif coverage across target transcript') +
    theme(legend.position = 'none')
  # coloring strips of facets in motif_coverage_plot
  motif_coverage_plot <- strip_fill_plot(plot_object = motif_coverage_plot, strip_position = 'r', color_column = 'fill_color', select_column = 'sample')# ; motif_coverage_plot
  
  # motif coverage across the transcript stratified by probe intersection or not
  motif_boxplot <- ggplot(fimo_transcript_table_2 %>% mutate(probe_level = ifelse(is.na(probe_level), yes = 'rest', no = probe_level) %>% factor(levels = c('even', 'odd', 'single', 'rest')))) +
    geom_boxplot(aes(x = probe_level, y = m_count, fill = probe_level), outlier.shape = NA) +
    scale_x_discrete(limits = rev) +
    scale_fill_manual(values = c('even' = '#2B4162', 'odd' = '#FA9F42', 'single' = '#721817', 'rest' = 'white')) +
    facet_grid(rows = vars(sample)) +
    # theme_classic() +
    theme(legend.position = 'none', strip.background = element_blank(), strip.text = element_blank()) +
    ylab(label = '# motifs') +
    xlab(label = 'nucleotide intersection') +
    coord_flip() +
    labs(title = 'motif intersection per nucleotide') +
    {if(ncol(probe_blat_table) == 4)labs(caption = 'probes not listed')}#; motif_boxplot
  
  #  combining coverage and boxplot of motifs across transcript into single plot
  combined_plot <- plot_grid(labels = c('A', 'B'), motif_coverage_plot, motif_boxplot,ncol = 2, rel_widths = c(0.7, 0.3))
  # creating plot with title only
  title <- ggdraw() + 
    draw_label(qq('@{target_transcript} motifs across target transcirpt | @{cutoff} fimo cutoff score'), fontface = 'bold', x = 0, hjust = 0) +
    theme(plot.margin = margin(0, 0, 0, 7))
  # combining plots with title
  combined_plot <- plot_grid(title, combined_plot, ncol = 1, rel_heights = c(0.05, 1))
  # print(combined_plot)
  
  
  # creating directories for saving plots to
  if(!dir.exists(qq('@{output_directory}/@{species}/plots/motif_across_transcripts/@{motif_origin}/data/'))){
    dir.create(qq('@{output_directory}/@{species}/plots/motif_across_transcripts/@{motif_origin}/data/'), recursive = T)
  }
  # saving plots
  ggsave(filename = qq('@{(unique(input_table$gse))}.@{(unique(input_table$target_transcript))}.@{cutoff}.pdf'), plot = combined_plot, path = qq('@{output_directory}/@{species}/plots/motif_across_transcripts/@{motif_origin}/'), width = 11.7, height = 8.3, units = 'in')
  save(fimo_transcript_table_2, fimo, probe_blat_table, input_table, probe_color, file = qq('@{output_directory}/@{species}/plots/motif_across_transcripts/@{motif_origin}/data/@{(unique(input_table$gse))}.@{(unique(input_table$target_transcript))}.@{cutoff}.Rdata'))
  
  
  
} else {
  stop('no transcript file exits')
}
