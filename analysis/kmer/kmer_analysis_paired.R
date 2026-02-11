#!/usr/bin/env Rscript
# =============================================================================
# Script: kmer_analysis_paired.R
# Description: Comprehensive k-mer analysis for paired (even/odd) samples.
#              Generates visualizations showing k-mer representation, position
#              distributions, and signal-to-background comparisons for ChIRP/RAP
#              peak data.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   Rscript kmer_analysis_paired.R "<input_file_path> <work_directory> <plot_directory> \
#                                          <sample_name> <k_min> <k_max> <mutations>"
#
# Arguments (space-separated in single string):
#   input_file_path  - Path to input TSV file with sample metadata
#   work_directory   - Base working directory (e.g., /path/to/chirp/)
#   plot_directory   - Directory to save output plots
#   sample_name      - Sample name identifier (e.g., GSE162221.HEK293.ANRIL.1)
#   k_min            - Minimum k-mer length (e.g., 7)
#   k_max            - Maximum k-mer length (e.g., 20)
#   mutations        - Comma-separated mutation tolerances (e.g., "0,1")
#
# Input Files:
#   - Input TSV: Contains sample, species, peakDir, sampleType columns
#   - K-mer count files: {workDir}{species}/peaks/{peakDir}/kmer/*.kcounts.*.txt
#   - Longest k-mer files: {workDir}{species}/peaks/{peakDir}/longest_kmer/
#
# Output Files:
#   - PDF plots: {plotDir}{sampleName}.pdf
#     - K-mer representation plots (% peaks with k-mers)
#     - K-mer position density plots
#     - K-mer distance from peak center plots
#     - Longest k-mer heatmaps (even vs odd)
#     - Signal vs background plots
#     - Peak count plots
#   - Count table: {plotDir}count/{sampleName}_counts.txt
#   - Signal/background: {plotDir}signalBackground/{sampleName}_signalBackground.tsv
#
# Analysis Types:
#   1. K-mer Representation: % of peaks containing k-mers at each k length
#   2. Position Density: Where k-mers occur within peaks (relative to center)
#   3. Longest K-mer: Distribution of longest matching k-mers (even vs odd)
#   4. Signal vs Background: Concordant k-mer ratio over shuffle controls
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong,
#               ggplot2, hrbrthemes, purrr, geomtextpath, viridis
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

# -----------------------------------------------------------------------------
# 2. ARGUMENT PARSING
# -----------------------------------------------------------------------------

# loading functions
args <- commandArgs(trailingOnly=TRUE)

# Handle both LSF (quoted string) and CLI (direct arguments) modes
if(length(args) == 1 && grepl(' ', args[[1]])) {
  # LSF mode: Single quoted string with spaces - split it
  print('LSF mode: splitting single argument string')
  argv <- unlist(str_split(string = args[[1]], pattern = ' '))
} else if(length(args) == 7) {
  # CLI mode: Direct positional arguments
  print('CLI mode: using direct arguments')
  argv <- args
} else {
  print('improper argument input - expected 7 arguments')
  q(save = "no", status = 1)
}
print(argv)
input_file_path <- argv[1]
work_directory <- argv[2]
plot_directory <- argv[3]
print(qq('plots saved to: @{plot_directory}'))
source(qq('@{work_directory}/code/utils/functions.R'))
sample_name <- argv[4]
sample_name_split <- sample_name %>%
  sample_name_restore() %>%
  str_split(pattern = '\\.') %>% unlist
k_min <- as.integer(argv[5])
k_max <- as.integer(argv[6])
mutations <- as.integer(unlist(str_split(argv[7], ',')))

# setting ggplot theme
theme_set(my_theme)

# reading input table
input_table <- read_tsv(file = qq('@{input_file_path}'), col_names = T) %>%
  mutate(
    sample_type = factor(sample_type, levels = c('even', 'odd', 'single','intersect', 'union', 'published')),
    sample_category = case_when( # creating sample category
      str_detect(sample_type, 'even|odd|single') ~ 'raw',
      str_detect(sample_type, 'intersect|union|published') ~ 'processed'
    )
  )

# reading and processing tables -------------------------------------------

# creating input table for running the loop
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

# Initialize result container for counts rep table and position table
kmer_rep_table_full <- tibble()

kmer_pos_table_full <- tibble()

# creating pdf file to save plots to
pdf(file = qq('@{plot_directory}/@{sample_name}.pdf'), height = 8.25, width = 11.75)

# functions for processing files in chunks ---------------------------------------------------------------

# Function to process each chunk for counts
process_chunk_count <- function(df, pos, sample_name, k, mutations) {
  df %>%
    select(contains('counts')) %>%
    mutate(
      sample = sample_name,
      k = k,
      mutations = mutations,
      peak_count = n()
    ) %>%
    pivot_longer(
      cols = contains('counts'),
      names_to = c('query_probe_rep', '.value'),
      names_pattern = '(.*) (.*)'
    ) %>%
    group_by(sample, k, mutations, query_probe_rep, peak_count) %>%
    summarise(
      hits = sum(counts != 0),
      .groups = 'drop'
    )
}

# Function to process each chunk for counts
process_chunk_position <- function(df, pos, sample_name_split, sample_name, k, mutations) {
  df %>%
    select(Length, contains('positions') & contains(sample_name_split[3])) %>%
    mutate(
      sample = sample_name,
      k = k,
      mutations = mutations
    ) %>%
    pivot_longer(
      cols = contains('positions'),
      names_to = c('query_probe_rep', '.value'),
      names_pattern = '(.*) (.*)'
    ) %>%
    filter(!is.na(positions)) %>%
    mutate(hits_count = map_int(str_split(positions, ', '), length)) %>%
    rowwise() %>%
    mutate(
      Length = str_c(rep(Length, times = hits_count), collapse = ', ')
    ) %>%
    ungroup() %>%
    select(-hits_count)
}

# Process each file in kcount_input_table to generate kmer_rep_table_full
kcount_input_table %>%
  rowwise() %>%
  group_walk(~({
    current_kmer_rep_table_full <<- tibble()
    current_mutations <- .$mutations
    current_k <- .$k
    file_path <- .$file_path
    current_sample_name <- str_extract(basename(file_path), "^(.*?)(?=\\.kcounts)")
    
    print(qq('Started processing @{current_k}-mers allowing for @{current_mutations} mutations for @{current_sample_name}'))
    
    # Read and process file in chunks
    chunk_result <- read_tsv_chunked(
      file_path,
      callback = DataFrameCallback$new(function(df, pos)
        process_chunk_count(df, pos, current_sample_name, current_k, current_mutations)),
      chunk_size = 10000,  # Adjust chunk size as needed
      show_col_types = F
    )
    
    current_kmer_rep_table_full <<- bind_rows(current_kmer_rep_table_full, chunk_result) %>%
      group_by(sample, query_probe_rep, k, mutations) %>%
      summarise(
        hits = sum(hits),  # Summing across all chunks
        peak_count = sum(peak_count),  # Summing across all chunks
        .groups = 'drop'
      )
    
    
    # Append chunk result
    kmer_rep_table_full <<- bind_rows(kmer_rep_table_full, current_kmer_rep_table_full)
  }))

# adding more information to kmer_rep_table_full
kmer_rep_table_full <- kmer_rep_table_full %>%
  group_by(sample, query_probe_rep, k, mutations) %>%
  mutate(
    ratio = (hits/peak_count),
    type = ifelse(str_detect(query_probe_rep, pattern = 'shuffle'), 'shuffle', 'non_shuffle'),
    query_probe = str_extract(query_probe_rep, '^(.*?)(?=\\.shuffle|$)'),
    shuffle_rep = as.numeric(str_extract(query_probe_rep, pattern = '\\d+$'))
  ) %>%
  ungroup %>%
  left_join(., input_table %>% select(sample, sample_type)) %>%
  group_by(sample, query_probe, k, mutations, type) %>%
  mutate(
    mean_ratio = mean(ratio),
    min_ratio = min(ratio),
    max_ratio = max(ratio),
    mean_hits = mean(hits),
    min_hits = min(hits),
    max_hits = max(hits)
  ) %>%
  ungroup %>%
  select(k, mutations, sample, sample_type, query_probe, type, peak_count, contains('ratio', ignore.case = F), contains('hits', ignore.case = F), -ratio, -hits) %>%
  distinct() %>%
  pivot_wider(names_from = type, values_from = c(contains('hits'),contains('ratio'))) %>%
  select(-c(contains('non_shuffle') & contains('min'), contains('non_shuffle') & contains('max'))) %>%
  group_by(k, mutations) %>%
  mutate(
    plot_accuracy = max(c_across(contains("ratio"))),
    plot_accuracy = case_when(
      plot_accuracy*100 >= 10 ~ 1,
      plot_accuracy*100 < 10 & 100*plot_accuracy >= 2 ~ 0.1,
      plot_accuracy*100 < 2 ~ 0.01
    ),
    label = qq('@{`mean_hits_non_shuffle`}/@{peak_count}', collapse = F)
  ) %>%
  ungroup %>%
  arrange(sample_type, query_probe) %>%
  mutate(
    sample_probe = qq('@{sample_type}_@{query_probe}', collapse = F),
    sample_probe = factor(sample_probe, levels = unique(sample_probe)),
    sample_type_color = case_when(
      sample_type == 'even' ~ '#2B4162',
      sample_type == 'odd' ~ '#FA9F42',
      sample_type == 'single' ~ '#721817',
      sample_type == 'intersect' ~ '#76A799',
      sample_type == 'union' ~ '#0B6E4F',
      sample_type == 'published' ~ '#E0E0E2'
    ) %>% factor(., levels = c('#2B4162', '#FA9F42', '#721817', '#76A799', '#0B6E4F', '#E0E0E2'))
  )



# per k and mutations loop ------------------------------------------------
write_tsv(file = qq('@{plot_directory}/count/@{sample_name}_counts.txt'), x = kmer_rep_table_full, col_names = T)

# looping across k and mutations to generate kmer representation plots and kmer position plots
multiple_probe_targets <- kmer_rep_table_full %>%
  filter(str_detect(query_probe, sample_name_split[3], negate = T)) %>%
  nrow() > 0

kcount_input_table %>%
  # filter(k == 7, mutations == 0) %>%
  group_by(mutations, k) %>%
  group_walk(~({
    #### defining variables ####
    current_k <<- .y$k
    current_mutations <<- .y$mutations
    #### kmer representation plots ####
    ##### defining plot titles ####
    kmer_rep_plot_title <- qq("@{sample_name_split[1]}: @{sample_name_split[3]} peaks; k = @{current_k}; mutation tolerance: @{current_mutations}")
    kmer_rep_plot_subtitle <- qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
    ##### plotting kmer representation across: ####
    kmer_rep_table_current <<- kmer_rep_table_full %>% filter(k == current_k, mutations == current_mutations)
    ###### only sample target probes: (limited to cases when more than one target probe was used in the study) ####
    if(multiple_probe_targets){
      kcount_to_rep_plot(plot_tbl = kmer_rep_table_current, plot_title = kmer_rep_plot_title, plot_subtitle = kmer_rep_plot_subtitle, target_probe = sample_name_split[3], matched_probe_only = T)
    }
    ###### all queried probe ####
    kcount_to_rep_plot(plot_tbl = kmer_rep_table_current, plot_title = kmer_rep_plot_title, plot_subtitle = kmer_rep_plot_subtitle, target_probe = sample_name_split[3], matched_probe_only = F)
    
    #### kmer position plots ####
    ##### position processing ####
    kmer_pos_table_full <<- tibble()
    .x %>% # looping across lines in kcount_input_table grouped by k and mutations
      rowwise() %>%
      group_walk(~({
        print(qq('Started processing @{current_k}-mers allowing for @{current_mutations} mutations for @{.$sample}'))
        current_sample_name <- .$sample
        # Read file in chunks
        chunk_result <<- read_tsv_chunked(
          .$file_path,
          callback = DataFrameCallback$new(function(df, pos) process_chunk_position(df, pos, sample_name_split, current_sample_name, current_k, current_mutations)),
          col_types = cols(.default = 'character'),
          chunk_size = 1000,  # Adjust chunk size as needed
          show_col_types = F
        )
        
        
        processed_chunk_result <<- chunk_result %>%
          group_by(sample, query_probe_rep) %>%
          summarise(
            Length = str_c(Length, collapse = ', ') %>% str_split(', ') %>% map(as.numeric),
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
          relocate(Length, .after = 'query_probe_rep')
        
        # Append chunk result
        kmer_pos_table_full <<- bind_rows(kmer_pos_table_full, processed_chunk_result)
        
        # rm(list = c('chunk_result', 'processed_chunk_result'), envir = .GlobalEnv)
      }))
    
    if(nrow(kmer_pos_table_full) > 0){
      ##### adding more information to kmer_rep_table_full ####
      kmer_pos_table_full <<- kmer_pos_table_full %>%
        mutate(
          type = ifelse(str_detect(query_probe_rep, pattern = 'shuffle'), 'shuffle', 'non_shuffle'),
          query_probe = str_extract(query_probe_rep, '^(.*?)(?=\\.shuffle|$)'),
          shuffle_rep = as.numeric(str_extract(query_probe_rep, pattern = '\\d+$')),
          probe_target = str_extract(query_probe_rep, pattern = '.*?(?=\\.)'), # extracting the probe_target
          probe_level = str_extract(query_probe_rep, pattern = '(?<=\\.).*?(?=\\s|$|\\.)'), # extracting the probe level (even|odd|single)
        ) %>%
        left_join(., .x %>% select(sample, sample_type, sample_category)) %>%
        ungroup %>%
        mutate(
          sample_type_2 = sample_type,
          relative_position_counts = lapply(relative_position_list, length) %>% unlist,
          density_color = case_when(
            type == 'non_shuffle' & probe_level == 'even' ~ '#2B4162',
            type == 'non_shuffle' & probe_level == 'odd' ~ '#FA9F42',
            type == 'non_shuffle' & probe_level == 'single' ~ '#721817',
            type == 'shuffle' & probe_level == 'even' ~ '#6386BB',
            type == 'shuffle' & probe_level == 'odd' ~ '#FCCC9C',
            type == 'shuffle' & probe_level == 'single' ~ '#B88B8A'
          ) %>% factor(., levels = c('#2B4162', '#FA9F42', '#721817', '#6386BB', '#FCCC9C', '#B88B8A')),
          sample_type_color = case_when(
            sample_type == 'even' ~ '#2B4162',
            sample_type == 'odd' ~ '#FA9F42',
            sample_type == 'single' ~ '#721817',
            sample_type == 'intersect' ~ '#76A799',
            sample_type == 'union' ~ '#0B6E4F',
            sample_type == 'published' ~ '#E0E0E2'
          ) %>% factor(., levels = c('#2B4162', '#FA9F42', '#721817', '#76A799', '#0B6E4F', '#E0E0E2'))
        )
      
      ##### defining plot titles ####
      kmer_pos_plot_title <- qq("@{sample_name_split[1]}: @{sample_name_split[3]} peaks; k = @{current_k}; mutation tolerance: @{current_mutations}")
      kmer_pos_plot_subtitle <- qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      kmer_range_plot_title <- qq('k-mer distance from peak center | @{sample_name_split[1]}: @{sample_name_split[3]} peaks; k = @{current_k} ; mutation tolerance: @{current_mutations}')
      kmer_range_plot_subtitle <- qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      
      ##### plotting position plots ####
      # for raw samples: even and odd
      # kmer density with samples and probe level matched (concordant)
      pos_table_to_pos_density_plot_2(plot_tbl = kmer_pos_table_full %>% filter(sample_category == 'raw'), plot_title = kmer_pos_plot_title, plot_subtitle = kmer_pos_plot_subtitle, n_filter = 25)
      # kmer counts from middle of peak with samples and probe level matched
      kmer_pos_table_to_kmer_range_plot(plot_tbl = kmer_pos_table_full %>% filter(sample_category == 'raw'), plot_title = kmer_range_plot_title, plot_subtitle = kmer_range_plot_subtitle)
      # # for all samples: even and odd kmer position density
      pos_table_to_pos_density_plot(plot_tbl = kmer_pos_table_full, plot_title = kmer_pos_plot_title, plot_subtitle = kmer_pos_plot_subtitle, n_filter = 25)
    } else {
      print('no kmers found!')
    }
  }))

# longest kmer ------------------------------------------------------------

print('beginning to process and plot longest kmer')

longest_kmer_input_table <- input_table %>%
  mutate(
    longest_kmer_file = qq('@{work_directory}/@{species}/peaks/@{peak_directory}/longest_kmer/summary/@{sample}.longest_kmer.summary.txt', collapse = F),
    longest_kmer_file_exists = file.exists(longest_kmer_file),
    longest_kmer_pos_file = qq('@{work_directory}/@{species}/peaks/@{peak_directory}/longest_kmer/positions/@{sample}.longest_kmer.positions.RDS', collapse = F),
    longest_kmer_pos_file_exists = file.exists(longest_kmer_pos_file)
  )

if(any(longest_kmer_input_table$longest_kmer_file_exists)){
  read_tsv(file = longest_kmer_input_table$longest_kmer_file, col_names = T, id = 'sample', show_col_types = F) %>%
    mutate(
      sample = str_extract(basename(sample), '.*?(?=\\.longest)')
    ) %>%
    
    group_by(sample, probe_target) %>%
    group_walk(~({
      lk_dist_plot <- ggplot(.x, aes(even, odd, fill = n)) +
        geom_tile() +
        viridis::scale_fill_viridis(discrete = FALSE, na.value = 'transparent') +
        facet_grid(cols = vars(shuffle_rep), rows = vars(mutations)) +
        coord_cartesian(xlim = c(6,20)) +
        scale_x_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max)) +
        scale_y_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max), minor_breaks = seq(k_min-1.5, k_max+0.5, by = 1)) +
        geom_hline(yintercept = k_min-0.5) +
        geom_vline(xintercept = k_min-0.5) +
        theme(
          # Position of facet strip title
          strip.text = element_text(hjust = 0, size = 12, face = "plain"),
          axis.text.x = element_text(size = 9, angle = 90),
          # Position of x and y labels
          axis.title.x = element_text(hjust = 1, size = 12, face = "plain"),
          axis.title.y = element_text(hjust = 1, size = 12, face = "plain", angle = 90),
          
          # Spacing between facets
          panel.spacing = grid::unit(1, "lines"),
          # Background gridlines
          panel.grid.minor = element_line(color = "#cccccc", linewidth = 0.15),
          aspect.ratio = 1,
        ) +
        labs(title = qq('@{sample_name_split[3]} @{unique(.y$sample)} peaks: kmers from @{.y$probe_target}'))
      print(lk_dist_plot)
    }))
} else {
  print(qq('no longest kmer file for any of the samples of @{sample_name}'))
}

if(any(longest_kmer_input_table$longest_kmer_pos_file_exists)){
  lk_position_files <- longest_kmer_input_table %>%
    filter(longest_kmer_pos_file_exists) %>%
    pull(longest_kmer_pos_file)
  lk_pos_table_full <<- do.call("bind_rows", lapply(lk_position_files, readRDS)) %>%
    mutate(
      type = ifelse(str_detect(query_probe_rep, pattern = 'shuffle'), 'shuffle', 'non_shuffle'),
      query_probe = str_extract(query_probe_rep, '^(.*?)(?=\\.shuffle|$)'),
      shuffle_rep = as.numeric(str_extract(query_probe_rep, pattern = '\\d+$')),
      probe_target = str_extract(query_probe_rep, pattern = '.*?(?=\\.)'), # extracting the probe_target
      probe_level = str_extract(query_probe_rep, pattern = '(?<=\\.).*?(?=\\s|$|\\.)'), # extracting the probe level (even|odd|single)
    ) %>%
    left_join(., input_table %>% select(sample, sample_type, sample_category)) %>%
    ungroup %>%
    mutate(
      sample_type_2 = sample_type,
      relative_position_counts = lapply(relative_position_list, length) %>% unlist,
      density_color = case_when(
        type == 'non_shuffle' & probe_level == 'even' ~ '#2B4162',
        type == 'non_shuffle' & probe_level == 'odd' ~ '#FA9F42',
        type == 'non_shuffle' & probe_level == 'single' ~ '#721817',
        type == 'shuffle' & probe_level == 'even' ~ '#6386BB',
        type == 'shuffle' & probe_level == 'odd' ~ '#FCCC9C',
        type == 'shuffle' & probe_level == 'single' ~ '#B88B8A'
      ) %>% factor(., levels = c('#2B4162', '#FA9F42', '#721817', '#6386BB', '#FCCC9C', '#B88B8A')),
      sample_type_color = case_when(
        sample_type == 'even' ~ '#2B4162',
        sample_type == 'odd' ~ '#FA9F42',
        sample_type == 'single' ~ '#721817',
        sample_type == 'intersect' ~ '#76A799',
        sample_type == 'union' ~ '#0B6E4F',
        sample_type == 'published' ~ '#E0E0E2'
      ) %>% factor(., levels = c('#2B4162', '#FA9F42', '#721817', '#76A799', '#0B6E4F', '#E0E0E2'))
    )
  
  lk_pos_table_full %>%
    group_by(mutations) %>%
    group_walk(~({
      temp_tbl <- .x %>%
        mutate(
          indices = map(k, ~ which(.x > 10)),  # Find indices where k > 13
          across(c(Length, k, positions, relative_position_list, center_distance_list), ~ map2(.x, indices, ~ .x[.y]))  # Filter all list columns
        ) %>%
        select(-c(indices, k))
      
      print(temp_tbl)
      
      kmer_pos_plot_title <- qq("@{sample_name_split[1]}: @{sample_name_split[3]} peaks; k = longest kmer; mutation tolerance: @{.y$mutations}")
      kmer_pos_plot_subtitle <- qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      pos_table_to_pos_density_plot(plot_tbl = temp_tbl, plot_title = kmer_pos_plot_title, plot_subtitle = kmer_pos_plot_subtitle, n_filter = 25)
      kmer_range_plot_title <- qq('k-mer distance from peak center | @{sample_name_split[1]}: @{sample_name_split[3]} peaks; k = longest kmer; mutation tolerance: @{.y$mutations}')
      kmer_range_plot_subtitle <- qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      kmer_pos_table_to_kmer_range_plot(plot_tbl = temp_tbl %>% filter(sample_category == 'raw'), plot_title = kmer_range_plot_title, plot_subtitle = kmer_range_plot_subtitle)
    }))
}

print('completed longest kmer module')

# signal-background -------------------------------------------------------

kmer_rep_table_full2 <- kmer_rep_table_full %>%
  select(-c(contains(c('min', 'max')), plot_accuracy)) %>% # removing unecessary columns
  pivot_longer(cols = contains('ratio'), names_prefix = 'mean_ratio_', names_to = 'type', values_to = 'ratio') %>% # pivoting to longer format
  separate(query_probe, sep = '\\.', into = c('probe_target', 'probe_level'), remove = F) %>% # separating query_probe into two columns
  filter(probe_target == sample_name_split[3]) %>% # keep only target probe rows
  filter(str_detect(sample_type, pattern = 'even|odd|single')) %>% # remove intersect and union rows
  filter(!(probe_level != sample_type & type == 'shuffle')) %>% # keep only concordant shuffle
  mutate(
    kmer_category = case_when(
      probe_level == as.character(sample_type) & type == 'non_shuffle' ~ 'concordant', # non-shuffle, and matched peaks and probes
      probe_level != as.character(sample_type) & type == 'non_shuffle' ~ 'discordant', # non-shuffle, and mismatched peaks and probes
      type == 'shuffle' ~ 'shuffle'
    )
  ) %>%
  group_by(k, mutations, kmer_category) %>%
  mutate(
    kmer_category_ratio = mean(ratio)
  ) %>%
  ungroup %>%
  distinct(k, mutations, kmer_category, kmer_category_ratio) %>%
  full_join(., distinct(., mutations, kmer_category) %>% expand_grid(k = k_min:k_max)) %>% # filling in missing values as 0
  mutate(kmer_category_ratio = ifelse(!is.na(kmer_category_ratio), kmer_category_ratio, 0))



if(nrow(kmer_rep_table_full2) > 0){
  signal_plot <- ggplot(kmer_rep_table_full2) +
    geomtextpath::geom_texthline(label = '1', yintercept = c(0.01), color = 'grey', hjust = 0.04) +
    geomtextpath::geom_texthline(label = '5', yintercept = c(0.05), color = 'grey', hjust = 0.04) +
    geom_point(aes(x = k, y = kmer_category_ratio, color = kmer_category)) +
    scale_x_continuous(
      breaks = c(k_min:k_max),
      name = 'kmer length',
      sec.axis = sec_axis(~ . , name = 'mutation tolerance', breaks = NULL, labels = NULL)
    ) +
    scale_y_continuous(
      labels = scales::percent_format(scale = 100, accuracy = 1),  # Format y-axis as percentage with no decimal
      name = '% peaks with Kmer'
    ) +
    theme(
      legend.position = c(0.9, 0.9),
      legend.title = element_blank(),
      aspect.ratio = 0.75
    ) +
    facet_grid(cols = vars(mutations))
  
  print(signal_plot)
  
  kmer_rep_table_full2 %>%
    pivot_wider(id_cols = c(k, mutations), names_from = kmer_category, values_from = kmer_category_ratio) %>%
    group_by(k, mutations) %>%
    mutate(
      signal_over_background = concordant / (shuffle+0.001),
      signal_minus_background = concordant-shuffle,
      sample_name = sample_name
    ) %>%
    ungroup %>%
    distinct(k,mutations, signal_over_background, signal_minus_background, sample_name) %>%
    pivot_longer(cols = contains('signal'), names_to = 'signal_category', values_to = 'value') %>%
    group_by(mutations) %>%
    group_walk(~({
      print(.y)
      p <- ggplot(.x) +
        geom_col(aes(x = k, y = value)) +
        facet_wrap(facets = vars(signal_category), scales = 'free_y', ncol = 1, strip.position = 'left', labeller = as_labeller(c(signal_over_background = "signal/background", signal_minus_background = "signal-background"))) +
        scale_x_continuous(breaks = c(k_min:k_max)) +
        theme(
          axis.title.y = element_blank(),
          panel.spacing.y = unit(1,"line"),
          strip.background = element_blank(),
          strip.placement = 'outside'
        ) +
        xlab(label = 'kmer length') +
        labs(title = qq('signal to background plots | @{.y$mutations} mutations tolerance'))
      
      print(p)
    }))
} else {
  print(qq('no data points to generate signal~background related plots for sample @{sample_name}. Probes possibly lacking or input problem, please check.'))
}

peak_count_plot <- kmer_rep_table_full %>%
  distinct(sample, peak_count, sample_type, sample_type_color) %>%
  { ggplot(.) +
      geom_col(aes(x = sample, y = peak_count, fill = sample_type), position = 'dodge', width = 0.9) +
      scale_fill_manual(values = table_to_set_names(., named_object = 'sample_type_color', names = 'sample_type'), name = "peak source") +
      scale_y_comma() +
      ylab('# peaks') +
      xlab('peak source') +
      theme(
        legend.position = 'bottom',
        axis.line.x.top = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.spacing.x = unit(0, 'line'),
        panel.border = element_blank(),
        strip.background = element_blank(),
        strip.placement = 'inside',
      ) +
      labs(
        title = qq("@{sample_name_split[1]}: @{sample_name_split[3]} peaks"),
        subtitle = qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      )
  }

print(peak_count_plot)

peak_count_plot <- kmer_rep_table_full %>%
  distinct(sample, peak_count, sample_type, sample_type_color) %>%
  { ggplot(.) +
      geom_col(aes(x = sample, y = peak_count, fill = sample_type), position = 'dodge', width = 0.9) +
      scale_fill_manual(values = table_to_set_names(., named_object = 'sample_type_color', names = 'sample_type'), name = "peak source") +
      scale_y_log10(labels = scales::comma) +
      ylab('# peaks [log10 scale]') +
      xlab('peak source') +
      theme(
        legend.position = 'bottom',
        axis.line.x.top = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.x = element_blank(),
        panel.spacing.x = unit(0, 'line'),
        panel.border = element_blank(),
        strip.background = element_blank(),
        strip.placement = 'inside',
      ) +
      labs(
        title = qq("@{sample_name_split[1]}: @{sample_name_split[3]} peaks"),
        subtitle = qq("@{str_c(str_c(sample_name_split[-c(1,3,length(sample_name_split))], collapse = ' '), '; rep. ', sample_name_split[length(sample_name_split)])}")
      )
  }

print(peak_count_plot)

dev.off()

if(nrow(kmer_rep_table_full2) > 0){
  kmer_rep_table_full2 %>%
    pivot_wider(id_cols = c(k, mutations), names_from = kmer_category, values_from = kmer_category_ratio) %>%
    group_by(k, mutations) %>%
    mutate(
      signal_over_background = (concordant) / (shuffle+0.001),
      signal_minus_background = concordant-shuffle,
      sample_name = sample_name
    ) %>%
    ungroup %>%
    distinct(k,mutations, signal_over_background, signal_minus_background, sample_name) %>%
    write_tsv(file = qq('@{plot_directory}/signalBackground/@{sample_name}_signalBackground.tsv'), x = ., col_names = T)
}

write_tsv(file = qq('@{plot_directory}/count/@{sample_name}_counts.txt'), x = kmer_rep_table_full, col_names = T)

print(qq('output tables saved to: @{plot_directory}/count/@{sample_name}_counts.txt & @{plot_directory}/signalBackground/@{sample_name}_signalBackground.tsv'))
print(qq('plots saved to: @{plot_directory}/@{sample_name}.pdf'))