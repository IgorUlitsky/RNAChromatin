# =============================================================================
# Script: plot_signal_over_background.R
# Description: Generates signal-over-background bar plots for k-mer enrichment
#              analysis. Shows the ratio of k-mer signal to background (shuffled
#              controls) across different k-mer lengths (7-20) for each sample.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Signal/background TSV files: {project_directory}/{species}/plots/kmer/signal_background/
#   - Peak count table: {project_directory}/{species}/peaks/common/peak_count_tbl.txt
#   - analyze_kmer_input_table (from environment)
#
# Output:
#   - Signal/background plots per species
#
# Dependencies: tidyverse, tidyplot, GetoptLong, patchwork
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(GetoptLong)
library(patchwork)
library(tidyplots)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_signal_over_background.R"

# =============================================================================
# CONFIGURATION
# =============================================================================
# Source configuration file for external tool paths
# Determine script directory: works when sourced, run via Rscript, or run interactively
script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) dirname(rstudioapi::getSourceEditorContext()$path)
)
source(file.path(script_dir, "../config/paths.R"))

# Set the base project directory from config
project_directory <- CHIRP_PROJECT_DIR

## ---- loading utility functions ---------------------
# Load utility functions first (includes validation helpers)
# Functions loaded: job_wait(), validate_*, stop_error(), etc.
source(qq('@{project_directory}/code/utils/functions.R'))

# =============================================================================
# INPUT VALIDATION
# =============================================================================
info_message("Starting signal over background plots", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

# Validate configuration files and load tables
config <- validate_pipeline_config(project_directory, SCRIPT_NAME)
config_table <- config$config_table
sample_table <- config$sample_table

# Join sample table with config to get species-specific paths
sample_table <- sample_table %>%
  left_join(., config_table, by = 'species') %>%
  mutate(output_directory = qq('@{project_directory}/@{species}', collapse = F)) %>%
  group_by(gse, cell_line, probe_target, probe_type, sample_type, treatment1, treatment2, genotype) %>%
  mutate(
    gsm_reps = str_c(gsm, collapse = ' '),
    rep_num = 1:n()
  ) %>%
  ungroup

# sample_table_skim - skimmed down table for easy reference
sample_table_skim <- sample_table %>%
  select(gse, gsm, read_level, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method, species, genome_assembly)

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

for(i in config_table$species){
  pdf(file = qq('@{project_directory}/@{i}/plots/signal_over_background.pdf'), width = 8.25, height = 11.75)
  print(i)

  sample_avg_peaks <<- analyze_kmer_input_table %>%
    filter(peak_directory == 'current', species == i) %>%
    distinct(pair_name, species, group_type, sample) %>%
    dplyr::rename('sample_name' = 'pair_name', 'gsm' = 'sample') %>%
    left_join(
      .,
      read_tsv(qq('@{project_directory}/@{i}/peaks/common/peak_count_table.txt'), show_col_types = F) %>% select(gsm, total_peaks)
    ) %>%
    # assigning all HOXD samples using glioma stem cell and identical cell line (instead of cell line 4, 6 and 8)
    mutate(
      sample_name = sample_name %>%
        str_split("\\.") %>%
        map(~ {
          .x[2] <- str_replace(.x[2], "_\\d+", "")  # modify only 2nd element
          .x
        }) %>%
        lapply(str_c, collapse = '.') %>%
        unlist
    ) %>%
    group_by(sample_name, species, group_type) %>%
    summarise(
      mean_peaks = mean(total_peaks)
    )

  signal_background_table <<- read_tsv(list.files(qq('@{project_directory}/@{i}/plots/kmer/signal_background/'), full.names = T), show_col_types = F) %>%
    select(-signal_minus_background) %>%
    # grouping  HOXD samples using glioma stem cell an identical cell line (instead of cell line #4, #6 and #8); results are consitantly signal to noise ~ ≤ 1 for all of them
    mutate(
      sample_name = sample_name %>%
        str_split("\\.") %>%
        map(~ {
          .x[2] <- str_replace(.x[2], "_\\d+", "")  # modify only 2nd element
          .x
        }) %>%
        lapply(str_c, collapse = '.') %>%
        unlist
    ) %>%
    left_join(., sample_avg_peaks) %>%
    group_by(sample_name, mutations, k) %>%
    mutate(
      signal_over_background = mean(signal_over_background)
    ) %>%
    ungroup %>%
    group_by(sample_name, mutations) %>%
    mutate(
      max_signal_over_background = max(signal_over_background)
    ) %>%
    ungroup %>%
    mutate(
      sample_name_split = str_split(sample_name, '\\.'),
      length_sample_name_split = map_int(sample_name_split, length),
      gse = map_chr(sample_name_split, 1),
      cell_line = map_chr(sample_name_split, 2) %>% sample_name_restore(),
      probe_target = map_chr(sample_name_split, 3) %>% sample_name_restore(),
      rep = str_extract(sample_name, '(?<=\\.)\\d+$'),
      sample_name_split = ifelse(!is.na(rep), map(sample_name_split, ~ .x[-length(.x)]), sample_name_split),
      length_sample_name_split = map_int(sample_name_split, length),
      treatment = ifelse(length_sample_name_split > 3, map_chr(sample_name_split, ~ tail(.x, 1)) %>% sample_name_restore(), NA_character_),
      label = qq('@{gse}: @{probe_target}\n@{cell_line}@{ifelse(is.na(treatment), "", str_c(" | ", treatment))}@{ifelse(is.na(rep), "", str_c(" | rep. ", rep))}', collapse = F)
    ) %>%
    arrange(mutations, desc(mean_peaks)) %>%
    distinct()

  signal_background_plot <- signal_background_table %>%
    arrange(desc(mean_peaks)) %>%  # make sure it's sorted the way you want
    mutate(
      label = factor(label, levels = unique(label)),
      mutations = factor(mutations)
    ) %>%  # freeze current order
    tidyplot(x = k, y = signal_over_background, color = mutations, alpha = 0.55) %>%
    add_sum_bar(width = 1.8) %>%
    adjust_x_axis(breaks = 7:20, rotate_labels = 90) %>%
    add_reference_lines(y = 1, color = "black") %>%
    remove_x_axis_title() %>%
    remove_y_axis_title() %>%
    adjust_theme_details(
      axis.line = ggplot2::element_line(linewidth = 0.115),
      axis.ticks = element_line(linewidth = 0.115),
      plot.title = ggplot2::element_text(size = 4),
      axis.text.x = ggplot2::element_text(size = 3.5)
    ) %>%
    split_plot(by = label, ncol = 9, byrow = TRUE, widths = 15, heights = 15) &
    patchwork::plot_annotation(
      title = qq('signal/background for @{i}'),
      theme = theme(plot.title = element_text(hjust = 0.5, size = 14))
    )
  print(signal_background_plot)
  dev.off()
}





