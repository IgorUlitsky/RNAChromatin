# =============================================================================
# Script: plot_read_intersection_published.R
# Description: Visualizes the distribution of sequencing reads relative to
#              k-mer positions for published/external peak sets. Similar to
#              plot_read_intersection.R but works with published peak BED files
#              instead of MACS2-called peaks.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Intersecting reads summary: {project_directory}/{species}/peaks/published/
#     longest_kmer/intersecting_reads/{sample}__{gsm}.longest_kmer.summary.tsv
#   - Published peaks table: {project_directory}/input/published_peaks_input.xlsx
#
# Output:
#   - PDF: {project_directory}/published_peaks_lk_read_intersection.pdf
#
# Dependencies: tidyverse, GetoptLong, ggh4x
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(GetoptLong)
library(ggplot2)
library(ggh4x)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_read_intersection_published.R"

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
# Functions loaded: validate_*, stop_error(), etc.
source(qq('@{project_directory}/code/utils/functions.R'))

# =============================================================================
# INPUT VALIDATION
# =============================================================================
info_message("Starting read intersection plots for published peaks", SCRIPT_NAME)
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

# Load probe table and process probe information
probe_table <- readxl::read_xlsx(qq('@{project_directory}/input/probes.xlsx'), sheet = 'probes') %>%
  select(-probe_name_original) %>%
  mutate(probe_length = nchar(probe_sequence)) %>%
  relocate(probe_length, .after = probe_sequence) %>%
  arrange(gse, probe_target, probe_types, probe_name_rep, desc(level)) %>%
  rowwise %>%
  mutate(
    probe_name = str_c(probe_target, '.', probe_name_rep),
    target_type = ifelse(probe_target == 'LacZ', 'control', 'treatment'),
    probe_file = qq("@{gse}.@{str_replace_all(probe_target, pattern = ' ', '_')}.@{level}.probes.fa")
  ) %>%
  ungroup

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

# Load published peaks table
published_table <- readxl::read_xlsx(path = qq('@{project_directory}/input/published_peaks_input.xlsx'), sheet = 'published_peaks')

pdf(file = qq('@{project_directory}/figures/published_peaks_lk_read_intersection.pdf'), height = 8.25, width = 11.75)
published_table %>%
  filter(!is.na(gsm)) %>%
  inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
  mutate(peak_file_exists = file.exists(qq('@{project_directory}/@{species}/peaks/published/peaks/@{sample}.bed', collapse = F))) %>%
  filter(peak_file_exists) %>%
  distinct(sample) %>%
  rowwise %>%
  group_walk(~({
    print(.$sample)
    current_sample <- .$sample
    print(current_sample)
    input_samples <- published_table %>%
      filter(!is.na(gsm)) %>%
      inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
      select(sample, species, gsm) %>%
      separate_rows(gsm, sep = ',') %>%
      mutate(peak_directory = 'published') %>%
      relocate(gsm, peak_directory, species) %>%
      filter(sample == current_sample) %>%
      rowwise %>%
      mutate(
        file = qq('@{project_directory}/@{species}/peaks/@{peak_directory}/longest_kmer/intersecting_reads/@{sample}__@{gsm}.longest_kmer.summary.tsv', collapse = F),
        exists = file.exists(file)
      ) %>%
      filter(exists) %>%
      pull(file)


    # check if input_samples exist and skip if not
    if (length(input_samples) == 0) {
      message(glue::glue("No files found for sample {current_sample}. Skipping."))
      return()
    }

    print(input_samples)

    intersect_table <- read_tsv(input_samples, col_names = T, id = 'gsm') %>%
      mutate(gsm = str_extract(gsm, 'GSM\\d+')) %>%
      arrange(gsm, mutations, query_probe_rep, kmer_start_read_distance, k) %>%
      mutate(
        query_probe_rep_split = str_split(query_probe_rep, '\\.'),
        length_query_probe_rep_split = map_int(query_probe_rep_split, length),
        probe_target = map_chr(query_probe_rep_split, 1),
        probe_level = map_chr(query_probe_rep_split, 2),
        probe_target_level = map_chr(query_probe_rep_split, ~ str_c(.x[1], '.', .x[2])),
        rep = str_extract(query_probe_rep, '(?<=\\.)\\d+$'),
        sample_type = ifelse(length_query_probe_rep_split == 2, 'nonshuffle', 'shuffle'),
      ) %>%
      select(-c(query_probe_rep_split, length_query_probe_rep_split)) %>%
      filter(k >= 7, kmer_start_read_distance >= -Inf, mutations == 0) %>% # k_threshold = 7 , mutation_tolerance = 0 # kmer_start_read_distance_threshold = -Inf
      group_by(gsm, mutations, query_probe_rep, probe_target_level, sample_type, rep, kmer_start_read_distance) %>%
      summarise(
        count = sum(individual_sum), .groups = 'drop'
      ) %>%
      complete(
        nesting(gsm, mutations, query_probe_rep, probe_target_level, sample_type, rep),
        kmer_start_read_distance = min(kmer_start_read_distance):max(kmer_start_read_distance),
        fill = list(count = 0)
      ) %>%
      group_by(gsm, query_probe_rep) %>%
      mutate(
        count_pct = count/sum(count),
        kmer_start_read_distance = ifelse(sample_type == 'shuffle', kmer_start_read_distance-0.5, kmer_start_read_distance)
      )

    # shuffle query_probe_rep are plotted as step lines. Since the x values of step line indicate the exact position of the step
    # it is necessary to shift the x value by -0.5 as the center of columns plotted by ggplot
    # are at 0.5 of the x value (column positioned at x=5 means that the column is centered at 5 - if full area is plotted this means it start at 4.5 and ends at 5.5)
    # Therefore we also add a missing end value (at maximal x value +1 [after 0.5 correction]) which is found in flank_table_end.
    # we also add a value missing for the 0 value which is not present in our data as it represent the kmer position
    intersect_table_end <- intersect_table %>%
      filter(sample_type == 'shuffle') %>%
      group_by(gsm, query_probe_rep, mutations) %>%
      slice_max(order_by = kmer_start_read_distance, n = 1, with_ties = FALSE) %>%
      ungroup %>%
      mutate(kmer_start_read_distance = kmer_start_read_distance + 1)

    intersect_table_full <- bind_rows(intersect_table, intersect_table_end)



    # pdf(file = qq('@{project_directory}/@{species}/plots/kmer_read_position/intersecting/@{sample_name}.pdf'), height = 8.25, width = 11.75)
    intersect_plot <- intersect_table_full %>%
      left_join(., sample_table_skim %>% select(gsm, probe_target, probe_type)) %>%
      ggplot() +
      # Bars for nonshuffle
      # Shaded region using annotate() instead of geom_rect()
      annotate('rect', xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
               fill = 'salmon', alpha = 0.5) +
      geom_col(data = . %>% filter(sample_type == 'nonshuffle'),
               aes(x = kmer_start_read_distance, y = count_pct)) +
      # Step lines for shuffle
      geom_step(data = . %>% filter(sample_type == 'shuffle'),
                aes(x = kmer_start_read_distance, y = count_pct, group = rep),
                color = "gray65", linewidth = 0.25) +
      # Faceting and labels
      # facet_grid(cols = vars(probe_target_level), rows = vars(gsm), scales = 'free_y') +
      facet_grid2(cols = vars(probe_target_level), rows = vars(probe_target, probe_type, gsm), scales = 'free_y', strip = strip_nested()) +
      xlab('kmer position relative to read start') +
      ylab('% reads') +
      scale_y_continuous(labels = scales::percent, expand = expansion(c(0,0))) +
      scale_x_continuous(expand = expansion(c(0,0))) +
      theme_bw() +
      theme(aspect.ratio = 0.75) +
      labs(title = .$sample)

    print(intersect_plot)
  })
)
dev.off()
