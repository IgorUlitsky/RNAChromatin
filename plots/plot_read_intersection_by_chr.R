# =============================================================================
# Script: plot_read_intersection_by_chr.R
# Description: Visualizes the distribution of sequencing reads relative to
#              k-mer positions, stratified by chromosome category (e.g., chrX
#              vs rest). Extends plot_read_intersection.R with chromosome-level
#              analysis for X-linked RNA targets.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Intersecting reads summary (chrX): {project_directory}/{species}/peaks/current/
#     longest_kmer/intersecting_reads/{gsm}.longest_kmer.chrX.summary.tsv
#   - Peak files: {project_directory}/{species}/peaks/current/peaks/{gsm}_peaks.narrowPeak
#   - Chromosome count files: {project_directory}/{species}/chr_count/{gsm}_chrCount.txt
#
# Output:
#   - Read intersection plots stratified by chrX signal level
#
# Dependencies: tidyverse, GetoptLong, ggh4x
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(GetoptLong)
library(ggh4x)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_read_intersection_by_chr.R"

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
info_message("Starting read intersection by chromosome plots", SCRIPT_NAME)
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

# -----------------------------------------------------------------------------
# DATA COLLECTION - PEAK COUNTS PER CHROMOSOME
# -----------------------------------------------------------------------------
# Count number of peaks per chromosome for each sample

peak_chr_table <- tibble()

sample_table_skim %>%
  filter(sample_type != "input") %>%
  filter(method == 'RAP' | method == 'CHART', sample_type != 'input') %>%
  rowwise %>%
  group_walk(~({
    peak_file <- qq('@{project_directory}/@{.$species}/peaks/current/peaks/@{.$gsm}_peaks.narrowPeak')
    file_exists <- file.exists(peak_file)

    if(file_exists && nrow(read_tsv(peak_file) != 0)){
      np_cols <- c('chr', 'start', 'end', 'name', 'score', 'strand',
                   'signalValue', 'pValue', 'qValue', 'peak')

      read_tsv(peak_file, col_names = np_cols, col_select = c('chr', 'gsm'), id = 'gsm') %>%
        dplyr::count(gsm, chr, name = 'peak_chr_count') %>%
        mutate(
          gsm = .x$gsm,
          category = ifelse(str_detect(chr, 'chrX'), 'chrX', 'rest')
        ) %>%
        bind_rows(peak_chr_table, .) ->> peak_chr_table
    } else {
      message(qq('peak file for @{.x$gsm} doesn\'t exist'))
    }
  }))

# -----------------------------------------------------------------------------
# DATA COLLECTION - READ COUNTS PER CHROMOSOME
# -----------------------------------------------------------------------------
# Extract read counts per chromosome from chromosome count files

read_chr_table <- tibble()

sample_table_skim %>%
  filter(sample_type != 'input') %>%
  filter(method == 'RAP' | method == 'CHART', sample_type != 'input') %>%
  rowwise %>%
  group_walk(~({
    read_chr_file <- qq('@{project_directory}/@{.$species}/chr_count/@{.$gsm}_chrCount.txt')
    file_exists <- file.exists(read_chr_file)

    if(file_exists && nrow(read_tsv(read_chr_file) != 0)){
      tibble(
        gsm = .x$gsm,
        split = str_trim(read_lines(read_chr_file), 'left')
      ) %>%
        separate(split, into = c('read_chr_count', 'chr'), convert = T) %>%
        mutate(
          category = ifelse(str_detect(chr, 'chrX'), 'chrX', 'rest')
        ) %>%
        bind_rows(read_chr_table, .) ->> read_chr_table
    } else {
      message(qq('chr count file for @{.x$gsm} doesn\'t exist'))
    }
  }))

# -----------------------------------------------------------------------------
# DATA MERGING AND TARGET CATEGORIZATION
# -----------------------------------------------------------------------------
# Combine peak and read chromosome data, add target category annotations

peak_read_chr_table <- full_join(peak_chr_table, read_chr_table) %>%
  left_join(., sample_table_skim %>% select(gse, gsm, probe_target, target_transcript, method)) %>%
  mutate(
    target_category = case_when(
      str_detect(probe_target, 'Xist') ~ 'Xist',
      str_detect(probe_target, 'Tsix') ~ 'Tsix',
      str_detect(probe_target, 'Tsix|Xist', negate = T) ~ 'other',
    )
  )

# -----------------------------------------------------------------------------
# RANKING SAMPLES BY TOTAL PEAK COUNT
# -----------------------------------------------------------------------------
# Calculate total peaks per sample and rank within method/target groups

chr_rank_table <- peak_read_chr_table %>%
  group_by(method, target_category, gsm) %>%
  mutate(
    sum_peak_chr_count = sum(peak_chr_count, na.rm = T)
  ) %>%
  ungroup %>%
  distinct(gse, gsm, method, target_category, sum_peak_chr_count) %>%
  group_by(method, target_category) %>%
  mutate(
    rank = rank(sum_peak_chr_count, ties.method = 'first')
  ) %>%
  ungroup

# -----------------------------------------------------------------------------
# CHR X SIGNAL CLASSIFICATION
# -----------------------------------------------------------------------------

chr_x_signal <- peak_read_chr_table %>%
  left_join(chr_rank_table %>% distinct(gsm, rank)) %>%
  group_by(gsm, category, probe_target, method) %>%
  summarise(
    peak_count = sum(peak_chr_count, na.rm = T)
  ) %>%
  ungroup %>%
  group_by(gsm) %>%
  mutate(
    peak_count_total = sum(peak_count, na.rm = T),
    peak_count_pct = 100*peak_count/sum(peak_count, na.rm = T),
    signal_chr_x = ifelse(peak_count_pct[category == 'chrX'] >= 35, 'high', 'low')
  ) %>%
  ungroup %>%
  filter(peak_count_total >= 30) %>%
  # distinct(gsm, signal_chr_x, method)
  distinct(gsm, signal_chr_x)



for(i in c('mouse')){
  print(i)
  # pdf(file = qq('@{project_directory}/@{i}/plots/kmer_read_position/intersecting/@{i}_peaks_lk_read_intersection_chrX.pdf'), height = 8.25, width = 11.75)
  # pdf(file = qq('@{project_directory}/@{i}/plots/kmer_read_position/intersecting/@{i}_peaks_lk_read_intersection_chrX_non_shuffle.pdf'), height = 8.25, width = 11.75)
  sample_table_skim %>%
    filter(sample_type != 'input', species == i) %>%
    # filter(method == 'RAP') %>%
    # filter(gse == 'GSE46918') %>%
    # filter(gsm == 'GSM3722617') %>%
    inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
    mutate(peak_file_exists = file.exists(qq('@{project_directory}/@{species}/peaks/current/peaks/@{gsm}_peaks.narrowPeak', collapse = F))) %>%
    filter(peak_file_exists) %>%
    group_by(gse, target_transcript) %>%
    group_walk(~({
      print(.y)
      current_sample <- .x %>%
        pull(gsm)
      print(current_sample)
      input_samples <<- sample_table_skim %>%
        filter(sample_type != 'input') %>%
        inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
        filter(gsm %in% current_sample) %>%
        rowwise %>%
        mutate(
          file = qq('@{project_directory}/@{species}/peaks/current/longest_kmer/intersecting_reads/@{gsm}.longest_kmer.chrX.summary.tsv', collapse = F),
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

      intersect_table <<- read_tsv(input_samples, col_names = T, id = 'gsm') %>%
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
        filter(k >= 7, k < 20, kmer_start_read_distance >= -Inf, mutations == 0) %>% # k_threshold = 7 , mutation_tolerance = 0 # kmer_start_read_distance_threshold = -Inf
        # filter(k >= 7, kmer_start_read_distance >= -Inf, mutations == 0) %>% # k_threshold = 7 , mutation_tolerance = 0 # kmer_start_read_distance_threshold = -Inf
        group_by(gsm, mutations, chr_category, query_probe_rep, probe_target_level, sample_type, rep, kmer_start_read_distance) %>%
        summarise(
          count = sum(individual_sum), .groups = 'drop'
        ) %>%
        complete(
          nesting(gsm, mutations, query_probe_rep, chr_category, probe_target_level, sample_type, rep),
          kmer_start_read_distance = min(kmer_start_read_distance):max(kmer_start_read_distance),
          fill = list(count = 0)
        ) %>%
        group_by(gsm, chr_category, query_probe_rep) %>%
        mutate(
          count_pct = count/sum(count),
          kmer_start_read_distance = ifelse(sample_type == 'shuffle', kmer_start_read_distance-0.5, kmer_start_read_distance)
        ) %>%
        ungroup

      # shuffle query_probe_rep are plotted as step lines. Since the x values of step line indicate the exact position of the step
      # it is necessary to shift the x value by -0.5 as the center of columns plotted by ggplot
      # are at 0.5 of the x value (column positioned at x=5 means that the column is centered at 5 - if full area is plotted this means it start at 4.5 and ends at 5.5)
      # Therefore we also add a missing end value (at maximal x value +1 [after 0.5 correction]) which is found in flank_table_end.
      # we also add a value missing for the 0 value which is not present in our data as it represent the kmer position
      intersect_table_end <- intersect_table %>%
        filter(sample_type == 'shuffle') %>%
        group_by(gsm, chr_category, query_probe_rep, mutations) %>%
        slice_max(order_by = kmer_start_read_distance, n = 1, with_ties = FALSE) %>%
        ungroup %>%
        mutate(kmer_start_read_distance = kmer_start_read_distance + 1)

      intersect_table_full <- bind_rows(intersect_table, intersect_table_end)

      possible_facet_vars <- c('cell_line', 'genotype', 'treatment1', 'treatment2')

      intersect_plot_table <- intersect_table_full %>%
        left_join(
          sample_table_skim %>% select(gsm, probe_target, probe_type, cell_line, genotype, treatment1, treatment2),
          by = "gsm"
        ) %>%
        left_join(., chr_x_signal)

      facet_vars_to_keep <- possible_facet_vars[
        sapply(intersect_plot_table[possible_facet_vars], \(x) length(unique(na.omit(x))) > 1)
      ]

      facet_rows <- c('signal_chr_x', facet_vars_to_keep, 'probe_target', 'probe_type', 'gsm')

      intersect_plot <- intersect_plot_table %>%
        ggplot() +
        annotate('rect', xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
                 fill = 'salmon', alpha = 0.5) +
        geom_col(data = . %>% filter(sample_type == 'nonshuffle'),
                 aes(x = kmer_start_read_distance, y = count_pct)) +
        geom_step(data = . %>% filter(sample_type == 'shuffle'),
                  aes(x = kmer_start_read_distance, y = count_pct, group = rep),
                  color = "gray65", linewidth = 0.05) +
        facet_grid2(
          cols = vars(chr_category, probe_target_level),
          rows = vars(!!!syms(facet_rows)),
          scales = 'free_y',
          strip = strip_nested()
        ) +
        xlab('kmer position relative to read start') +
        ylab('% reads') +
        scale_y_continuous(labels = scales::percent, expand = expansion(c(0,0))) +
        scale_x_continuous(expand = expansion(c(0,0))) +
        theme_bw() +
        theme(aspect.ratio = 0.75) +
        labs(title = qq('@{unique(.y$gse)}: @{unique(.y$target_transcript)}'))

      print(intersect_plot)
    })
    )
  # dev.off()
  print(qq('Finished for all @{i} samples'))
}
