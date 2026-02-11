# =============================================================================
# Script: plot_read_flanking.R
# Description: Visualizes read coverage in flanking regions around longest k-mer
#              positions. Shows 3' and 5' flanking read distributions as mirrored
#              bar/step plots, with shuffle controls overlaid.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Flanking read summary: {project_directory}/{species}/peaks/current/
#     longest_kmer/flanking_nonintersecting_reads/summary/{gsm}.combined.summary.tsv
#
# Output:
#   - PDF plots: {project_directory}/{species}/plots/kmer_read_position/flanking/
#                {species}_peaks_lk_read_flanking.pdf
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
SCRIPT_NAME <- "plot_read_flanking.R"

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
info_message("Starting flanking read plots", SCRIPT_NAME)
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


# -----------------------------------------------------------------------------
# MAIN PROCESSING LOOP - Generate plots for human and mouse
# -----------------------------------------------------------------------------

for(i in c('human', 'mouse')){
  print(i)
  pdf(file = qq('@{project_directory}/@{i}/plots/kmer_read_position/flanking/@{i}_peaks_lk_read_flanking.pdf'), height = 8.25, width = 11.75)
  sample_table_skim %>%
    filter(sample_type != 'input', species == i) %>%
    inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
    mutate(flanking_file_exists = file.exists(qq('@{project_directory}/@{species}/peaks/current/longest_kmer/flanking_nonintersecting_reads/summary/@{gsm}.combined.summary.tsv', collapse = F))) %>%
    filter(flanking_file_exists) %>%
    group_by(gse, target_transcript) %>%
    group_walk(~({
      print(.y)
      current_sample <- .x %>%
        pull(gsm)
      print(current_sample)
      input_samples <- sample_table_skim %>%
        filter(sample_type != 'input') %>%
        inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
        filter(gsm %in% current_sample) %>%
        rowwise %>%
        mutate(
          file = qq('@{project_directory}/@{species}/peaks/current/longest_kmer/flanking_nonintersecting_reads/summary/@{gsm}.combined.summary.tsv', collapse = F),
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

      flank_table <- read_tsv(input_samples, id = 'filename', col_names = T) %>%
        mutate(
          gsm = str_extract(filename, 'GSM\\d+'),
          query_probe_rep_split = str_split(query_probe_rep, '\\.'),
          length_query_probe_rep_split = map_int(query_probe_rep_split, length),
          probe_target = map_chr(query_probe_rep_split, 1),
          probe_level = map_chr(query_probe_rep_split, 2),
          probe_target_level = map_chr(query_probe_rep_split, ~ str_c(.x[1], '.', .x[2])),
          rep = as.integer(str_extract(query_probe_rep, '(?<=\\.)\\d+$')),
          sample_type = ifelse(length_query_probe_rep_split == 2, 'nonshuffle', 'shuffle')
        ) %>%
        select(-c(query_probe_rep_split, length_query_probe_rep_split)) %>%
        # summing up counts across all kmer lengths of a given sample, mutation, query_probe_rep, kmer_distance, and flank_end
        group_by(gsm, mutations, query_probe_rep, probe_target_level, sample_type, rep, kmer_distance, flank_end) %>%
        summarise(
          count = sum(count), .groups = 'drop'
        ) %>%
        group_by(gsm, mutations, query_probe_rep, probe_target_level, sample_type, rep) %>%
        mutate(
          sum_count = sum(count),
          count_pct = ifelse(flank_end == "3", count/sum(count), -(count/sum(count))),
          kmer_distance = case_when(
            flank_end == '3' & sample_type == 'shuffle' ~ kmer_distance - 0.5,
            flank_end != '3' & sample_type == 'shuffle' ~ -kmer_distance - 0.5,
            flank_end == '3' & sample_type != 'shuffle' ~ kmer_distance,
            flank_end != '3' & sample_type != 'shuffle' ~ -kmer_distance
          )
        ) %>%
        ungroup

      # shuffle query_probe_rep are plotted as step lines. Since the x values of step line indicate the exact position of the step
      # it is necessary to shift the x value by -0.5 as the center of columns plotted by ggplot
      # are at 0.5 of the x value (column positioned at x=5 means that the column is centered at 5 - if full area is plotted this means it start at 4.5 and ends at 5.5)
      # Therefore we also add a missing end value (at maximal x value +1 [after 0.5 correction]) which is found in flank_table_end.
      # we also add a value missing for the 0 value which is not present in our data as it represent the kmer position
      flank_table_end <- flank_table %>%
        filter(sample_type == 'shuffle') %>%
        group_by(gsm, query_probe_rep, mutations) %>%
        slice_max(order_by = kmer_distance, n = 1, with_ties = FALSE) %>%
        ungroup %>%
        mutate(kmer_distance = kmer_distance + 1)

      flank_table_zero <- flank_table_end %>%
        mutate(
          kmer_distance = -0.5,
          count = 0,
          sum_count = 0,
          count_pct = 0
        )

      flank_table_full <- bind_rows(flank_table, flank_table_end, flank_table_zero)

      y_limits_table <- flank_table_full %>%
        filter(mutations == 0) %>%
        group_by(gsm) %>%
        summarise(y_max = max(abs(count_pct), na.rm = TRUE) * 1.1, .groups = "drop")

      flank_table_full <- flank_table_full %>%
        left_join(y_limits_table, by = "gsm")

      possible_facet_vars <- c('cell_line', 'genotype', 'treatment1', 'treatment2')

      flank_plot_table <- flank_table_full %>%
        filter(mutations == 0) %>%
        left_join(
          sample_table_skim %>% select(gsm, probe_target, probe_type, cell_line, genotype, treatment1, treatment2),
          by = "gsm"
        )

      facet_vars_to_keep <- possible_facet_vars[
        sapply(flank_plot_table[possible_facet_vars], \(x) length(unique(na.omit(x))) > 1)
      ]

      facet_rows <- c(facet_vars_to_keep, 'probe_target', 'probe_type', 'gsm')

      flank_plot <- flank_plot_table %>%
        ggplot() +
        # shaded regions
        annotate('rect', xmin = -0.5, xmax = 0.5, ymin = -Inf, ymax = Inf, fill = 'salmon', alpha = 0.5) +
        annotate('rect', xmin = -Inf, xmax = -0.5, ymin = -Inf, ymax = 0, fill = '#A8FA72', alpha = 0.3) +
        annotate('rect', xmin = 0.5, xmax = Inf, ymin = 0, ymax = Inf, fill = '#72ECFA', alpha = 0.3) +

        # Non-shuffle bars
        geom_col(data = . %>% filter(sample_type == 'nonshuffle'),
                 aes(x = kmer_distance, y = count_pct)) +

        # Shuffle lines
        geom_step(data = . %>% filter(sample_type == 'shuffle'),
                  aes(x = kmer_distance, y = count_pct, group = rep),
                  color = "gray65", linewidth = 0.25) +

        # Invisible points to enforce custom y-limits per row (gsm)
        geom_blank(aes(x = 0, y = y_max)) +
        geom_blank(aes(x = 0, y = -y_max)) +

        facet_grid2(
          cols = vars(probe_target_level),
          rows = vars(!!!syms(facet_rows)),
          scales = 'free_y',
          strip = strip_nested()
        ) +
        xlab('read start distance from kmer') +
        ylab('% reads') +
        scale_y_continuous(labels = scales::percent, expand = expansion(c(0, 0))) +
        scale_x_continuous(expand = expansion(c(0, 0))) +
        theme_bw() +
        theme(aspect.ratio = 0.75) +
        labs(title = qq('@{unique(.y$gse)}: @{unique(.y$target_transcript)}'))

      print(flank_plot)
    })
    )
  dev.off()
  print(qq('Finished for all @{i} samples'))
}
