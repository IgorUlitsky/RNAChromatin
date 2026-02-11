# =============================================================================
# Script: plot_kmer_goi_hits.R
# Description: Generates heatmaps showing k-mer hit ratios for genes of interest
#              (GOI). Visualizes what fraction of peaks contain k-mers at each
#              length (7-20) for the target gene's probe sequences.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage: Source from main analysis workflow or run interactively
#
# Input:
#   - K-mer count files: {project_directory}/{species}/plots/goi_hits_ratio/count/*_counts.txt
#
# Output:
#   - PDF plots: {project_directory}/{species}/plots/goi_hits_ratio/goi_hits_kmer_{species}.pdf
#
# Visualization:
#   - Heatmaps with k-mer length (7-20) on x-axis
#   - Rows faceted by study, target gene, and sample
#   - Fill color represents hit ratio (0-1 scale)
#   - Separate plots for raw samples, processed samples, and published peaks
#
# Dependencies: tidyverse, GetoptLong, ggh4x (for facet_nested), viridis
# =============================================================================

## ---- library loading ---------------------
library(stringr)
library(tidyr)
library(dplyr)
library(purrr)
library(magrittr)
library(readr)
library(GetoptLong)
library(ggplot2)
library(ggh4x)
library(viridis)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_kmer_goi_hits.R"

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
info_message("Starting to plot k-mer GOI hit ratios", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

# Validate configuration files and load tables
# This checks that config.xlsx and sample_table.xlsx exist and have required columns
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

# -----------------------------------------------------------------------------
# MAIN PROCESSING LOOP - Generate plots for each species
# -----------------------------------------------------------------------------

for(i in config_table$species){
  print(i)
  setwd(qq('@{project_directory}/@{i}/plots/goi_hits_ratio/count'))
  goi_hit_tbl <- read_tsv(file = list.files(), col_names = T, id = 'sample_name') %>%
    filter(str_detect(query_probe_rep, 'shuffle', negate = T)) %>%
    mutate(
      sample_name = str_replace(sample_name, '_counts\\.txt$', ''),
      sample_name_split = sample_name %>%
        sample_name_restore() %>%
        str_split(pattern = '\\.'),
      gse = sample_name_split %>% map_chr(~ .x[1]),
      probe_target = sample_name_split %>% map_chr(~ .x[3]),
      probe_types = ifelse(str_detect(query_probe_rep, 'single'), 'single', 'paired'),
      probe_type_query = case_when(
        str_detect(query_probe_rep, 'even') ~ 'even',
        str_detect(query_probe_rep, 'odd') ~ 'odd',
        str_detect(query_probe_rep, 'single') ~ 'single',
      ),
      sample_category = case_when(
        sample_category == 'raw' ~ 'raw',
        str_detect(sample, 'union|intersect') ~ 'processed',
        TRUE ~ 'published'
      )
    ) %>%
    filter(str_detect(query_probe_rep, 'shuffle', negate = T), str_detect(query_probe_rep, probe_target)) %>%
    distinct(sample, k, mutations, query_probe_rep, ratio, species, sample_category, gse, probe_target, probe_types, probe_type_query) 
    
    # printing plots to PDF 
    pdf(qq('@{project_directory}/@{i}/plots/goi_hits_ratio/goi_hits_kmer_@{i}.pdf'))
    
    # looping on sample category to generate plots
    goi_hit_tbl %>%
      group_by(species, sample_category) %>%
      group_walk(.keep = T, ~({
        if(.y$sample_category == 'raw'){
          goi_hit_plot_tbl <- .x %>%
            left_join(
              .,
              sample_table_skim %>%
                select(gse, gsm, probe_target, probe_type) %>%
                dplyr::rename(sample = gsm)
            ) %>%
            dplyr::rename(probe_type_sample = probe_type)
          print(goi_hit_plot_tbl)
          
          p <- ggplot(goi_hit_plot_tbl %>% distinct() %>% mutate(probe_types2 = probe_types)) +
            geom_raster(aes(x = k, y = 1, fill = ratio)) +
            facet_nested(cols = vars(probe_types, mutations, probe_type_query), rows = vars(probe_types2, gse, probe_target, probe_type_sample, sample), scales = 'free_y', strip = strip_nested(bleed = F)) +
            scale_fill_viridis(limits = c(0, 1)) +
            scale_x_continuous(limits = c(6.5,20.5), expand = expansion(0,0), breaks = 7:20) +
            scale_y_continuous(expand = expansion(0,0)) +
            theme_classic() +
            theme(aspect.ratio = 1/14, axis.title.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), panel.spacing.y = unit(0, "mm"), strip.text.y.left = element_text(angle = 0)) +
            labs(title = qq('@{.y$species} @{.y$sample_category}'))
          print(p)
        } else {
          p <- ggplot(.x %>% distinct()) +
            geom_raster(aes(x = k, y = 1, fill = ratio)) +
            facet_nested(cols = vars(probe_types, mutations, probe_type_query), rows = vars(gse, probe_target, sample), scales = 'free_y', strip = strip_nested(bleed = F)) +
            scale_fill_viridis(limits = c(0, 1)) +
            scale_x_continuous(limits = c(6.5,20.5), expand = expansion(0,0), breaks = 7:20) +
            scale_y_continuous(expand = expansion(0,0)) +
            theme_classic() +
            theme(aspect.ratio = 1/14, axis.title.y = element_blank(), axis.ticks.y = element_blank(), axis.text.y = element_blank(), panel.spacing.y = unit(0, "mm"), strip.text.y.left = element_text(angle = 0)) +
            labs(title = qq('@{.y$species} @{.y$sample_category}'))
          print(p)
        }
      }))  
    dev.off()
}