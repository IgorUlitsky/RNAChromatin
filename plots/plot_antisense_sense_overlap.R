#!/usr/bin/env Rscript
# =============================================================================
# Script: plot_antisense_sense_overlap.R
# Description: Visualizes the overlap between peaks called with antisense
#              (control) probes and sense (experimental) probes. Antisense probes
#              cannot bind the target RNA but should bind the same DNA, making
#              this a control for DNA-binding specificity. Shows the percentage
#              of sense peaks that intersect antisense peaks, split by chrX vs
#              other chromosomes.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage: Source from main analysis workflow or run standalone
#
# Input Files:
#   - Antisense/sense output TSV:
#     {project_directory}/{species}/plots/antisense_probes/antisense_sense_output.tsv
#
# Output:
#   - PDF: {project_directory}/figures/antisense_sense_overlap.pdf
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong, ggplot2,
#               ggh4x, tidyplot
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
library(ggh4x)
library(tidyplot)

# -----------------------------------------------------------------------------
# 2. CONFIGURATION
# -----------------------------------------------------------------------------

SCRIPT_NAME <- "plot_antisense_sense_overlap.R"

script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) dirname(rstudioapi::getSourceEditorContext()$path)
)
source(file.path(script_dir, "../config/paths.R"))

project_directory <- CHIRP_PROJECT_DIR

source(qq('@{project_directory}/code/utils/functions.R'))

# -----------------------------------------------------------------------------
# 3. INPUT VALIDATION
# -----------------------------------------------------------------------------

info_message("Starting antisense/sense overlap plot", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

config <- validate_pipeline_config(project_directory, SCRIPT_NAME)
config_table <- config$config_table
sample_table <- config$sample_table

sample_table <- sample_table %>%
  left_join(., config_table, by = 'species')

# sample_table_skim for joining treatment/genotype metadata
sample_table_skim <- sample_table %>%
  select(gse, gsm, read_level, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method, genome_assembly)

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

# -----------------------------------------------------------------------------
# 4. DATA LOADING AND PROCESSING
# -----------------------------------------------------------------------------

# Read and combine antisense/sense output from all species
antisense_table <- map_dfr(unique(config_table$species), function(sp) {
  output_path <- qq('@{project_directory}/@{sp}/plots/antisense_probes/antisense_sense_output.tsv')
  if (file.exists(output_path)) {
    read_tsv(output_path, show_col_types = FALSE)
  }
})

if (nrow(antisense_table) == 0) {
  info_message("No antisense/sense output files found, skipping plot", SCRIPT_NAME)
  quit(save = "no", status = 0)
}

# Summarise by chromosome category (chrX vs rest) and compute overlap percentages
antisense_table <- antisense_table %>%
  mutate(
    chr_category = ifelse(str_detect(chromosome, 'chrX'), 'chrX', 'rest')
  ) %>%
  group_by(species, gse, antisense_gsm, sense_gsm, target_transcript, chr_category) %>%
  summarise(
    antisense_count = sum(antisense_count),
    sense_count = sum(sense_count),
    antisense_overlap_count = sum(antisense_overlap_count),
    sense_overlap_count = sum(sense_overlap_count),
    .groups = 'drop'
  ) %>%
  left_join(., sample_table_skim %>% select(gsm, treatment1, treatment2, genotype) %>% dplyr::rename(sense_gsm = gsm)) %>%
  mutate(
    treatment_genotype = coalesce(treatment1, treatment2, genotype),
    antisense_overlap_pct = antisense_overlap_count / antisense_count,
    sense_overlap_pct = sense_overlap_count / sense_count,
    overlap_count_dif = abs(antisense_overlap_count - sense_overlap_count)
  ) %>%
  select(-c(treatment1, treatment2, genotype))

# -----------------------------------------------------------------------------
# 5. VISUALIZATION
# -----------------------------------------------------------------------------

antisense_plot <- antisense_table %>%
  filter(target_transcript == 'Xist') %>%
  mutate(sense_overlap_full_pct = 1) %>%
  tidyplot() %>%
  adjust_size(width = 165.001, height = 30, unit = 'mm') %>%
  # Full column representing the total set of sense peaks
  add(geom_col(aes(x = sense_gsm, y = sense_overlap_full_pct, group = chr_category, fill = chr_category), position = 'dodge', color = NA)) %>%
  add(scale_fill_manual(values = c('#023047', '#fdb714'))) %>%
  # Overlay representing the fraction of sense peaks overlapping antisense peaks
  add(geom_col(aes(x = sense_gsm, y = sense_overlap_pct, group = chr_category), alpha = 0.8, fill = 'white', position = 'dodge', color = 'black')) %>%
  # Facet by target transcript, study, and treatment/genotype
  add(facet_nested(cols = vars(target_transcript, gse, treatment_genotype), scales = 'free_x', space = 'free_x', solo_line = T, nest_line = T)) %>%
  add(labs(x = "sense samples", y = "% sense peaks intersecting\nantisense peaks")) %>%
  add(theme(axis.text.x = element_text(angle = 90, hjust = 1, size = 6))) %>%
  add(scale_y_continuous(limits = c(0, 1), labels = scales::comma))

# -----------------------------------------------------------------------------
# 6. OUTPUT
# -----------------------------------------------------------------------------

output_dir <- qq('@{project_directory}/figures')
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

output_path <- qq('@{output_dir}/antisense_sense_overlap.pdf')
info_message(sprintf("Saving plot to %s", output_path), SCRIPT_NAME)

# Save to PDF
pdf(output_path, width = 8.25, height = 11.75)
print(antisense_plot)
dev.off()

info_message("Antisense/sense overlap plot complete", SCRIPT_NAME)
