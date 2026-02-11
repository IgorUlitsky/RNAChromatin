# =============================================================================
# Script: plot_study_characteristics.R
# Description: Generates summary visualizations of study characteristics across
#              the ChIRP/RAP/CHART dataset. Shows distributions of methods,
#              probe designs, controls, and other experimental parameters.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Output:
#   - Study parameter summary bar plots
#
# Dependencies: tidyverse, tidyplot, GetoptLong
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(tidyplot)
library(GetoptLong)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_study_characteristics.R"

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
info_message("Starting study characteristics plots", SCRIPT_NAME)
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

# -------------------------------------------------------------------------
# 1. Data Preparation
# -------------------------------------------------------------------------

sample_table_count <- sample_table %>%
  select(gse, gsm, gsm_input, read_level, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method, rna_type) %>%
  filter(sample_type != 'input') %>% # Dali uses an input sample from Paupar, and therefore has 2 gse (one for the input)
  mutate(species = factor(species))

# -------------------------------------------------------------------------
# 2. Categorical Aggregations
# -------------------------------------------------------------------------

# A. Number of studies per species
studies_per_species <- sample_table_count %>%
  distinct(gse, species) %>%
  group_by(species) %>%
  dplyr::count() %>%
  mutate(
    category_value = as.character(species),
    category = 'numberOfStudies',
    category_level = 1
  )

# B. Methods used per species
methods_per_species <- sample_table_count %>%
  distinct(species, gse, method) %>%
  group_by(species) %>%
  dplyr::count(method) %>%
  dplyr::rename('category_value' = 'method') %>%
  mutate(
    category = 'method',
    category_level = 2
  )

# C. Presence of input samples
input_presence <- sample_table_count %>%
  group_by(gse) %>%
  mutate(has_input = as.character(any(!is.na(gsm_input)))) %>%
  distinct(gse, species, has_input) %>%
  group_by(species, has_input) %>%
  dplyr::count() %>%
  dplyr::rename('category_value' = 'has_input') %>%
  ungroup() %>%
  mutate(
    category = 'has_input',
    category_level = 3
  )

# D. Presence of biological replicates
replicate_presence <- sample_table_count %>%
  group_by(gse, probe_target, probe_type, treatment1, treatment2, genotype) %>%
  add_count() %>%
  ungroup() %>%
  group_by(gse) %>%
  mutate(has_replicates = as.character(!all(n == 1))) %>%
  distinct(gse, species, has_replicates) %>%
  group_by(species) %>%
  dplyr::count(has_replicates) %>%
  ungroup() %>%
  dplyr::rename('category_value' = 'has_replicates') %>%
  mutate(
    category = 'has_replicates', 
    category_level = 4
  )

# E. Probe design levels (even/odd vs single)
probe_design_levels <- sample_table_count %>%
  filter(probe_target != 'LacZ') %>%
  distinct(species, gse, probe_target, probe_type) %>%
  group_by(gse, probe_target) %>%
  add_count() %>%
  ungroup() %>% 
  group_by(gse) %>%
  mutate(probe_levels = ifelse(any(n == 2), 'even\\odd', 'single')) %>%
  distinct(gse, species, probe_levels) %>%
  group_by(species) %>%
  dplyr::count(probe_levels) %>%
  ungroup() %>%
  dplyr::rename('category_value' = 'probe_levels') %>%
  mutate(
    category = 'probe_levels', 
    category_level = 5
  )

# F. Probe set controls (exogenous, NSC, AS-control)
probe_set_controls <- sample_table_count %>%
  distinct(species, gse, rna_type) %>%
  group_by(gse) %>%
  mutate(
    controls = any(rna_type %in% c('exogenous gene', 'NSC', 'AS-control')),
    controls = ifelse(controls, rna_type[which(rna_type %in% c('exogenous gene', 'NSC', 'AS-control'))], NA)
  ) %>%
  ungroup() %>%
  distinct(species, gse, controls) %>%
  group_by(species) %>%
  dplyr::count(controls) %>%
  ungroup() %>%
  dplyr::rename('category_value' = 'controls') %>%
  mutate(
    category = 'probe_set_controls', 
    category_level = 6
  )

# G. Genetic and Library Preparation Controls
genetic_library_controls <- sample_table_count %>%
  mutate(
    perturbation = case_when(
      gse != 'GSE154328' & target_transcript != 'Xist' & str_detect(genotype, 'KO|del') ~ 'genetic:KO', # Xist studies have KO of XCI facilitating factors and not Xist KO. Other factors are KO in GSE154328
      str_detect(treatment1, 'ASO') | str_detect(treatment2, 'ASO') ~ 'genetic:KD',
      str_detect(treatment1, 'RNase$') |  str_detect(treatment2, 'RNase$') ~ 'libraryPrep:RNasePreTreatment',
      str_detect(treatment1, 'RNAse H') |  str_detect(treatment2, 'RNAse H') ~ 'libraryPrep:NoRNAseHElution',
      .default = NA
    )
  ) %>%
  group_by(gse) %>%
  mutate(
    perturbation = ifelse(any(!is.na(perturbation)), unique(perturbation[which(!is.na(perturbation))]), NA)
  ) %>%
  ungroup() %>%
  separate(perturbation, into = c('control_category', 'controls'), sep = ':') %>%
  distinct(species, gse, control_category, controls) %>%
  group_by(species) %>%
  dplyr::count(controls) %>%
  ungroup() %>%
  dplyr::rename('category_value' = 'controls') %>%
  mutate(
    category = 'genetic_library_controls', 
    category_level = 7
  )

# -------------------------------------------------------------------------
# 3. Main Visualization (Ordered Levels)
# -------------------------------------------------------------------------

# 1. Define the specific order for the levels (stacking order)
value_levels <- c(
  # numberOfStudies
  "human", "mouse",
  # method
  # "RAP", "CHART", "CHIRT", "ChIRP"
  #methodtest
  "RAP", "CHART", "CHIRT", "ChIRP",
  # has_input / has_replicates
  "TRUE", "FALSE",
  # probe_levels
  "even\\odd", "single",
  # probe_set_controls 
  "AS-control", "NSC", "exogenous gene",
  # genetic_library_controls
  "KO", "KD", "NA", "NoRNAseHElution", "RNasePreTreatment"
)

# 2. Update Color Palette (Updated 'empty' to 'NA' to match your list)
custom_colors <- c(
  "human"             = "#989898",
  "mouse"             = "#676767",
  "ChIRP"             = "#9a1b28",
  "CHART"             = "#cb7988",
  "CHIRT"             = "#b33e53",
  "RAP"               = "#e6b8bf",
  "FALSE"             = "#fed1a2",
  "TRUE"              = "#f68c40",
  "even\\odd"         = "#442e8d",
  "single"            = "#aa9fcd",
  "NSC"               = "#3e9fb3",
  "exogenous gene"    = "#128299",
  "AS-control"        = "#b9dee6",
  "NA"                = "#ffffff", 
  "KD"                = "#6aadd6",
  "KO"                = "#3082bd",
  "RNasePreTreatment" = "#9ecae1",
  "NoRNAseHElution"   = "#c7dbee"
)

# 3. Plotting
bind_rows(studies_per_species, methods_per_species, input_presence, replicate_presence, probe_design_levels, probe_set_controls, genetic_library_controls) %>%
  mutate(
    species = factor(species, levels = rev(c('human', 'mouse'))),
    category = factor(category, levels = c(
      'numberOfStudies', 'method', 'has_input', 'has_replicates', 
      'probe_levels', 'probe_set_controls', 'genetic_library_controls'
    )),
    category_value = ifelse(is.na(category_value), "NA", category_value),
    
    # This factor call locks in the Bottom-to-Top order defined above
    category_value = factor(category_value, levels = value_levels)
  ) %>%
  
  # Sort data: Species first (Human bottom, Mouse top), then by the value levels
  arrange(species, category_value) %>%
  
  ggplot() +
  # Dashed line for Human/Mouse separation
  geom_hline(yintercept = studies_per_species %>% filter(species == 'human') %>% pull(n), linetype = 'dashed') +
  
  # Plot columns
  # width = 0.6 makes the columns thinner (more space between them)
  geom_col(aes(x = category, y = n, fill = category_value, group = species), width = 0.6) +
  
  scale_fill_manual(values = custom_colors) +
  scale_x_discrete(labels = c(
    "species", "method", "input\ncontrol", "replicates", 
    "probes", "control\nprobes", "control\nsamples"
  )) +
  scale_y_continuous(expand = expansion(add = c(0, 1))) +
  theme(
    legend.position = 'top',
    axis.title.y = element_blank()
  )



study_parameters_plot <- bind_rows(studies_per_species, methods_per_species, input_presence, replicate_presence, probe_design_levels, probe_set_controls, genetic_library_controls) %>%
  mutate(
    species = factor(species, levels = rev(c('human', 'mouse'))),
    category = factor(category, levels = c(
      'numberOfStudies', 'method', 'has_input', 'has_replicates', 
      'probe_levels', 'probe_set_controls', 'genetic_library_controls'
    )),
    outline_color = ifelse(is.na(category_value), "black", NA),
    category_value = ifelse(is.na(category_value), "NA", category_value),
    category_value = factor(category_value, levels = value_levels),
  ) %>%
  
  # 1. Sort data to ensure stacking order (Human bottom -> Mouse top)
  arrange(desc(species), category_value) %>%
  
  # 2. Calculate the midpoint for labels based on the stack
  # We group by the X-axis (category) and calculate the cumulative sum of 'n'
  group_by(category) %>%
  mutate(
    # Top of the current segment
    y_top = cumsum(n), 
    # Midpoint of the current segment (Top - half height)
    label_y = y_top - (n / 2) 
  ) %>%
  ungroup() %>%
  
  ggplot() +
  
  # Reference line (Human/Mouse separation)
  geom_hline(yintercept = studies_per_species %>% filter(species == 'human') %>% pull(n), linetype = 'dashed') +
  
  # Main Bars (Uses full data)
  geom_col(aes(x = category, y = n, fill = category_value, group = species, color = outline_color), width = 0.6, linewidth = 0.1) +
  
  # --- LABEL SET 1: Counts on the RIGHT (for all valid segments) ---
  geom_text(
    data = . %>% filter(category_value != "NA"), 
    aes(x = category, y = label_y, label = n),
    nudge_x = 0.38,  # Push label to the right (since bar width is 0.6, edge is at 0.3)
    size = 3,        # Adjust text size
    hjust = 0.5,        # Left-align text so it starts right after the nudge
    angle = 90
  ) +
  
  # --- LABEL SET 2: Names on the LEFT (Species and Method only) ---
  geom_text(
    data = . %>% filter(category %in% c('numberOfStudies', 'method')), 
    aes(x = category, y = label_y, label = category_value),
    nudge_x = -0.38, 
    size = 3,
    hjust = 0.5, # Right-align
    angle = 90
  ) +
  
  scale_fill_manual(values = custom_colors) +
  scale_x_discrete(labels = c(
    "species", "method", "input\ncontrol", "replicates", 
    "probes", "control\nprobes", "control\nsamples"
  )) +
  scale_y_continuous(expand = expansion(add = c(0, 5))) + # Added slight buffer for top labels
  theme(
    legend.position = 'top',
    axis.title.y = element_blank()
  ) +
  scale_colour_identity()


print(plot_resize(study_parameters_plot, height = 40, width = 140))


# -------------------------------------------------------------------------
# 4. Exploratory Summaries (Unused in main plot)
# -------------------------------------------------------------------------

# Summary of probe types excluding controls
sample_table_count %>%
  filter(!(rna_type %in% c('exogenous gene', 'NSC', 'AS-control')), 
         !(gse == 'GSE90574' & probe_target == '7SK'), 
         probe_target != 'Ppib', 
         probe_target != 'Xist_40') %>%
  group_by(species, gse, probe_target) %>%
  summarise(
    probe_type = str_c(sort(unique(probe_type)), collapse = ',')
  ) %>%
  group_by(species) %>%
  dplyr::count(probe_type)

# Summary of probe types per method
sample_table_count %>%
  filter(!(rna_type %in% c('exogenous gene', 'NSC', 'AS-control')), 
         !(gse == 'GSE90574' & probe_target == '7SK'), 
         probe_target != 'Ppib', 
         probe_target != 'Xist_40') %>%
  group_by(species, gse, probe_target, method) %>%
  summarise(
    probe_type = str_c(sort(unique(probe_type)), collapse = ',')
  ) %>%
  group_by(method, species) %>%
  dplyr::count(probe_type)
