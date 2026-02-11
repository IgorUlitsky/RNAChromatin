# =============================================================================
# Script: peak_num_plot.R
# Description: Generates visualizations of peak counts and distributions across
#              samples. Shows total peak numbers, percentage breakdown by peak
#              class (common vs non-common), and cumulative distributions.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage: Source from main analysis workflow (requires config_table, project_directory,
#        my_theme to be defined in the environment)
#
# Input:
#   - Peak count table: {project_directory}/{species}/peaks/common/peak_count_table.txt
#     Contains: gsm, total_peaks, common_peaks, very_common_peaks columns
#
# Output:
#   - Various ggplot objects showing:
#     - Peak counts per sample (log10 scale bar chart)
#     - Percentage breakdown by peak class (stacked bar)
#     - Cumulative distribution of peak counts
#
# Peak Classes:
#   - very_common: Peaks appearing in many samples (likely artifacts)
#   - common: Peaks appearing in multiple samples
#   - non_common: Sample-specific peaks (most biologically relevant)
#
# Dependencies: tidyverse, GetoptLong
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

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_peak_counts.R"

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
info_message("Starting to plot reads intersecting with longest kmers", SCRIPT_NAME)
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
  
  # -------------------------------------------------------------------------
  # 1. Data Loading and Pre-processing
  # -------------------------------------------------------------------------
  
  # Read peak counts
  peaks_table <<- read_tsv(qq('@{project_directory}/@{i}/peaks/common/peak_count_table.txt'))
  
  # Process peaks table: calculate non-common peaks, ranks, and filter empty samples
  peaks_table <<- peaks_table %>%
    mutate(non_common_peaks = total_peaks - (common_peaks + very_common_peaks)) %>%
    filter(total_peaks != 0) %>% 
    select(gsm, contains('peaks')) %>%
    mutate(rank = rank(total_peaks, ties.method = 'first') - 1) %>%
    relocate(non_common_peaks, common_peaks, very_common_peaks, .after = total_peaks)
  
  # Set theme
  theme_set(my_theme)
  
  # -------------------------------------------------------------------------
  # 2. Peak Count Plots (Bar Charts)
  # -------------------------------------------------------------------------
  
  # Log10 scale plot (primary visualization)
  peaks_count_plot_log10 <- ggplot() +
    geom_hline(yintercept = c(10, 10^2, 10^3, 10^4, 10^5), color = 'gray', alpha = 0.2) +
    geom_col(data = peaks_table, aes(x = rank, y = total_peaks)) +
    scale_y_log10(labels = scales::comma, 
                  breaks = c(10, 10^2, 10^3, 10^4, 10^5), 
                  expand = expansion(mult = c(0, 0.05))) +
    ylab('# peaks (log10)') +
    theme(axis.text.x = element_blank(), 
          axis.ticks.x = element_blank(), 
          axis.title.x = element_blank())
  
  # -------------------------------------------------------------------------
  # 3. Peak Distribution Plot (Percentage Stacked Bar)
  # -------------------------------------------------------------------------
  
  # Calculate percentages for peak classes
  peaks_table_pct <- peaks_table %>% 
    mutate(across(non_common_peaks:very_common_peaks, ~100 * (. / total_peaks))) %>%
    pivot_longer(cols = non_common_peaks:very_common_peaks, names_to = 'peak_class', values_to = 'percent') %>%
    mutate(
      peak_class = factor(peak_class, 
                         levels = c('mito_peaks', 'very_common_peaks', 'common_peaks', 'non_common_peaks'), 
                         labels = c('mitochondrial', 'very common', 'common', 'non-common'), 
                         ordered = T),
      fill_color = case_when(
        peak_class == 'very common' ~ '#023047',
        peak_class == 'common' ~ '#219ebc',
        peak_class == 'non-common' ~ '#ffb703'
      )
    )
  
  peaks_pct_plot <- ggplot() +
    geom_col(data = peaks_table_pct, aes(x = rank, y = percent, fill = fill_color)) +
    scale_fill_identity() +
    scale_y_continuous(labels = scales::percent_format(scale = 1)) +
    theme(legend.position = 'top', 
          legend.title = element_blank(), 
          axis.title.x = element_blank(), 
          axis.title.y = element_blank(), 
          legend.spacing.x = unit(0.4, 'cm'), 
          axis.text.x = element_blank(), 
          axis.ticks.x = element_blank())
  
  # -------------------------------------------------------------------------
  # 4. Sample Description Panel (New Geometry Logic)
  # -------------------------------------------------------------------------
  
  # A. Join Metadata
  # Join peak data with GSM metadata and Probe metadata
  # Create numeric categories for ordering: Method (top) -> Input -> ProbeType -> RNAtype (bottom)
  peaks_desc_data <- left_join(
    peaks_table,
    sample_table %>%
      select(gse, gsm, read_level, cell_line, probe_target, probe_type, rna_type, treatment1, treatment2, gsm_input, method) %>%
      mutate(
        probe_type = ifelse(str_detect(probe_type, 'even|odd'), 'even\\odd', probe_type),
        has_input = as.character(str_detect(gsm_input, 'GSM\\d+'))
      ) %>%
      select(-gsm_input)
  ) %>%
    pivot_longer(cols = c(probe_type:rna_type, method:has_input), names_to = 'type_categ', values_to = 'type_value') %>%
    mutate(
      type_categ_numbered = case_when(
        type_categ == 'method'     ~ '1_method',
        type_categ == 'has_input'   ~ '2_has_input',
        type_categ == 'probe_type'  ~ '3_probe_type',
        type_categ == 'rna_type'    ~ '4_rna_type'
      )
    ) %>%
    left_join(
      .,
      left_join(
        probe_table %>%
          dplyr::count(gse, probe_target, level, name = 'probe_count') %>%
          dplyr::rename('probe_type' = 'level'),
        sample_table_skim %>% select(gse, gsm, probe_target, probe_type),
        by = c('gse', 'probe_target', 'probe_type')
      ) %>% select(gsm, probe_count),
      by = "gsm"
    ) %>%
    mutate(probe_count_chr = as.character(probe_count))
  
  # B. Filter and Number Categories
  # Convert categories to factors/numbers for y-axis positioning
  peaks_desc_data_filtered <- peaks_desc_data %>%
    group_by(type_categ) %>%
    mutate(n_distinct_val = n_distinct(type_value, na.rm = TRUE)) %>%
    ungroup() %>%
    mutate(type_categ_numbered = as.numeric(as.factor(type_categ_numbered)))
  
  # C. Geometry Calculation
  # Define custom heights using geom_rect logic instead of standard geom_tile
  # - full_h: Standard height for rows (0.924)
  # - meth_h: Reduced height for the 'method' row (13% of standard)
  peaks_desc_plot_data <- peaks_desc_data_filtered %>%
    mutate(
      full_h = 0.924,
      meth_h = 0.13*0.924,
      
      # Y boundaries: anchored to the top of the row (+0.5)
      ymax = type_categ_numbered + 0.5,
      # If it's the method row, use the smaller height, otherwise use full height
      ymin = ifelse(str_detect(type_categ, "method"), 
                    ymax - meth_h, 
                    ymax - full_h),
      
      # X boundaries: width of 0.924 centered on rank
      xmin = rank - 0.462,
      xmax = rank + 0.462
    )
  
  # D. Label Positioning
  # Calculate the absolute bottom y-coordinate for each sample (column) to anchor text labels
  tile_bottoms <- peaks_desc_plot_data %>%
    group_by(rank) %>%
    summarise(y_anchor = min(ymin), probe_count_chr = dplyr::first(probe_count_chr))
  
  # E. Create the Plot
  sample_desc_plot <- ggplot(peaks_desc_plot_data) +
    geom_rect(aes(
      xmin = xmin, xmax = xmax, 
      ymin = ymin, ymax = ymax, 
      fill = type_value
    ), color = NA) +
    
    geom_text(data = tile_bottoms,
              aes(x = rank, y = y_anchor, label = probe_count_chr),
              angle = 90, hjust = 1, vjust = 0.5, 
              nudge_y = -0.05, size = 2/3) +
    
    scale_fill_manual(
      values = c(
        "even\\odd"      = "#146d9c", "single" = "#622f71", "lncRNA" = "#f89a1c",
        "exogenous gene" = "#d94036", "multi-copy" = "#fce280", "NSC" = "#e1577b", 
        "AS-control" = "#f3c317", "microRNA" = "#9a303e", "mRNA" = "#9a303e",
        "TRUE" = "#26997f", "ChIRP" = "#ffffff", "CHART" = "#f15a29",
        "CHIRT" = "#ffffff", "RAP" = "#231f20", "FALSE" = "#cccccc"
      ),
      na.value = "#ffffff", name = 'RNA type'
    ) +
    scale_y_continuous(
      breaks = sort(unique(peaks_desc_plot_data$type_categ_numbered)),
      labels = peaks_desc_plot_data %>% 
        distinct(type_categ_numbered, type_categ) %>% 
        arrange(type_categ_numbered) %>% pull(type_categ),
      expand = expansion(mult = c(0.2, 0.05))
    ) +
    scale_x_continuous() + 
    theme(
      axis.title = element_blank(), 
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      legend.position = 'top', 
      legend.key.size = unit(0.2, 'cm'),
      panel.background = element_blank(),
      axis.line.y = element_line(color = "black"),
      axis.line.x = element_blank(),
      plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "mm") 
    ) +
    coord_cartesian(clip = "off")
  
  
  # -------------------------------------------------------------------------
  # 5. Output
  # -------------------------------------------------------------------------
  pdf(file = qq('@{project_directory}/@{i}/plots/peak_plot.pdf'), height = 8.25, width = 11.75)
  # Use plot_resize (external function) for final layout
  peaks_count_plot_log10 <- plot_resize(peaks_count_plot_log10 + theme(axis.line.x.bottom = element_blank()), height = 50, width = 165)
  peaks_pct_plot <- plot_resize(peaks_pct_plot + theme(legend.position = 'none', axis.line.x.bottom = element_blank()), height = 25, width = 165)
  sample_desc_plot <- plot_resize(sample_desc_plot, height = 15, width = 165)
  
  print(peaks_count_plot_log10)
  print(peaks_pct_plot)
  print(sample_desc_plot)
  print(plot_resize(peaks_count_plot_log10 + theme(axis.line.x.bottom = element_blank()), height = 50, width = 165) / plot_resize(peaks_pct_plot + theme(legend.position = 'none', axis.line.x.bottom = element_blank()), height = 25, width = 165) / plot_resize(sample_desc_plot, height = 15, width = 165))
  
  dev.off()
}
