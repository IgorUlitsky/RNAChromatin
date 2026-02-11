# ==============================================================================
# Method Comparison Plots for RNA-chromatin Sequencing Analysis
# ==============================================================================
# This script processes peak calling data from ChIRP, RAP, CHART-seq experiments
# and generates visualization plots comparing chromosome distributions across
# different methods and target categories (Xist, Tsix, other).
# ==============================================================================


# ==============================================================================
# SECTION 1: LOAD REQUIRED LIBRARIES
# ==============================================================================

library(tidyverse)
library(tidyplot)
library(GetoptLong)
library(patchwork)
library(ggh4x)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_method_comparison.R"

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
info_message("Starting method comparison plots", SCRIPT_NAME)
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

theme_set(my_theme)

# ==============================================================================
# SECTION 2: DATA COLLECTION - PEAK SIZE DATA
# ==============================================================================
# Extract peak sizes from narrowPeak files for each sample
# Creates nested tibble with peak sizes grouped by chromosome category (chrX vs rest)

peak_size_table_nested <- tibble()

sample_table_skim %>%
  filter(sample_type != "input") %>%
  filter(method == 'RAP' | method == 'CHART', sample_type != 'input') %>%
  rowwise() %>%
  group_walk(~({
    # Construct path to narrowPeak file
    peak_file <- qq('@{project_directory}/@{.$species}/peaks/current/peaks/@{.$gsm}_peaks.narrowPeak')
    file_exists <- file.exists(peak_file)
    
    # Process file if it exists and is not empty
    if (file_exists && nrow(read_tsv(peak_file)) != 0) {
      # Define narrowPeak column names (standard ENCODE format)
      np_cols <- c('chr', 'start', 'end', 'name', 'score', 'strand', 
                   'signalValue', 'pValue', 'qValue', 'peak')
      
      read_tsv(peak_file, col_names = np_cols, show_col_types = FALSE) %>%
        mutate(
          gsm = .x$gsm,
          peak_size = end - start,
          # Categorize peaks: chrX vs all other chromosomes
          category = ifelse(str_detect(chr, 'chrX'), 'chrX', 'rest')
        ) %>%
        group_by(gsm, chr, category) %>%
        summarise(peak_sizes = list(peak_size), .groups = "drop") %>%
        bind_rows(peak_size_table_nested, .) ->> peak_size_table_nested
    } else {
      message(qq("peak file for @{.x$gsm} doesn't exist"))
    }
  }))


# ==============================================================================
# SECTION 3: DATA COLLECTION - PEAK COUNTS PER CHROMOSOME
# ==============================================================================
# Count number of peaks per chromosome for each sample

peak_chr_table <- tibble()

sample_table_skim %>%
  filter(sample_type != "input") %>%
  filter(method == 'RAP' | method == 'CHART', sample_type != 'input') %>%
  rowwise %>%
  group_walk(~({
    # Construct path to narrowPeak file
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


# ==============================================================================
# SECTION 4: DATA COLLECTION - READ COUNTS PER CHROMOSOME
# ==============================================================================
# Extract read counts per chromosome from chromosome count files

read_chr_table <- tibble()

sample_table_skim %>%
  filter(sample_type != 'input') %>%
  filter(method == 'RAP' | method == 'CHART', sample_type != 'input') %>%
  rowwise %>%
  group_walk(~({
    # Construct path to chromosome count file
    read_chr_file <- qq('@{project_directory}/@{.$species}/chr_count/@{.$gsm}_chrCount.txt')
    file_exists <- file.exists(read_chr_file)
    
    if(file_exists && nrow(read_tsv(read_chr_file) != 0)){
      tibble(
        gsm = .x$gsm,
        split = str_trim(read_lines(read_chr_file), 'left')
      ) %>%
        # Parse whitespace-separated count and chromosome name
        separate(split, into = c('read_chr_count', 'chr'), convert = T) %>%
        mutate(
          category = ifelse(str_detect(chr, 'chrX'), 'chrX', 'rest')
        ) %>%
        bind_rows(read_chr_table, .) ->> read_chr_table
    } else {
      message(qq('peak file for @{.x$gsm} doesn\'t exist'))
    }
  }))


# ==============================================================================
# SECTION 5: DATA MERGING AND TARGET CATEGORIZATION
# ==============================================================================
# Combine peak and read chromosome data, add target category annotations

peak_read_chr_table <- full_join(peak_chr_table, read_chr_table) %>%
  left_join(., sample_table_skim %>% select(gse, gsm, probe_target, target_transcript, method)) %>%
  mutate(
    # Categorize targets based on probe target name
    target_category = case_when(
      str_detect(probe_target, 'Xist') ~ 'Xist',
      str_detect(probe_target, 'Tsix') ~ 'Tsix',
      str_detect(probe_target, 'Tsix|Xist', negate = T) ~ 'other',
    )
  )


# ==============================================================================
# SECTION 6: RANKING SAMPLES BY TOTAL PEAK COUNT
# ==============================================================================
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
    # Rank samples by peak count (lowest to highest)
    rank = rank(sum_peak_chr_count, ties.method = 'first')
  ) %>%
  ungroup


# ==============================================================================
# SECTION 7: VISUALIZATION - PEAK COUNT BAR PLOT
# ==============================================================================
# Bar plot showing total peak counts (log10 scale) for RAP and CHART methods

peak_bar_plot <- chr_rank_table %>%
  filter(method %in% c('RAP', 'CHART')) %>%
  tidyplot(x = rank, y = sum_peak_chr_count) %>%
  # Add horizontal reference lines for readability
  add_reference_lines(y = c(10, 10^2, 10^3, 10^4, 10^5), 
                      color = 'gray', alpha = 0.2, linetype = 'solid') %>%
  add_barstack_absolute() %>%
  adjust_y_axis(title = '# peaks (log10)', 
                breaks = c(10, 10^2, 10^3, 10^4, 10^5), 
                labels = scales::comma, 
                transform = 'log10') %>%
  adjust_colors(new_colors = '#595A5A') %>%
  # Create nested facets: method > target_category
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x', 
                   solo_line = T, nest_line = T)) %>%
  adjust_size(width = 165.001, height = 35, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank()
  )

peak_bar_plot


# ==============================================================================
# SECTION 8: VISUALIZATION - PEAK CHROMOSOME DISTRIBUTION
# ==============================================================================
# Stacked bar plot showing proportion of peaks on chrX vs other chromosomes

peak_dist_plot <- peak_read_chr_table %>%
  left_join(chr_rank_table %>% distinct(gsm, rank)) %>%
  filter(method %in% c('RAP', 'CHART')) %>%
  tidyplot(x = rank, y = peak_chr_count, color = category) %>%
  add_barstack_relative() %>%
  adjust_y_axis(title = 'peak chromosome\ndistribution', 
                labels = scales::percent) %>%
  # Color scheme: dark blue for chrX, gold for rest
  adjust_colors(new_colors = c('#023047', '#FDB714')) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 20, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

peak_dist_plot


# ==============================================================================
# SECTION 9: VISUALIZATION - READ CHROMOSOME DISTRIBUTION
# ==============================================================================
# Stacked bar plot showing proportion of reads on chrX vs other chromosomes

read_dist_plot <- peak_read_chr_table %>%
  left_join(chr_rank_table %>% distinct(gsm, rank)) %>%
  filter(method %in% c('RAP', 'CHART')) %>%
  tidyplot(x = rank, y = read_chr_count, color = category) %>%
  add_barstack_relative() %>%
  adjust_y_axis(title = 'read chromosome\ndistribution', 
                labels = scales::percent) %>%
  adjust_colors(new_colors = c('#023047', '#FDB714')) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 20, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

read_dist_plot


# ==============================================================================
# SECTION 10: VISUALIZATION - PEAK COVERAGE PLOT (ALTERNATIVE)
# ==============================================================================
# Alternative visualization using peak size data with sample labels

peak_coverage_plot <- peak_size_table_nested %>%
  left_join(chr_rank_table %>% distinct(gsm, rank, method, target_category)) %>%
  filter(method %in% c('RAP', 'CHART')) %>%
  unnest(peak_sizes) %>%
  tidyplot(x = gsm, y = peak_sizes, color = category) %>%
  add_barstack_relative() %>%
  adjust_y_axis(title = 'read chromosome\ndistribution', 
                labels = scales::percent) %>%
  adjust_colors(new_colors = c('#023047', '#FDB714')) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 20, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_text(angle = 90),
    axis.title.x = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

peak_coverage_plot


# ==============================================================================
# SECTION 11: CREATE ANNOTATION TABLE FOR PANEL LABELS
# ==============================================================================
# Generate annotation table with sample metadata for labeling plots

panel_plot <- chr_rank_table %>%
  distinct(gsm, method, rank, target_category) %>%
  group_by(method, target_category) %>%
  mutate(
    # Create unique rank letters for sorting (converts numeric rank to letter-based ID)
    rank_letters = str_c(
      chartr(old = str_c(as.character(0:9), collapse = ''), 
             new = str_c(LETTERS[1:10], collapse = ''), 
             cur_group_id()), 
      chartr(old = str_c(as.character(0:9), collapse = ''), 
             new = str_c(LETTERS[1:10], collapse = ''), 
             rank)
    )
  ) %>%
  ungroup %>%
  left_join(., sample_table_skim %>% select(-method), by = 'gsm') %>%
  mutate(
    # Create informative label with GSE ID and treatment conditions
    label = qq('@{gse}@{ifelse(is.na(genotype), "", str_c(":", genotype))}@{ifelse(is.na(treatment1), "", str_c("_", treatment1))}@{ifelse(is.na(treatment2), "", str_c("_", treatment2))}', collapse = F),
    rank_letters = str_c(rank_letters, '__', label)
  ) %>%
  distinct(rank_letters, target_category, gse, gsm, method, label)


# ==============================================================================
# SECTION 12: ALTERNATIVE DATA PROCESSING (SUMMARIZED BY CATEGORY)
# ==============================================================================
# Alternative approach: summarize peak and read counts by category

peak_chr_table_2 <- full_join(peak_chr_table, read_chr_table) %>%
  group_by(gsm, category) %>%
  summarise(
    peak_chr_count = sum(peak_chr_count),
    read_chr_count = sum(read_chr_count),
    .groups = 'drop'
  ) %>%
  group_by(gsm) %>%
  mutate(
    total_peaks = sum(peak_chr_count),
    total_reads = sum(read_chr_count)
  ) %>%
  ungroup %>%
  pivot_wider(id_cols = c('gsm', 'total_peaks'), 
              names_from = category, values_from = n) %>%
  left_join(., sample_table_skim %>% select(gsm, probe_target, target_transcript, method)) %>%
  mutate(
    target_category = case_when(
      str_detect(probe_target, 'Xist') ~ 'Xist',
      str_detect(probe_target, 'Tsix') ~ 'Tsix',
      str_detect(probe_target, 'Tsix|Xist', negate = T) ~ 'other',
    )
  ) %>%
  group_by(method, target_category) %>%
  mutate(
    rank = rank(total_peaks, ties.method = 'first')
  ) %>%
  ungroup %>%
  pivot_longer(cols = c(rest, chrX), names_to = 'category', values_to = 'n')


# ==============================================================================
# SECTION 13: ALTERNATIVE BAR PLOT (USING peak_chr_table_2)
# ==============================================================================
# Total peaks bar plot using the summarized data

bar_plot <- peak_chr_table_2 %>%
  distinct(gsm, total_peaks, rank, target_category) %>%
  left_join(., sample_table_skim %>% select(gsm, method)) %>%
  tidyplot(x = rank, y = total_peaks) %>%
  add_reference_lines(y = c(10, 10^2, 10^3, 10^4, 10^5), 
                      color = 'gray', alpha = 0.2, linetype = 'solid') %>%
  add_barstack_absolute() %>%
  adjust_y_axis(title = '# peaks (log10)', 
                breaks = c(10, 10^2, 10^3, 10^4, 10^5), 
                labels = scales::comma, 
                transform = 'log10') %>%
  adjust_colors(new_colors = '#595A5A') %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x', 
                   solo_line = T, nest_line = T)) %>%
  adjust_size(width = 165.001, height = 47.724, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank()
  )

bar_plot


# ==============================================================================
# SECTION 14: CHROMOSOME DISTRIBUTION PLOT (USING peak_chr_table_2)
# ==============================================================================
# Peak chromosome distribution using summarized data

chr_dist_plot <- peak_chr_table_2 %>%
  tidyplot(x = rank, y = n, color = category) %>%
  add_barstack_relative() %>%
  adjust_y_axis(title = 'peak chromosome\ndistribution', 
                labels = scales::percent) %>%
  adjust_colors(new_colors = c('#023047', '#FDB714')) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 47.724, unit = 'mm') &
  theme(
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

chr_dist_plot


# ==============================================================================
# SECTION 15: ANNOTATION TABLE FOR FINAL PLOT
# ==============================================================================
# Create annotation table linking ranks to sample metadata

# Note: 'rankTblcrChrTbl2' appears to be a typo - should likely be 'peak_chr_table_2'
annot_table <- peak_chr_table_2 %>%
  distinct(gsm, rank, target_category) %>%
  left_join(sample_table_skim, by = 'gsm')

# Create label mapping for x-axis
label_map <- annot_table %>%
  mutate(
    label = qq('@{gse}@{ifelse(is.na(genotype), "", str_c(":", genotype))}@{ifelse(is.na(treatment1), "", str_c("_", treatment1))}@{ifelse(is.na(treatment2), "", str_c("_", treatment2))}', collapse = F)
  ) %>%
  distinct(rank, label) %>%
  arrange(rank)


# ==============================================================================
# SECTION 16: ANNOTATION PANEL PLOT (STUDY METADATA)
# ==============================================================================
# Tile plot showing study (GSE) annotations aligned with main plots

panel_plot <- annot_table %>%
  mutate(
    label = qq('@{gse}@{ifelse(is.na(genotype), "", str_c(":", genotype))}@{ifelse(is.na(treatment1), "", str_c("_", treatment1))}@{ifelse(is.na(treatment2), "", str_c("_", treatment2))}', collapse = F)
  ) %>%
  distinct(rank, target_category, gse, gsm, method, label) %>%
  # Hide GSE labels for 'other' category (too many unique values)
  mutate(gse = ifelse(target_category == 'other', NA, gse)) %>%
  tidyplot(x = rank, y = 'gse', fill = gse) %>%
  add(geom_tile(height = 0.9, width = 1)) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 22.726, unit = 'mm') &
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

panel_plot


# ==============================================================================
# SECTION 17: ALTERNATIVE ANNOTATION VISUALIZATIONS
# ==============================================================================
# Different versions of annotation panels (for exploration)

# Version 1: GSE only panel
annot_table %>%
  mutate(
    label = qq('@{gse}@{ifelse(is.na(genotype), "", str_c(":", genotype))}@{ifelse(is.na(treatment1), "", str_c("_", treatment1))}@{ifelse(is.na(treatment2), "", str_c("_", treatment2))}', collapse = F)
  ) %>%
  distinct(rank, target_category, gse, gsm, method, label) %>%
  mutate(gse = ifelse(target_category == 'other', NA, gse)) %>%
  tidyplot(x = rank, y = 'gse', fill = gse) %>%
  add(geom_tile(height = 0.9, width = 1)) %>%
  add(facet_nested(cols = vars(method, target_category), 
                   axes = 'x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 22.726, unit = 'mm') &
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )

# Version 2: GSE and method as separate rows (pivoted)
annot_table %>%
  mutate(
    label = qq('@{gse}@{ifelse(is.na(genotype), "", str_c(":", genotype))}@{ifelse(is.na(treatment1), "", str_c("_", treatment1))}@{ifelse(is.na(treatment2), "", str_c("_", treatment2))}', collapse = F)
  ) %>%
  distinct(rank, target_category, gse, gsm, method, label) %>%
  mutate(gse = ifelse(target_category == 'other', NA, gse)) %>%
  pivot_longer(cols = c(gse, method), names_to = "type", values_to = "value") %>%
  filter(!is.na(value)) %>%
  tidyplot(x = rank, y = type, fill = value) %>%
  add(geom_tile(height = 0.9, width = 1)) %>%
  add(facet_grid(cols = vars(target_category), 
                 axes = 'all_x', scales = 'free_x', space = 'free_x')) %>%
  adjust_size(width = 165.001, height = 22.726, unit = 'mm') &
  theme(
    axis.line.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.title = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    legend.position = 'top',
    legend.justification = 'left',
    legend.direction = 'horizontal'
  )


# ==============================================================================
# SECTION 18: ALTERNATIVE RANKING CALCULATION (STANDALONE)
# ==============================================================================
# Standalone calculation of sample rankings (for reference/debugging)

full_join(peak_chr_table, read_chr_table) %>%
  left_join(., sample_table_skim %>% select(gsm, probe_target, target_transcript, method)) %>%
  mutate(
    target_category = case_when(
      str_detect(probe_target, 'Xist') ~ 'Xist',
      str_detect(probe_target, 'Tsix') ~ 'Tsix',
      str_detect(probe_target, 'Tsix|Xist', negate = T) ~ 'other',
    )
  ) %>%
  group_by(method, target_category, gsm) %>%
  mutate(
    sum_peak_chr_count = sum(peak_chr_count, na.rm = T)
  ) %>%
  ungroup %>%
  distinct(gsm, method, target_category, sum_peak_chr_count) %>%
  group_by(method, target_category) %>%
  mutate(
    rank = rank(sum_peak_chr_count, ties.method = 'first')
  )


# ==============================================================================
# SECTION 19: COMBINE PLOTS INTO FINAL FIGURE
# ==============================================================================
# Stack plots vertically using patchwork

final_plot <- bar_plot / chr_dist_plot / panel_plot +
  plot_layout(heights = c(4, 4, 4))  # Equal heights for all panels

final_plot


# ==============================================================================
# END OF SCRIPT
# ==============================================================================