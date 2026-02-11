# =============================================================================
# Script: plot_read_peak_correlation.R
# Description: Visualizes the correlation between sequencing depth (filtered
#              reads) and peak discovery (total peaks) across samples, faceted
#              by species. Points are colored by method (ChIRP/CHART/RAP) with
#              Xist targets highlighted. Includes per-method Pearson correlation
#              labels and reference lines for read depth and peak count quantiles.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Read counts: {project_directory}/{species}/blFilterCount/*.tsv
#   - Peak counts: {project_directory}/{species}/peaks/common/peak_count_tbl.txt
#
# Output:
#   - Read depth vs peak count scatter plot
#
# Dependencies: tidyverse, GetoptLong, ggrepel
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(GetoptLong)
library(ggrepel)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_read_peak_correlation.R"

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
info_message("Starting read-peak correlation plots", SCRIPT_NAME)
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

# -----------------------------------------------------------------------------
# DATA LOADING
# -----------------------------------------------------------------------------

# Read counts per sample (after blacklist filtering)
all_reads_table <- bind_rows(
  read_tsv(list.files(path = qq('@{project_directory}/mouse/blFilterCount/'), full.names = T), col_names = T) %>%
    mutate(species = 'mouse'),
  read_tsv(list.files(path = qq('@{project_directory}/human/blFilterCount/'), full.names = T), col_names = T) %>%
    mutate(species = 'human')
)

# Peak counts per sample
all_peaks_table <- bind_rows(
  read_tsv(qq('@{project_directory}/mouse/peaks/common/peak_count_table.txt')) %>% # need to update name from peak_count_tbl to peak_count_table
    mutate(species = 'mouse'),
  read_tsv(qq('@{project_directory}/human/peaks/common/peak_count_table.txt')) %>%
    mutate(species = 'human')
)

# Merge reads and peaks with sample metadata
peaks_read_total_table <- left_join(all_peaks_table, all_reads_table %>% dplyr::rename(gsm = sample_name)) %>%
  left_join(., sample_table_skim)

# -----------------------------------------------------------------------------
# PLOT CONFIGURATION
# -----------------------------------------------------------------------------

# Targets included in the subsampling analysis (labeled on plot)
subsample_targets <- c("LncMyoD", "LncHSC-2", "Charme", "LED", "DRAIR", "SNHG1", "NFKBMARL-1", "Malat1")

colors <- list(
  points_default = "#636363",
  points_highlight = "#c0392b",
  shading = "#27ae60",
  quantile_lines = "#2980b9",
  median_line = "#16a085",
  text = "#2c3e50"
)

# Helper to safely calculate Pearson correlation
calc_safe_cor <- function(reads, peaks, label_tag) {
  if (length(na.omit(reads)) < 3 || sd(reads, na.rm = T) == 0 || sd(peaks, na.rm = T) == 0) {
    return(NULL)
  }
  val <- cor(reads, peaks, use = "complete.obs")
  paste0("italic(R)[", label_tag, "] == ", round(val, 2))
}

# -----------------------------------------------------------------------------
# PLOT DATA PREPARATION
# -----------------------------------------------------------------------------

plot_data <- peaks_read_total_table %>%
  group_by(species, method) %>%
  mutate(
    med_reads = median(filtered_reads, na.rm = TRUE),
    mad_reads = mad(filtered_reads, na.rm = TRUE),
    read_min  = med_reads - mad_reads,
    read_max  = med_reads + mad_reads,
    q25_peaks = quantile(total_peaks, 0.25, na.rm = TRUE),
    q75_peaks = quantile(total_peaks, 0.75, na.rm = TRUE),
    subsampled = probe_target %in% subsample_targets & !(gse %in% c('GSE125766', 'GSE154328')),
    # subsampled_high = probe_target %in% subsample_targets_high,
    # is_xist    = (probe_target == "Xist")
  ) %>%
  ungroup()

# Correlation labels per species (all methods + individual + Xist)
cor_labels_long <- plot_data %>%
  group_by(species) %>%
  group_modify(~ {
    df_sp <- .x
    lines <- c(
      calc_safe_cor(df_sp$filtered_reads, df_sp$total_peaks, "all"),
      calc_safe_cor(df_sp$filtered_reads[df_sp$method == "ChIRP"], df_sp$total_peaks[df_sp$method == "ChIRP"], "ChIRP"),
      calc_safe_cor(df_sp$filtered_reads[df_sp$method == "CHART"], df_sp$total_peaks[df_sp$method == "CHART"], "CHART"),
      calc_safe_cor(df_sp$filtered_reads[df_sp$method == "CHART" & df_sp$probe_target != "Xist"],
                    df_sp$total_peaks[df_sp$method == "CHART" & df_sp$probe_target != "Xist"], "CHART-no~Xist"),
      calc_safe_cor(df_sp$filtered_reads[df_sp$method == "RAP"],   df_sp$total_peaks[df_sp$method == "RAP"], "RAP"),
      calc_safe_cor(df_sp$filtered_reads[df_sp$probe_target == "Xist"], df_sp$total_peaks[df_sp$probe_target == "Xist"], "Xist")
    )
    if (length(lines) == 0) return(tibble())
    tibble(cor_text = lines, line_idx = seq_along(lines))
  }) %>%
  ungroup()

# Reference data for lines (based on ChIRP for consistency)
ref_data <- plot_data %>%
  filter(method == 'ChIRP') %>%
  group_by(species) %>%
  summarise(across(c(med_reads, read_min, read_max, q25_peaks, q75_peaks), dplyr::first), .groups = "drop") %>%
  mutate(
    xmin = 0,
    xmax = read_max * 1.2,
    ymin = 0,
    ymax = q25_peaks * 1.5
  )

# -----------------------------------------------------------------------------
# DEPTH VS PEAK DISCOVERY PLOT
# -----------------------------------------------------------------------------

reads_peaks_correlation_plot <- ggplot(plot_data, aes(x = filtered_reads, y = total_peaks)) +
  # Shaded region: median +/- MAD of filtered reads
  geom_rect(data = ref_data, aes(xmin = read_min, xmax = read_max, ymin = -Inf, ymax = Inf),
            fill = colors$shading, alpha = 0.08, inherit.aes = FALSE) +
  # 25th and 75th percentile peak count reference lines
  geomtextpath::geom_texthline(data = ref_data, aes(yintercept = q75_peaks), linetype = "dashed", color = colors$quantile_lines, alpha = 0.5, label = "75th percentile", hjust = 0.75) +
  geomtextpath::geom_texthline(data = ref_data, aes(yintercept = q25_peaks), linetype = "dashed", color = colors$quantile_lines, alpha = 0.5, label = "25th percentile", hjust = 0.75, vjust = 0.9) +
  # Median read count reference line
  geom_vline(data = ref_data, aes(xintercept = med_reads), linetype = "dotted", color = colors$median_line) +
  # Points colored by method, Xist targets outlined in black
  geom_point(aes(fill = method, color = subsampled, stroke = subsampled), shape = 21, alpha = 0.8, size = 3) +
  scale_fill_brewer(palette = "Set1") +
  scale_color_manual(values = c("FALSE" = NA, "TRUE" = "black"), name = "downsampled samples") +
  scale_discrete_manual(
    aesthetics = "stroke",
    values = c("FALSE" = 0, "TRUE" = 1)
  ) +
  guides(stroke = "none") +
  # Correlation labels
  geom_text(data = cor_labels_long, aes(label = cor_text, x = Inf, y = Inf, vjust = 1.2 + (line_idx * 1.4)),
            hjust = 1.1, size = 4.0, color = "grey20", parse = TRUE) +
  facet_grid(cols = vars(species), scales = "free") +
  scale_x_continuous(labels = scales::label_number(scale_cut = scales::cut_short_scale())) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(
    title = "Depth vs. Peak Discovery",
    subtitle = "Dashed lines: 25th and 75th percentile of peaks",
    x = "Filtered Reads",
    y = "Total Peaks",
    fill = "Method"
  ) +

  theme_minimal() +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = NA),
    panel.border = element_rect(color = "grey80", fill = NA),
    plot.title = element_text(face = "bold", size = 14),
    aspect.ratio = 1
  )

reads_peaks_correlation_plot

figures_dir <- qq('@{project_directory}/figures')
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(figures_dir, "reads_peaks_correlation_plot.pdf"), reads_peaks_correlation_plot, width = 12, height = 12)
info_message(qq("Figure saved to @{figures_dir}/reads_peaks_correlation_plot.pdf"), SCRIPT_NAME)
