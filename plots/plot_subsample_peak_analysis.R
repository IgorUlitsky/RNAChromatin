# =============================================================================
# Script: plot_subsample_peak_analysis.R
# Description: Analyzes peak retention and count trends across subsampled read
#              fractions (5%, 10%, 25%, 50% of original). For each subsampled
#              GSM, counts peaks in the original and subsampled narrowPeak files,
#              then visualizes how peak counts and retention change with depth.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Input:
#   - Original peaks: {project_directory}/{species}/peaks/current/peaks/{gsm}_peaks.narrowPeak
#   - Subsampled peaks: {project_directory}/{species}/peaks/subsample/peaks/{gsm}.{fraction}_peaks.narrowPeak
#   - Read counts: {project_directory}/{species}/blFilterCount/*.tsv
#
# Output:
#   - Combined figure: {project_directory}/figures/subsample_peak_analysis.pdf
#
# Dependencies: tidyverse, rtracklayer, GetoptLong, patchwork
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(rtracklayer)
library(GetoptLong)
library(patchwork)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_subsample_peak_analysis.R"

# =============================================================================
# CONFIGURATION
# =============================================================================
script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) dirname(rstudioapi::getSourceEditorContext()$path)
)
source(file.path(script_dir, "../config/paths.R"))

project_directory <- CHIRP_PROJECT_DIR

## ---- loading utility functions ---------------------
source(qq('@{project_directory}/code/utils/functions.R'))

# =============================================================================
# INPUT VALIDATION
# =============================================================================
info_message("Starting subsample peak analysis", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

config <- validate_pipeline_config(project_directory, SCRIPT_NAME)
config_table <- config$config_table
sample_table <- config$sample_table

sample_table <- sample_table %>%
  left_join(., config_table, by = 'species')

# Skimmed table for joining metadata onto results
sample_table_skim <- sample_table %>%
  distinct(gsm, gse, probe_target, read_level, species, method)

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

# =============================================================================
# PARAMETERS
# =============================================================================
sampling_fractions <- c(50, 25, 10, 5)

high_peak_studies <- c("GSE94498", "GSE85842", "GSE142169", "GSE53499", "GSE159132")
low_peak_studies  <- c("GSE66819", "GSE156121", "GSE167504", "GSE134287")

exclude_probe_targets <- c("LacZ")

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

#' Count peaks in a narrowPeak file
#' @param peak_file Path to narrowPeak file
#' @return Integer count of peaks, or NA if file missing/unreadable
count_peaks <- function(peak_file) {
  if (!file.exists(peak_file)) return(NA_integer_)
  tryCatch(
    length(import(peak_file, format = "narrowPeak")),
    error = function(e) {
      warning(qq("Error reading @{peak_file}: @{e$message}"))
      NA_integer_
    }
  )
}

#' Format read counts for display (e.g., 1.2M, 500K)
format_reads <- function(x) {
  case_when(
    x >= 1e6 ~ paste0(round(x / 1e6, 1), "M"),
    x >= 1e3 ~ paste0(round(x / 1e3, 0), "K"),
    TRUE ~ as.character(x)
  )
}

# =============================================================================
# DATA COLLECTION
# =============================================================================

# Read counts per sample (after blacklist filtering)
all_reads_table <- bind_rows(
  lapply(config_table$species, function(sp) {
    files <- list.files(path = qq('@{project_directory}/@{sp}/blFilterCount/'), full.names = TRUE)
    if (length(files) == 0) return(NULL)
    read_tsv(files, col_names = TRUE, show_col_types = FALSE) %>% mutate(species = sp)
  })
)

# Collect peak counts across species and fractions
results <- bind_rows(
  lapply(config_table$species, function(sp) {
    species_dir <- qq('@{project_directory}/@{sp}/')
    subsample_peak_dir <- file.path(species_dir, "peaks/subsample/peaks")

    if (!dir.exists(subsample_peak_dir)) {
      warning(qq("Subsample peak directory not found for @{sp}: @{subsample_peak_dir}"))
      return(NULL)
    }

    # Discover GSM IDs with subsample peaks
    peak_files <- list.files(subsample_peak_dir, pattern = "_peaks\\.narrowPeak$")
    gsm_list <- str_extract(peak_files, "GSM\\d+") %>% unique() %>% na.omit() %>% as.character()

    if (length(gsm_list) == 0) return(NULL)
    info_message(qq("Found @{length(gsm_list)} subsampled samples for @{sp}"), SCRIPT_NAME)

    bind_rows(lapply(gsm_list, function(gsm) {
      # Original (100%) peak count
      original_file <- qq("@{species_dir}peaks/current/peaks/@{gsm}_peaks.narrowPeak")
      original_count <- count_peaks(original_file)

      original_row <- tibble(
        gsm = gsm, species = sp, fraction = 100,
        fraction_label = "100%", n_peaks = original_count
      )

      # Subsample fractions
      fraction_rows <- bind_rows(lapply(sampling_fractions, function(frac) {
        subsample_file <- qq("@{species_dir}peaks/subsample/peaks/@{gsm}.@{frac}_peaks.narrowPeak")
        tibble(
          gsm = gsm, species = sp, fraction = frac,
          fraction_label = qq("@{frac}%"), n_peaks = count_peaks(subsample_file)
        )
      }))

      bind_rows(original_row, fraction_rows)
    }))
  })
)

# Order fractions
results <- results %>%
  mutate(fraction_label = factor(fraction_label, levels = c("100%", "50%", "25%", "10%", "5%")))

# Join with sample metadata
results <- results %>%
  inner_join(sample_table_skim %>% filter(gse %in% c(low_peak_studies, high_peak_studies)), by = c("gsm", "species")) %>%
  mutate(
    peak_level = case_when(
      gse %in% high_peak_studies ~ "High",
      gse %in% low_peak_studies  ~ "Low"
    )
  )

# Join with read counts
results <- results %>%
  left_join(
    all_reads_table %>% dplyr::rename(gsm = sample_name) %>% select(gsm, filtered_reads),
    by = "gsm"
  )

# Filter excluded targets
results <- results %>%
  filter(!probe_target %in% exclude_probe_targets)

info_message(qq("Collected @{nrow(results)} data points across @{length(unique(results$gsm))} samples"), SCRIPT_NAME)

# =============================================================================
# PLOT CONFIGURATION
# =============================================================================

# Dynamic color assignment by probe target
unique_targets <- results %>% distinct(species, peak_level, probe_target) %>% arrange(species,peak_level, probe_target) %>% pull(probe_target)
n_targets <- length(unique_targets)
current_palette <- c('#00B8AAFF', '#374649FF', '#FD625EFF', '#F2C811FF', '#5F6B6DFF', '#8AD4EBFF', '#FE9666FF', '#A66999FF')
target_palette <- colorRampPalette(current_palette)(n_targets)
names(target_palette) <- unique_targets
# Shared scale components for both plots
scale_color_targets   <- scale_color_manual(values = target_palette, na.value = "gray50")
scale_linetype_levels <- scale_linetype_manual(values = c("High" = "solid", "Low" = "dashed", "Mid" = "dotted"))
scale_size_reads      <- scale_size_continuous(range = c(0.1, 3), labels = format_reads, name = "Filtered Reads")
scale_x_fractions     <- scale_x_continuous(
  breaks = c(5, 10, 25, 50, 100),
  labels = c("5%", "10%", "25%", "50%", "100%")
)
 

  
# =============================================================================
# PEAK TRENDS PLOT
# =============================================================================

p_trends <- ggplot(results, aes(x = fraction, y = n_peaks, color = probe_target,
                                linetype = peak_level, group = gsm)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = filtered_reads), alpha = 0.8, stroke = 0) +
  scale_x_fractions +
  scale_y_log10(labels = scales::comma) +
  scale_color_targets +
  scale_linetype_levels +
  scale_size_reads +
  facet_grid(cols = vars(species), scales = "free") +
  labs(
    title = "Peak Count vs Subsampling Fraction",
    subtitle = "Log10 scale | Dot size = filtered reads",
    x = "Subsampling Fraction",
    y = "Number of Peaks (log10)",
    color = "Probe Target",
    linetype = "Peak Level"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    aspect.ratio = 0.5
    )

# =============================================================================
# PEAK RETENTION PLOT
# =============================================================================

retention <- results %>%
  group_by(gsm) %>%
  mutate(
    original_peaks = n_peaks[fraction == 100],
    pct_retained = (n_peaks / original_peaks) * 100
  ) %>%
  ungroup()

p_retention <- ggplot(retention, aes(x = fraction, y = pct_retained, color = probe_target,
                                     linetype = peak_level, group = gsm)) +
  geom_line(linewidth = 0.8) +
  geom_point(aes(size = filtered_reads), alpha = 0.8, stroke = 0) +
  geom_hline(yintercept = c(25, 50, 75), linetype = "dotted", alpha = 0.3) +
  scale_x_fractions +
  scale_y_continuous(limits = c(0, NA)) +
  scale_color_targets +
  scale_linetype_levels +
  scale_size_reads +
  facet_grid(cols = vars(species), scales = "free_x") +
  labs(
    title = "Peak Retention vs Subsampling Fraction",
    subtitle = "Percentage of original peak count retained | Dot size = filtered reads",
    x = "Subsampling Fraction",
    y = "% of Original Peaks",
    color = "Probe Target",
    linetype = "Peak Level"
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    aspect.ratio = 0.5
    )

# =============================================================================
# COMBINED FIGURE
# =============================================================================

combined <- p_trends / p_retention +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom"); combined

figures_dir <- qq('@{project_directory}/figures')
dir.create(figures_dir, showWarnings = FALSE, recursive = TRUE)

ggsave(file.path(figures_dir, "subsample_peak_analysis.pdf"), combined, width = 12, height = 12)
info_message(qq("Figure saved to @{figures_dir}/subsample_peak_analysis.pdf"), SCRIPT_NAME)
