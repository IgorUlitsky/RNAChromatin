# =============================================================================
# Script: plot_longest_kmer_heatmap.R
# Description: Generates longest k-mer heatmap visualizations for peak sets.
#              Shows k-mer length distributions as even/odd matrices with contour
#              overlays comparing probe-derived vs shuffled controls.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Dependencies: tidyverse, GetoptLong, patchwork, viridis, geomtextpath
# =============================================================================

## ---- library loading ---------------------
library(tidyverse)
library(GetoptLong)
library(patchwork)
library(viridis)
library(geomtextpath)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "plot_longest_kmer_heatmap.R"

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
info_message("Starting longest k-mer published peak plots", SCRIPT_NAME)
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

# setting plotting theme
theme_set(my_theme)

# setting k_min and k_max values
k_min <- 7
k_max <- 20
input_table <- read_tsv(
  file = c(
    list.files(qq('@{project_directory}/human/plots/kmer/input/'), full.names = T),
    list.files(qq('@{project_directory}/mouse/plots/kmer/input/'),  full.names = T)
  ),
  col_names = T) %>%
  # add_row(sample = 'GSE104479.SLEAR', peak_directory = 'published', sample_type = 'published', species = 'human') %>%
  mutate(
    sample_type = factor(sample_type, levels = c('even', 'odd', 'single','intersect', 'union', 'published')),
    sample_category = case_when( # creating sample category
      str_detect(sample_type, 'even|odd|single') ~ 'raw',
      str_detect(sample_type, 'intersect|union|published') ~ 'processed'
    )
  ) %>%
  rowwise %>%
  mutate(
    peak_file_suffix = ifelse(peak_directory == 'current', '_peaks.narrowPeak', '.bed'),
    peak_file_exists = file.exists(qq('@{project_directory}/@{species}/peaks/@{peak_directory}/peaks/@{sample}@{peak_file_suffix}')),
    peak_count = ifelse(
      peak_file_exists,
      system(qq('wc -l @{project_directory}/@{species}/peaks/@{peak_directory}/peaks/@{sample}@{peak_file_suffix}'), intern = T) %>% str_extract('\\d+') %>% as.integer,
      NA),
    longest_kmer_file = qq('@{project_directory}/@{species}/peaks/@{peak_directory}/longest_kmer/summary/@{sample}.longest_kmer.summary.txt', collapse = F),
    longest_kmer_file_exists = file.exists(longest_kmer_file)
  ) %>%
  ungroup

# Read all longest kmer summary files into single table
lk_all <- read_tsv(file = input_table %>% filter(longest_kmer_file_exists) %>% pull(longest_kmer_file), col_names = T, id = 'sample', show_col_types = F) %>%
  mutate(
    sample = str_extract(basename(sample), '.*?(?=\\.longest)')
  ) %>%
  group_by(sample, mutations, probe_target, shuffle_rep) %>%
  mutate(pct = n/(sum(n, na.rm = T))) %>%
  ungroup


# -----------------------------------------------------------------------------
# HEATMAP COLOR SCALE CUTOFF
# -----------------------------------------------------------------------------
# When mapping data values to color, extreme outliers can compress
# the visual dynamic range of the main data, masking meaningful differences.
# See: https://github.com/cxli233/FriendsDontLetFriends#6-friends-dont-let-friends-make-heatmap-without-checking-outliers
#
# Note on choosing the upper cutoff for heatmap color scaling:
#
# We initially calculated the 95th percentile of cell percentages (q95)
# using both true probe k-mer match matrices (probe sequences) and
# control matrices derived from shuffled probes.
#
# However, we observed that including the shuffled controls skewed the
# estimated cutoff *upward*. This is because shuffled probe sequences tend
# to have shorter, lower-complexity matches when scanned against the peaks.
# As a result, their k-mer matches generally cluster into a small number of
# k-mer combination bins (e.g., short-short, short-none), concentrating
# the counts into fewer matrix cells.
#
# This concentration artificially raises the percentages in those cells
# and inflates the overall 95th percentile cutoff when calculated across
# all matrices. If used for color scaling, such a cutoff would flatten
# genuine enrichment patterns in the true probe data by pushing
# meaningful variation below the saturation threshold.
#
# To avoid this bias, we switched to using only the empirical (non-shuffled)
# probe matrices for estimating the cutoff. These matrices reflect the true
# hybridization complexity of the designed probes and distribute k-mer matches
# more broadly across the combination grid.
#
# Our analysis showed that the 95th percentile values from real data
# were stable across samples (ranging approximately from 0.048 to 0.062)
# and flattened toward ~0.05 as peak counts increased. This stability
# supports the use of a uniform cutoff.
#
# We therefore chose a rounded cutoff of 0.05 for the heatmap color scale.
# Any cell with a percentage above 5% will be shown with saturated color,
# highlighting genuinely strong enrichment while preserving interpretability
# of variation below this threshold.


# Define cutoff values without duplicates
cutoff_values <- sort(unique(c(
  seq(0, 100, by = 10),
  seq(100, 1000, by = 100),
  seq(1000, 50000, by = 1000)
)))

# Compute q95_table
q95_table <- map_dfr(cutoff_values, function(cutoff) {
  
  filtered <- lk_all %>%
    filter(shuffle_rep == 'non-shuffle') %>%
    left_join(
      input_table %>%
        filter(!is.na(peak_count)) %>%
        distinct(sample, peak_count),
      by = "sample"
    ) %>%
    filter(!is.na(pct), peak_count >= cutoff)
  
  tibble(
    co_peak = cutoff,
    q95 = if (nrow(filtered) == 0) NA_real_ else quantile(filtered$pct, 0.95, na.rm = TRUE)
  )
})

# plotting the 95th percentile value for different peak number filtering
ggplot() +
  geom_point(data = q95_table, aes(x = co_peak, y = q95)) +
  geomtextpath::geom_texthline(yintercept = 0.05, label = '5%', colour = 'black') +
  scale_y_continuous(
    labels = scales::percent_format(),
    name = "95th Percentile\nlongest kmer cell percentages"
  ) +
  scale_x_continuous(
    labels = scales::comma,
    breaks = c(0, 1000, 5000, seq(from = 10000, to = 50000, by = 10000)),
    expand = expansion(c(0.01, 0)),
    name = "Minimum # Peaks for calculating 95th quantile"
  ) +
  ggtitle(
    "Stabilization of 95th Percentile with Increasing Sample Size",
    subtitle = "Used to determine robust upper cutoff for color scaling in heatmaps"
  ) +
  theme_classic() +
  theme(aspect.ratio = 0.75) +
  ylim(c(0.04, 0.065))

cutoff_val <- 0.05

# -----------------------------------------------------------------------------
# CONTOUR LINE EXTRACTION
# -----------------------------------------------------------------------------
# Note: We are manually generating and extracting contour lines for each instance
# (i.e. for each sample, non-shuffle/shuffle and repeat separately instead of relying
# on geom_contour() directly.
#
# The reason is that geom_contour() in ggplot2 computes contour levels *globally*
# across all panels in a faceted plot. This means that if one facet has a much
# higher or more variable range of z-values (e.g., due to an outlier or enriched sample),
# the contour levels chosen for the entire plot will be skewed toward that global scale.
#
# As a result, contours in other facets with lower or more uniform z-values
# may become uninformative or even disappear entirely, because their local variation
# gets compressed or lost relative to the global breaks.
#
# To address this, we generate contours separately for each facet, extract the
# computed contour paths using ggplot_build(), and re-plot them with geom_path.
# This ensures that contour levels are scaled *independently* within each facet,
# preserving meaningful local structure and variation and enabling fair comparison
# across conditions.
#
# Specifically, we use 10 contour bins per facet and extract only the *highest*
# contour level—the line corresponding to the top 90% of the local z-value range.
# This final contour line acts as a threshold to highlight the most enriched
# regions within each matrix (those exceeding the 90th percentile locally),
# making it easy to compare patterns of local enrichment between samples
# even when their absolute z-value scales differ substantially.

contour_df <- tibble()
lk_all %>%
  left_join(input_table %>% distinct(sample, sample_type, species, peak_count)) %>%
  # filter(sample_type == 'published') %>%
  # filter(probe_target == 'SLEAR') %>%
  group_by(sample, probe_target, shuffle_rep, mutations) %>%
  mutate(
    pct = 100*n/sum(n, na.rm = T),
    group_id = cur_group_id()
  ) %>%
  group_walk(~({
    # print(unique(.x$group_id)) # diagnostic if it breaks to see the last one that worked and locate the problematic one
    contour_colour <- ifelse(unique(.y$shuffle_rep) == 'non-shuffle', 'red', 'gray65')
    contour_lw <- ifelse(unique(.y$shuffle_rep) == 'non-shuffle', 0.5, 0.1)
    contour_temp_plot <- ggplot(.x %>% mutate(pct = ifelse(is.na(pct), 0, pct))) +
      scale_color_identity(na.translate = FALSE) +
      geom_contour(aes(x = even,
                       y = odd,
                       z = pct,
                       color = after_stat(ifelse(level == min(level), contour_color, NA)),
                       alpha = after_stat(level == min(level))),
                   bins = 10,
                   show.legend = FALSE,
                   linewidth = contour_lw)
    
    
    
    contour_df_temp <- filter(ggplot_build(contour_temp_plot)$data[[1]], colour == contour_colour) %>%
      mutate(
        sample = .y$sample,
        probe_target = .y$probe_target,
        shuffle_rep = .y$shuffle_rep,
        mutations = .y$mutations
      )
    
    contour_df <<- bind_rows(contour_df, contour_df_temp)
    
  }))
# as this takes time and would like to reuse this in case it is changed we saved the contour_df
# write_tsv(contour_df, file = qq('@{project_directory}figures/lk_figure/contour_df.tsv'))
# contour_df <- read_tsv(qq('@{project_directory}figures/lk_figure/contour_df.tsv'))

# -----------------------------------------------------------------------------
# PUBLISHED PEAKS LK HEATMAPS
# -----------------------------------------------------------------------------

lk_published <- lk_all %>%
  left_join(input_table %>% distinct(sample, sample_type, species, peak_count)) %>%
  filter(sample_type == 'published') %>%
  filter(str_detect(sample, probe_target))

bar_plot_upper <- max(lk_published$peak_count, na.rm = T)

theme_set(my_theme)
pdf(file = qq('@{project_directory}/figures/published_lk.pdf'), height = 8.25, width = 11.75)
for(i in c('human', 'mouse')){
  sample_levels <- lk_published %>%
    filter(species == i) %>% 
    filter(str_detect(sample, probe_target)) %>%
    distinct(sample, peak_count) %>%
    arrange(desc(peak_count)) %>%
    pull(sample)
  
  peak_table <- lk_published %>%
    filter(species == i) %>% 
    distinct(sample, peak_count) %>%
    mutate(
      sample = factor(sample, levels = sample_levels),
    )
  
  tile_table <- lk_published %>%
    filter(species == i) %>%
    filter(str_detect(sample, probe_target)) %>%
    mutate(
      sample = factor(sample, levels = sample_levels),
      pct2 = 100*ifelse(pct >= cutoff_val, cutoff_val, pct)
      )
  
  contour_table <- contour_df %>%
    filter(sample %in% sample_levels) %>%
    filter(str_detect(sample, probe_target)) %>%
    left_join(input_table %>% distinct(sample, species), by = "sample") %>%
    filter(species == i) %>%
    mutate(
      sample = factor(sample, levels = sample_levels),
      group2 = qq('@{group}_@{sample}_@{shuffle_rep}', collapse = FALSE),
      # Create drawing priority: 1 for red, 0 otherwise
      draw_priority = ifelse(colour == "red", 1, 0)
    ) %>%
    # Make group2 a factor with red-colored ones last
    arrange(draw_priority) %>%
    mutate(group2 = factor(group2, levels = unique(group2)))
  
  tile_plot <- ggplot() +
    geom_tile(data = tile_table %>% filter(shuffle_rep == 'non-shuffle'),
              mapping = aes(even, odd, fill = pct2)) +
    scale_color_identity(na.translate = FALSE) +
    viridis::scale_fill_viridis(discrete = FALSE, na.value = 'transparent', limits = c(0, 100*cutoff_val)) +
    geom_path(
      data = contour_table,
      aes(x = x, y = y, color = colour, group = group2)
    ) +
    facet_grid(rows = vars(mutations), cols = vars(sample), axes = 'all') +
    scale_x_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max), expand = expansion(c(0, 0)), limits = c(k_min-1.5,k_max+0.5)) +
    scale_y_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max), minor_breaks = seq(k_min-1.5, k_max+0.5, by = 1), expand = expansion(c(0, 0)), limits = c(k_min-1.5,k_max+0.5)) +
    geom_hline(yintercept = k_min-0.5) +
    geom_vline(xintercept = k_min-0.5) +
    theme(
      # Position of facet strip title
      strip.text = element_text(hjust = 0, size = 8, face = "plain"),
      # Position of x and y labels
      axis.title.x = element_text(hjust = 1, size = 12, face = "plain"),
      axis.title.y = element_text(hjust = 1, size = 12, face = "plain", angle = 90),
      # Spacing between facets
      panel.spacing = grid::unit(1, "lines"),
      legend.position = 'bottom',
      # Background gridlines
      panel.grid.minor = element_line(color = "#cccccc", linewidth = 0.15),
      aspect.ratio = 1,
    )
  
  bar_plot <- ggplot(peak_table, aes(x = sample, y = peak_count)) +
    geom_col(fill = "gray40", width = 1) +
    geom_hline(yintercept = 0, color = "black", linewidth = 1) +  # Bottom axis line (if needed)
    coord_flip() +
    facet_wrap(facets = vars(sample), nrow = 1, scales = 'free_y') +
    scale_y_log10(
      labels = scales::label_log(),
      limits = c(1, bar_plot_upper),
      breaks = c(10^1, 10^2, 10^3, 10^4, 10^5),
      expand = c(0, 0)
    ) +
    theme(
      strip.text.y = element_blank(),
      strip.text.x = element_blank(),
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      panel.grid = element_blank(),
      plot.margin = margin(2, 2, 2, 2),
      aspect.ratio = 0.2,
      panel.border = element_blank(),  # Make sure no full box is drawn
      # Spacing between facets
      panel.spacing = grid::unit(1, "lines")
    ) +
    ylab('peak count [log10 scale]')
  
  combined_plot <- bar_plot / tile_plot + plot_layout(heights = c(1, 5))
  print(combined_plot)
}
dev.off()


# -----------------------------------------------------------------------------
# SLEAR CASE STUDY
# -----------------------------------------------------------------------------

cutoff_val <- 0.05

theme_set(my_theme)

lk_slear <- lk_all %>%
  filter(sample %in% c('GSM2801161', 'GSM2801160', 'GSE104479.Jurkat.SLEAR.1.intersect', 'GSE104479.Jurkat.SLEAR.1.union', 'GSE104479.SLEAR')) %>%
  left_join(input_table %>% distinct(sample, sample_type, species, peak_count))

bar_plot_upper <- max(lk_slear$peak_count, na.rm = T)  

sample_levels <- lk_slear %>%
  distinct(sample, peak_count) %>%
  arrange(desc(peak_count)) %>%
  pull(sample)

peak_table <- lk_slear %>%
  distinct(sample, peak_count) %>%
  mutate(
    sample = factor(sample, levels = sample_levels),
  )

tile_table <- lk_slear %>%
  mutate(
    sample = factor(sample, levels = sample_levels),
    pct2 = 100*ifelse(pct >= cutoff_val, cutoff_val, pct)
  )

contour_table <- contour_df %>%
  filter(sample %in% sample_levels) %>%
  left_join(input_table %>% distinct(sample, species), by = "sample") %>%
  mutate(
    sample = factor(sample, levels = sample_levels),
    group2 = qq('@{group}_@{sample}_@{shuffle_rep}', collapse = FALSE),
    # Create drawing priority: 1 for red, 0 otherwise
    draw_priority = ifelse(colour == "red", 1, 0)
  ) %>%
  # Make group2 a factor with red-colored ones last
  arrange(draw_priority) %>%
  mutate(group2 = factor(group2, levels = unique(group2)))

tile_plot <- ggplot() +
  geom_tile(data = tile_table %>% filter(shuffle_rep == 'non-shuffle'),
            mapping = aes(even, odd, fill = pct2)) +
  scale_color_identity(na.translate = FALSE) +
  # viridis::scale_fill_viridis(discrete = FALSE, na.value = 'transparent') +
  viridis::scale_fill_viridis(discrete = FALSE, na.value = 'transparent', limits = c(0, 100*cutoff_val)) +
  geom_path(
    data = contour_table,
    aes(x = x, y = y, color = colour, group = group2)
  ) +
  scale_color_identity() +
  facet_grid(rows = vars(mutations), cols = vars(sample), axes = 'all') +
  scale_x_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max), expand = expansion(c(0, 0)), limits = c(k_min-1.5,k_max+0.5)) +
  scale_y_continuous(breaks = c((k_min-1):k_max), labels = c("-", k_min:k_max), minor_breaks = seq(k_min-1.5, k_max+0.5, by = 1), expand = expansion(c(0, 0)), limits = c(k_min-1.5,k_max+0.5)) +
  geom_hline(yintercept = k_min-0.5) +
  geom_vline(xintercept = k_min-0.5) +
  theme(
    # Position of facet strip title
    strip.text = element_text(hjust = 0, size = 8, face = "plain"),
    # Position of x and y labels
    axis.title.x = element_text(hjust = 1, size = 12, face = "plain"),
    axis.title.y = element_text(hjust = 1, size = 12, face = "plain", angle = 90),
    # Spacing between facets
    panel.spacing = grid::unit(1, "lines"),
    legend.position = 'bottom',
    # Background gridlines
    panel.grid.minor = element_line(color = "#cccccc", linewidth = 0.15),
    aspect.ratio = 1,
  ); tile_plot

bar_plot <- ggplot(peak_table, aes(x = sample, y = peak_count)) +
  geom_col(fill = "gray40", width = 1) +
  geom_hline(yintercept = 0, color = "black", linewidth = 1) +  # Bottom axis line (if needed)
  coord_flip() +
  facet_wrap(facets = vars(sample), nrow = 1, scales = 'free_y') +
  scale_y_log10(
    labels = scales::label_log(),
    limits = c(1, bar_plot_upper),
    breaks = c(10^1, 10^2, 10^3, 10^4, 10^5),
    expand = c(0, 0)
  ) +
  theme(
    strip.text.y = element_blank(),
    strip.text.x = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    plot.margin = margin(2, 2, 2, 2),
    aspect.ratio = 0.2,
    panel.border = element_blank(),  # Make sure no full box is drawn
    # Spacing between facets
    panel.spacing = grid::unit(1, "lines")
  ) +
  ylab('peak count [log10 scale]')

combined_plot <- bar_plot / tile_plot + plot_layout(heights = c(1, 5))
print(combined_plot)
