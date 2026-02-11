# =============================================================================
# Script: functions.R
# Description: Utility functions shared across the RNAChromatin analysis pipeline
# Author: Micah Goldrich
# Date: 2026-02-10
#
# This script contains helper functions for:
#   - Directory management
#   - LSF job monitoring
#   - Data transformation utilities
#   - Visualization helpers
#   - K-mer analysis visualization and data transformation
#
# Usage: source('functions.R') from other pipeline scripts
# =============================================================================

# -----------------------------------------------------------------------------
# REQUIRED LIBRARIES
# -----------------------------------------------------------------------------
# Note: These should be loaded by the calling script
# library(GetoptLong)  # For qq() string interpolation
# library(stringr)     # For string manipulation
# library(tibble)      # For tibble data structures
# library(tidyr)       # For separate()
# library(magrittr)    # For set_colnames()
# library(rlang)       # For is_empty()
# library(ggplotify)   # For converting grobs to ggplot objects (strip_fill_plot)
# library(scales)      # For formatting plot axes

# -----------------------------------------------------------------------------
# VISUALIZATION HELPERS
# -----------------------------------------------------------------------------

#' Expand color palette to match number of levels
#'
#' Repeats a color palette to ensure there are enough colors for all factor levels.
#' Useful when you have more categories than colors in your base palette.
#'
#' @param palette Character vector of colors (hex codes or color names)
#' @param color_levels Character vector of factor levels that need colors
#' @return Character vector of colors with length matching color_levels
#'
#' @examples
#' # Expand a 3-color palette to 7 levels
#' palette_multiplier(c("#FF0000", "#00FF00", "#0000FF"), letters[1:7])
#' # Returns: "#FF0000" "#00FF00" "#0000FF" "#FF0000" "#00FF00" "#0000FF" "#FF0000"
#'
palette_multiplier <- function(palette, color_levels) {
  rep_times <- ceiling(length(color_levels) / length(palette))
  return(unname(rep(palette, times = rep_times)[1:length(color_levels)]))
}

# -----------------------------------------------------------------------------
# JOB TABLE UTILITIES
# -----------------------------------------------------------------------------

#' Extract a single processing step from a wide job table
#'
#' Converts a wide-format job table (one row per sample, many columns per step)
#' into a narrow table for a single step with standardized column names.
#' Used by pipeline_orchestrator.R to generate per-step job submission tables.
#'
#' @param table Data frame. Wide job table with prefixed column names
#'              (e.g., bowtie_job_name, bowtie_command, bowtie_memory)
#' @param step Character. Step name prefix to extract (e.g., "bowtie", "macs")
#' @param pattern Character. Regex pattern for column matching. Defaults to step name.
#'               Use perl regex for lookaheads (e.g., "macs(?!unfiltered)")
#' @param base_cols Tidy-select expression. Columns to always include
#'                  (e.g., gse:species)
#' @return Data frame with columns: base_cols + job_name, command,
#'         command_header, output_directory, memory, hours, dependency
#'
#' @examples
#' extract_step(job_table, "bowtie", base_cols = gse:species)
#' extract_step(job_table, "macs", pattern = "macs(?!unfiltered)", base_cols = gse:species)
#'
extract_step <- function(table, step, pattern = step, base_cols) {
  table %>%
    select({{ base_cols }}, matches(pattern, perl = TRUE)) %>%
    select(
      {{ base_cols }},
      contains("job_name"),
      contains("command"),
      contains("output_directory"),
      contains("memory"),
      contains("hours"),
      contains("dependency")
    ) %>%
    rename_with(
      ~ stringr::str_remove(.x, paste0(step, "_")),
      contains(step)
    )
}

# -----------------------------------------------------------------------------
# DATA TRANSFORMATION UTILITIES
# -----------------------------------------------------------------------------

#' Run wc -l and convert output to tibble
#'
#' Executes 'wc -l' command on files matching a pattern and returns
#' a structured tibble with line counts and file names.
#'
#' @param directory Character. Path to directory to search
#' @param pattern Character. Glob pattern for files. Default '*' (all files)
#' @param keep_total Logical. Whether to include the 'total' row. Default FALSE
#' @param output_colnames Character vector of length 2. Column names for output.
#'                        Default c('line_count', 'file_name')
#' @return Tibble with line counts and file names
#'
#' @examples
#' # Count lines in all .bed files
#' full_wcl2object("/path/to/peaks/", "*.bed")
#'
#' # Count lines in narrowPeak files, include total
#' full_wcl2object("/path/to/peaks/", "*_peaks.narrowPeak", keep_total = TRUE)
#'
full_wcl2object <- function(directory, pattern = '*', keep_total = FALSE,
                            output_colnames = c('line_count', 'file_name')) {

  # Build and execute wc -l command
  # Optionally filter out the 'total' line that wc produces for multiple files
  wcl_command <- ifelse(
    test = keep_total,
    yes = qq('wc -l @{directory}/@{pattern}'),
    no = qq('wc -l @{directory}/@{pattern} | grep -v total$')
  )

  # Execute command and parse output
  result <- system(wcl_command, intern = TRUE) %>%
    str_split(pattern = '\n') %>%
    unlist() %>%
    str_trim(side = 'left') %>%
    tibble() %>%
    set_colnames('output') %>%
    separate(col = output, into = output_colnames, sep = ' ', convert = TRUE)

  return(result)
}


#' Convert wc -l output string to tibble
#'
#' Parses pre-existing wc -l output (from system() or file) into a tibble.
#' Use this when you already have wc -l output stored.
#'
#' @param wc_l_output Character string or vector containing wc -l output
#' @param output_colnames Character vector of length 2. Column names for output.
#'                        Default c('line_count', 'file_name')
#' @return Tibble with line counts and file names
#'
#' @examples
#' # Parse stored wc -l output
#' output <- system("wc -l *.txt", intern = TRUE)
#' wcl2object(output)
#'
wcl2object <- function(wc_l_output, output_colnames = c('line_count', 'file_name')) {

  result <- wc_l_output %>%
    str_split(pattern = '\n') %>%
    unlist() %>%
    str_trim(side = 'left') %>%
    tibble() %>%
    set_colnames('output') %>%
    separate(col = output, into = output_colnames, sep = ' ', convert = TRUE)

  return(result)
}

# -----------------------------------------------------------------------------
# STRING / SEQUENCE UTILITIES
# -----------------------------------------------------------------------------

#' Apply function over sliding window of string
#'
#' Applies a function to substrings extracted using a sliding window approach.
#' Useful for sequence analysis.
#'
#' @source Adapted from the ecolitk Bioconductor package by Laurent Gautier.
#'   Original package: https://bioconductor.org/packages/ecolitk
#'   License: GPL (>= 2)
#'
#' @param x Character string to process
#' @param SIZE Integer. Window size (number of characters per window)
#' @param SLIDE Integer. Step size (characters to advance between windows)
#' @param FUN Function to apply to each window
#' @param ... Additional arguments passed to FUN
#' @return List containing results of FUN applied to each window
#'
#' @details
#' For a string of length L with window SIZE and SLIDE:
#' - Number of windows = floor((L - SIZE) / SLIDE) + 1
#' - Window i starts at position (i-1) * SLIDE + 1
#'
#' @examples
#' # Count GC content in 10bp windows with 5bp overlap
#' sequence <- "ATGCATGCATGCATGC"
#' wstringapply(sequence, SIZE = 10, SLIDE = 5, FUN = function(x) {
#'   sum(strsplit(x, "")[[1]] %in% c("G", "C")) / nchar(x)
#' })
#'
wstringapply <- function(x, SIZE, SLIDE, FUN, ...) {

  # Calculate number of windows
  n <- (nchar(x) - SIZE) %/% SLIDE

  # Pre-allocate result list
  res <- vector("list", length = n)

  # Apply function to each window
  for (i in seq(0, n - 1, length = n)) {
    # Extract window substring
    # Window starts at position (i * SLIDE + 1) and has length SIZE
    window_string <- substring(x, i * SLIDE + 1, i * SLIDE + SIZE)

    # Apply function and store result
    res[[i + 1]] <- FUN(window_string, ...)
  }

  return(res)
}

# -----------------------------------------------------------------------------
# INPUT VALIDATION AND ERROR HANDLING
# -----------------------------------------------------------------------------

#' Stop execution with formatted error message
#'
#' Wrapper for stop() that provides consistent error formatting across the pipeline.
#' Prints the error message and optionally the calling context before stopping.
#'
#' @param message Character. The error message to display
#' @param context Character. Optional context (e.g., script name, function name)
#' @return Never returns (calls stop())
#'
#' @examples
#' stop_error("Config file not found", context = "pipeline_orchestrator.R")
#'
stop_error <- function(message, context = NULL) {
  if (!is.null(context)) {
    stop(sprintf("[%s] ERROR: %s", context, message), call. = FALSE)
  } else {
    stop(sprintf("ERROR: %s", message), call. = FALSE)
  }
}

#' Print warning message with consistent formatting
#'
#' @param message Character. The warning message to display
#' @param context Character. Optional context (e.g., script name)
#' @return NULL (invisibly)
#'
warn_message <- function(message, context = NULL) {
  if (!is.null(context)) {
    warning(sprintf("[%s] WARNING: %s", context, message), call. = FALSE, immediate. = TRUE)
  } else {
    warning(sprintf("WARNING: %s", message), call. = FALSE, immediate. = TRUE)
  }
  invisible(NULL)
}

#' Print info message with consistent formatting
#'
#' @param message Character. The info message to display
#' @param context Character. Optional context (e.g., script name)
#' @return NULL (invisibly)
#'
info_message <- function(message, context = NULL) {
  if (!is.null(context)) {
    message(sprintf("[%s] INFO: %s", context, message))
  } else {
    message(sprintf("INFO: %s", message))
  }
  invisible(NULL)
}

#' Validate that a file exists
#'
#' Checks if a file exists and stops with an error if not found.
#'
#' @param file_path Character. Path to the file to check
#' @param file_description Character. Human-readable description of the file (for error message)
#' @param context Character. Optional context for error message
#' @param required Logical. If TRUE, stops on missing file. If FALSE, returns FALSE and warns.
#' @return TRUE if file exists, FALSE if not (only when required = FALSE)
#'
#' @examples
#' validate_file_exists("/path/to/config.xlsx", "configuration file")
#' validate_file_exists("/path/to/optional.txt", "optional file", required = FALSE)
#'
validate_file_exists <- function(file_path, file_description = "file", context = NULL, required = TRUE) {
  if (!file.exists(file_path)) {
    msg <- sprintf("%s not found: %s", file_description, file_path)
    if (required) {
      stop_error(msg, context)
    } else {
      warn_message(msg, context)
      return(FALSE)
    }
  }
  return(TRUE)
}

#' Validate that a directory exists
#'
#' Checks if a directory exists and stops with an error if not found.
#'
#' @param dir_path Character. Path to the directory to check
#' @param dir_description Character. Human-readable description (for error message)
#' @param context Character. Optional context for error message
#' @param create Logical. If TRUE, creates the directory instead of failing
#' @return TRUE if directory exists (or was created)
#'
#' @examples
#' validate_dir_exists("/path/to/output/", "output directory")
#' validate_dir_exists("/path/to/new/", "new directory", create = TRUE)
#'
validate_dir_exists <- function(dir_path, dir_description = "directory", context = NULL, create = FALSE) {
  if (!dir.exists(dir_path)) {
    if (create) {
      dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
      info_message(sprintf("Created %s: %s", dir_description, dir_path), context)
    } else {
      stop_error(sprintf("%s not found: %s", dir_description, dir_path), context)
    }
  }
  return(TRUE)
}

#' Validate that required columns exist in a data frame
#'
#' Checks if all required columns are present and stops with an error listing missing columns.
#'
#' @param df Data frame to check
#' @param required_cols Character vector of required column names
#' @param df_description Character. Human-readable description of the data frame
#' @param context Character. Optional context for error message
#' @return TRUE if all columns present
#'
#' @examples
#' validate_required_columns(sample_table, c("gse", "gsm", "species"), "sample table")
#'
validate_required_columns <- function(df, required_cols, df_description = "data frame", context = NULL) {
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop_error(
      sprintf("%s is missing required columns: %s", df_description, paste(missing_cols, collapse = ", ")),
      context
    )
  }
  return(TRUE)
}

#' Validate that a data frame is not empty
#'
#' @param df Data frame to check
#' @param df_description Character. Human-readable description
#' @param context Character. Optional context for error message
#' @return TRUE if data frame has rows
#'
validate_not_empty <- function(df, df_description = "data frame", context = NULL) {
  if (nrow(df) == 0) {
    stop_error(sprintf("%s is empty (0 rows)", df_description), context)
  }
  return(TRUE)
}

#' Validate configuration files for pipeline
#'
#' Checks that all required configuration files exist and contain expected columns.
#' Call this at the start of pipeline scripts to catch errors early.
#'
#' @param project_directory Character. Base project directory path
#' @param context Character. Script name for error messages
#' @return List with validated config_table and sample_table
#'
#' @examples
#' config <- validate_pipeline_config("/home/user/chirp/", "pipeline_orchestrator.R")
#' config_table <- config$config_table
#' sample_table <- config$sample_table
#'
validate_pipeline_config <- function(project_directory, context = "pipeline") {

  # Check project directory exists
  validate_dir_exists(project_directory, "project base directory", context)

  # Check config file
  config_path <- file.path(project_directory, "input", "config.xlsx")
  validate_file_exists(config_path, "Species configuration file (input/config.xlsx)", context)

  # Check sample table
  sample_table_path <- file.path(project_directory, "input", "sample_table.xlsx")
  validate_file_exists(sample_table_path, "Sample metadata file (input/sample_table.xlsx)", context)

  # Load and validate config table
  config_table <- readxl::read_xlsx(path = config_path, sheet = 'species_config')
  required_config_cols <- c("species", "genome_assembly", "genome_fasta", "bowtie_build", "blacklist", "genome_code")
  validate_required_columns(config_table, required_config_cols, "config.xlsx", context)
  validate_not_empty(config_table, "config.xlsx", context)

  # Load and validate sample table
  sample_table <- readxl::read_xlsx(path = sample_table_path, sheet = 'sample_table')
  required_sample_cols <- c("gse", "gsm", "run", "read_level", "sample_type", "probe_target", "species")
  validate_required_columns(sample_table, required_sample_cols, "sample_table.xlsx", context)
  validate_not_empty(sample_table, "sample_table.xlsx", context)

  # Validate species in sample table match config
  unknown_species <- setdiff(unique(sample_table$species), config_table$species)
  if (length(unknown_species) > 0) {
    stop_error(
      sprintf("Sample table contains species not in config: %s", paste(unknown_species, collapse = ", ")),
      context
    )
  }

  info_message(sprintf("Configuration validated: %d species, %d samples",
                       nrow(config_table), nrow(sample_table)), context)

  return(list(config_table = config_table, sample_table = sample_table))
}

#' Validate genome files for a species
#'
#' Checks that genome FASTA, index, and blacklist files exist for a given species.
#'
#' @param config_row Single row from config_table containing paths for one species
#' @param context Character. Script name for error messages
#' @return TRUE if all files exist
#'
validate_genome_files <- function(config_row, context = "pipeline") {

  species <- config_row$species

  # Check genome FASTA
  validate_file_exists(config_row$genome_fasta,
                       sprintf("Genome FASTA for %s", species), context)

  # Check Bowtie2 index (at least .1.bt2 file should exist)
  bowtie_index <- paste0(config_row$bowtie_build, ".1.bt2")
  validate_file_exists(bowtie_index,
                       sprintf("Bowtie2 index for %s", species), context)

  # Check blacklist
  validate_file_exists(config_row$blacklist,
                       sprintf("Blacklist BED for %s", species), context)

  info_message(sprintf("Genome files validated for %s", species), context)
  return(TRUE)
}

# -----------------------------------------------------------------------------
# PLOTTING UTILITIES
# -----------------------------------------------------------------------------

#' Standard ggplot2 theme for RNAChromatin plots
#'
#' Clean white theme with black text and minimal decoration.
#' Use theme_set(my_theme) to apply as default for a script.
my_theme <- theme(
  axis.ticks = element_line(colour = "black", linewidth = 0.25),
  axis.line = element_line(colour = "black", linewidth = 0.25),
  legend.background = element_rect(fill = "white", colour = NA),
  legend.key = element_rect(fill = "white", colour = NA),
  panel.background = element_rect(fill = "white", colour = NA),
  plot.background = element_rect(fill = "white", colour = NA),
  plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "mm"),
  strip.background = element_rect(fill = "white", colour = NA),
  axis.text = element_text(colour = "black", size = 11),
  axis.title = element_text(colour = "black", size = 12),
  text = element_text(family = "", size = 11, colour = "black")
)

#' Resize a ggplot/patchwork plot to specific dimensions
#'
#' Sets the width and height of a plot using patchwork::plot_layout.
#'
#' @param plot A ggplot or patchwork object
#' @param width Numeric. Width in specified units. Use NA to keep default.
#' @param height Numeric. Height in specified units. Use NA to keep default.
#' @param unit Character. Unit for dimensions. Default "cm".
#' @return Modified plot with specified dimensions
#'
#' @examples
#' p <- ggplot(mtcars, aes(mpg, wt)) + geom_point()
#' plot_resize(p, width = 20, height = 15)
#'
plot_resize <- function(plot, width = NA, height = NA, unit = "mm") {
  if (!is.na(width))
    width <- ggplot2::unit(width, unit)
  if (!is.na(height))
    height <- ggplot2::unit(height, unit)
  plot + patchwork::plot_layout(widths = width, heights = height)
}

# -----------------------------------------------------------------------------
# NAME ENCODING/DECODING
# -----------------------------------------------------------------------------

#' Restore encoded sample names to human-readable format
#'
#' Decodes sample names that were encoded to remove special characters
#' (necessary for file paths and shell compatibility). Reverses the encoding
#' applied during sample table creation.
#'
#' @param name Character. Encoded sample name string
#' @return Character. Decoded sample name with original special characters
#'
#' @examples
#' sample_name_restore("treatment_paranOpen_10_percent__paranClose_")
#' # Returns: "treatment (10%) "
#'
sample_name_restore <- function(name) {
  name %>%
    str_replace_all(pattern = '_comma_', replacement = ',') %>%
    str_replace_all(pattern = '_paranClose_', replacement = ')') %>%
    str_replace_all(pattern = '_paranOpen_', replacement = '(') %>%
    str_replace_all(pattern = '_percent_', replacement = '%') %>%
    str_replace_all(pattern = '_backslash_', replacement = '/') %>%
    str_replace_all(pattern = '_plusANDminus_', replacement = '+/-') %>%
    str_replace_all(pattern = '(?<!underline)_(?!underline)', replacement = ' ') %>%
    str_replace_all(pattern = '_underline_', replacement = '_')
}

# -----------------------------------------------------------------------------
# K-MER ANALYSIS: DATA TRANSFORMATION
# -----------------------------------------------------------------------------

#' Create a named vector from tibble columns
#'
#' Extracts two columns from a tibble and creates a named vector where
#' values come from named_object and names come from the names column.
#' This is useful for mapping colors, labels, or other attributes in plots.
#'
#' @param data.table A tibble or data.frame containing the source data
#' @param named_object Column name (unquoted) containing values for the vector
#' @param names Column name (unquoted) containing names for the vector
#' @return A named character vector
#' @examples
#' # Create a color mapping from sample types to colors
#' colorMap <- table_to_set_names(sampleTbl,
#'                           named_object = 'sample_type_color',
#'                           names = 'sample_type')
table_to_set_names <- function(data.table, named_object, names) {
  data.table %>%
    select({{ named_object }}, {{ names }}) %>%  # Explicitly select the relevant columns
    distinct() %>%  # Ensure distinct rows
    mutate(across(everything(), as.character)) %>%  # Convert to character
    { setNames(.[[rlang::as_name(ensym(named_object))]], .[[rlang::as_name(ensym(names))]]) }
}

#' Refine cut() interval labels for display
#'
#' Converts interval notation from cut() (e.g., "[0,10]" or "(20,30]") into
#' human-readable format (e.g., "0-10" or "20-30"). The highest bin gets a
#' "+" suffix to indicate "and above" (e.g., "200+").
#'
#' @param range A factor output from cut() with interval labels
#' @return A factor with reformatted labels
refine_range_factor <- function(range){
  # Extract the upper bound numbers from interval notation
  max_range <- as.numeric(str_extract(levels(range), pattern = '(?<=,)\\d+'))

  # Assign NA values to the highest range bin
  range[which(is.na(range))] <- levels(range)[which(max_range == max(max_range))]

  # Reformat the factor labels
  factor(range,
         levels = levels(range),
         labels = levels(range) %>%
           str_replace_all(pattern = '[\\[\\]\\()]', replacement = '') %>% # Remove brackets
           str_replace(pattern = ',', replacement = '-') %>% # Replace comma with dash
           str_replace(pattern = as.character(max(max_range)), replacement = paste0(as.character(max(max_range)), '+'))) %>% return
}

#' Alternative interval label formatting (preserves original labels)
#'
#' Orders interval labels numerically based on the first number in each label.
#' Unlike refine_range_factor(), this preserves the original label format.
#'
#' @param range A character vector or factor with interval-style labels
#' @return A factor with numerically ordered levels
refine_range_factor_2 <- function(range){
  # Order levels by the numeric value at the start of each label
  levels <- range[order(as.numeric(str_extract(unique(range), '\\d+')))]
  factor(range,
         levels = levels,
         labels = levels) %>% return
}

#' Replace spaces with a specified character
#'
#' Simple utility to replace one or more spaces with a replacement character.
#' Useful for creating file-safe names from sample descriptions.
#'
#' @param x Character string to process
#' @param replacement_character Character to replace spaces with (default '_')
#' @return Character string with spaces replaced
replace_empty <- function(x, replacement_character = '_'){str_replace_all(x, ' +', replacement_character)}

# -----------------------------------------------------------------------------
# K-MER ANALYSIS: STRIP COLORING
# -----------------------------------------------------------------------------

#' Color facet strip backgrounds based on data values
#'
#' Modifies a ggplot object to color the facet strip backgrounds according
#' to a color column in the data. This is useful for visually distinguishing
#' different sample types (even, odd, intersect, union, etc.) in faceted plots.
#'
#' @param plot_object A ggplot object with facets
#' @param strip_position Position of strips to color: 't' (top), 'r' (right),
#'                       'b' (bottom), or 'l' (left)
#' @param color_column Column name (unquoted) containing color values
#' @param alpha_value Transparency for strip colors (0-1, default 0.5)
#' @param select_column Column name (unquoted) used for faceting/ordering
#' @return A ggplot object with colored strip backgrounds
# strip_fill_plot <- function(plot_object, strip_position, color_column, alpha_value = 0.5, select_column) {
#   # Build the gtable object from the plot
#   g <- ggplot_gtable(ggplot_build(plot_object))
# 
#   # Find strips based on position (e.g., top or right)
#   strip <- which(grepl(qq('strip-@{strip_position}'), g$layout$name))
# 
#   # Extract unique colors for each facet, ordered by select_column
#   fills <- ggplot_build(plot_object)$plot$data %>%
#     select({{select_column}}, {{color_column}}) %>%
#     distinct() %>%
#     arrange(!!sym(select_column)) %>%
#     pull({{color_column}})
# 
#   # Loop through the strips and apply colors with transparency
#   k <- 1
#   for (i in strip) {
#     j <- which(grepl('rect', g$grobs[[i]]$grobs[[1]]$childrenOrder))
#     fill_color <- alpha(fills[k], alpha_value)
#     g$grobs[[i]]$grobs[[1]]$children[[j]]$gp$fill <- fill_color
#     k <- k + 1
#   }
# 
#   # Convert gtable back to ggplot object for further manipulation
#   g <- ggplotify::as.ggplot(g)
#   return(g)
# }

strip_fill_plot <- function(plot_object, strip_position, color_column, alpha_value = 0.5, select_column) {
  # 1. Force a non-X11 bitmap type locally to prevent device errors
  # This ensures that even on a cluster, R uses Cairo/Quartz logic for measurements
  old_type <- getOption("bitmapType")
  options(bitmapType = "cairo")
  on.exit(options(bitmapType = old_type)) # Reset after function finishes
  
  # 2. Open a null device to catch any 'invisible' rendering attempts
  # This is a standard trick to avoid X11 errors in headless environments
  pdf(NULL)
  on.exit(dev.off(), add = TRUE)
  
  # Build the gtable object from the plot
  g <- ggplot_gtable(ggplot_build(plot_object))
  
  # Find strips based on position (e.g., top or right)
  strip <- which(grepl(qq('strip-@{strip_position}'), g$layout$name))
  
  # Extract unique colors for each facet, ordered by select_column
  # Use the original plot data directly to avoid redundant builds
  fills <- plot_object$data %>%
    select({{select_column}}, {{color_column}}) %>%
    distinct() %>%
    arrange(!!sym(select_column)) %>%
    pull({{color_column}})
  
  # Loop through the strips and apply colors with transparency
  k <- 1
  for (i in strip) {
    # Check to ensure we don't go out of bounds of the fills vector
    if (k > length(fills)) break
    
    j <- which(grepl('rect', g$grobs[[i]]$grobs[[1]]$childrenOrder))
    fill_color <- alpha(fills[k], alpha_value)
    g$grobs[[i]]$grobs[[1]]$children[[j]]$gp$fill <- fill_color
    k <- k + 1
  }
  
  # Convert gtable back to ggplot object
  g <- ggplotify::as.ggplot(g)
  return(g)
}


#' Color facet strip backgrounds using external tibble for color mapping
#'
#' Alternative to strip_fill_plot() that uses an external tibble to map
#' colors to facet strips. Useful when the color mapping is stored in
#' a separate table from the plot data.
#'
#' @param plot_object A ggplot object with facets
#' @param strip_position Position of strips to color: 't', 'r', 'b', or 'l'
#' @param select_column Column name (string) used for faceting
#' @param color_column Column name (string) containing color values
#' @param input_tibble Tibble containing select_column and color_column mapping
#' @param alpha_value Transparency for strip colors (0-1, default 0.5)
#' @return A ggplot object with colored strip backgrounds
strip_fill_plot_2 <- function(plot_object, strip_position, select_column, color_column, input_tibble, alpha_value = 0.5) {

  # Extract the gtable from the ggplot object
  g <- ggplot_gtable(ggplot_build(plot_object))

  # Extract the facet layout (PANEL and corresponding select_column)
  facet_layout <- ggplot_build(plot_object)$layout$layout

  # Map the facet layout to the input_tibble for colors using left_join
  color_mapping <- left_join(
    facet_layout %>% select(PANEL, {{select_column}}),
    input_tibble %>% select({{select_column}}, {{color_column}}) %>% distinct(),
    by = select_column
  )

  # Find strips based on position (e.g., top or right)
  strip <- which(grepl(qq('strip-@{strip_position}'), g$layout$name))

  # Create a named vector of colors based on the select_column
  fills <- setNames(color_mapping[[color_column]], color_mapping[[select_column]])

  # Initialize a list to hold the strip fills
  strip_fills <- vector("list", length = length(g$grobs))

  # Loop through the strips and assign the corresponding color
  k <- 1
  for (i in seq_along(g$grobs)) {
    # Identify the strips (only the ones matching the strip_position)
    if (grepl(strip_position, g$layout$name[i])) {
      # Find the rect object within the grob
      j <- which(grepl('rect', g$grobs[[i]]$grobs[[1]]$childrenOrder))

      # Get the PANEL value for the current strip
      panel_value <- facet_layout$PANEL[i]

      # Get the corresponding color for this panel
      color <- fills[panel_value]

      # Apply colors to all strips in this position
      k <- 1
      for (i in strip) {
        j <- which(grepl('rect', g$grobs[[i]]$grobs[[1]]$childrenOrder))
        fill_color <- alpha(fills[k], alpha_value)
        g$grobs[[i]]$grobs[[1]]$children[[j]]$gp$fill <- fill_color
        k <- k + 1
      }
    }
  }

  # Convert gtable back to ggplot object
  g <- ggplotify::as.ggplot(g)
  return(g)
}

# -----------------------------------------------------------------------------
# K-MER ANALYSIS: REPRESENTATION PLOTS
# -----------------------------------------------------------------------------

#' Plot k-mer representation percentages (paired samples)
#'
#' Creates bar plots showing the percentage of peaks containing specific k-mers
#' from probe sequences. Compares actual k-mer occurrence against shuffled
#' control sequences (shown as red points with error bars).
#'
#' Two plots are generated:
#' 1. Faceted by query_probe with sample_probe on x-axis
#' 2. Simplified view with query_probe on x-axis
#'
#' @param plot_tbl Tibble containing k-mer representation data with columns:
#'        - sample_probe: Sample-probe identifier
#'        - mean_ratio_non_shuffle: Mean ratio for actual sequences
#'        - mean_ratio_shuffle: Mean ratio for shuffled controls
#'        - min_ratio_shuffle, max_ratio_shuffle: Shuffle range for error bars
#'        - sample_type: Sample type (even, odd, intersect, union, etc.)
#'        - query_probe: Query probe identifier
#'        - sample_type_color: Color for sample type
#'        - label: Display label
#'        - plot_accuracy: Decimal accuracy for percentage display
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @param target_probe Optional: filter to show only this probe target
#' @param matched_probe_only If TRUE and target_probe set, only show matching probes
#' @return Prints two ggplot objects (faceted and simplified versions)
kcount_to_rep_plot <- function(plot_tbl, plot_title, plot_subtitle, target_probe = NULL, matched_probe_only = F) {
  if(matched_probe_only & !is.null(target_probe)){
    plot_tbl <- plot_tbl %>% filter(str_detect(query_probe, target_probe))
    print('plotting only target probes')
  }

  kmer_plot <- ggplot(plot_tbl, aes(x = sample_probe, y = `mean_ratio_non_shuffle`, fill = sample_type)) +
    geom_col(position = 'dodge', width = 1, aes()) +
    geom_errorbar(aes(ymin = min_ratio_shuffle, ymax = max_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), width = 0.25, linewidth = 1) +
    geom_point(aes(y = mean_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), size = 3) +
    facet_grid(cols = vars(query_probe), switch = 'x', scales = 'free_x') +
    scale_y_continuous(labels = scales::percent_format(scale = 100, accuracy = unique(plot_tbl$plot_accuracy)),
                       expand = c(0, 0),
                       name = qq('% peaks with k-mer')) +
    scale_x_discrete(position = 'top', expand = expansion(c(0.25, 0.25)), labels = table_to_set_names(plot_tbl, named_object = 'label', names =  'sample_probe')) +
    scale_fill_manual(values = table_to_set_names(plot_tbl, named_object = 'sample_type_color', names = 'sample_type'),  name = 'peak source') +
    guides(fill = guide_legend(override.aes = list(shape = NA))) +
    ylab('% peaks with Kmer') +
    xlab('probe') +
    theme(
      legend.position = 'bottom',
      axis.line.x.top = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      panel.spacing.x = unit(0, 'line'),
      panel.border = element_blank(),
      strip.background = element_blank(),
      strip.placement = 'inside',
    ) +
    geom_hline(yintercept = 0, linewidth = 0.25) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    )

  print(kmer_plot)

  kmer_plot <- ggplot(plot_tbl, aes(x = query_probe, y = `mean_ratio_non_shuffle`, fill = sample_type)) +
    geom_col(position = 'dodge', width = 0.75) +
    geom_errorbar(aes(ymin = min_ratio_shuffle, ymax = max_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), width = 0.25, linewidth = 1) +
    geom_point(aes(y = mean_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), size = 3) +
    scale_y_continuous(labels = scales::percent_format(scale = 100, accuracy = unique(plot_tbl$plot_accuracy)),
                       expand = c(0, 0),
                       name = '% peaks with k-mer') +
    scale_fill_manual(values = table_to_set_names(plot_tbl, named_object = 'sample_type_color', names = 'sample_type'),  name = 'peak source') +
    guides(fill = guide_legend(override.aes = list(shape = NA))) +
    ylab('% peaks with Kmer') +
    xlab('probe') +
    theme(
      legend.position = 'bottom',
      axis.title.x = element_blank(),
      panel.spacing.x = unit(0, 'line'),
      panel.border = element_blank(),
      strip.background = element_blank(),
      strip.placement = 'outside'
    ) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    )

  print(kmer_plot)
}

#' Plot k-mer representation percentages (single samples)
#'
#' Similar to kcount_to_rep_plot() but designed for single-probe samples.
#' Creates bar plots showing percentage of peaks with k-mers, comparing
#' against shuffled controls.
#'
#' @param plot_tbl Tibble with k-mer representation data (see kcount_to_rep_plot)
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @param target_probe Optional: filter to show only this probe target
#' @param matched_probe_only If TRUE and target_probe set, only show matching probes
#' @return Prints a ggplot bar chart
kcount_to_rep_plot_singles <- function(plot_tbl, plot_title, plot_subtitle, target_probe = NULL, matched_probe_only = F) {
  if(matched_probe_only & !is.null(target_probe)){
    plot_tbl <- plot_tbl %>% filter(str_detect(query_probe, target_probe))
    print('plotting only target probes')
  }

  kmer_plot <- ggplot(plot_tbl, aes(x = sample_probe, y = `mean_ratio_non_shuffle`, fill = sample_type)) +
    geom_col(position = 'dodge', width = 0.5, aes()) +
    geom_errorbar(aes(ymin = min_ratio_shuffle, ymax = max_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), width = 0.25, linewidth = 1) +
    geom_point(aes(y = mean_ratio_shuffle), colour = 'red', position =  position_dodge(0.75), size = 3) +
    facet_grid(cols = vars(query_probe), switch = 'x', scales = 'free_x') +
    scale_y_continuous(labels = scales::percent_format(scale = 100, accuracy = unique(plot_tbl$plot_accuracy)),
                       expand = c(0, 0),
                       name = qq('% peaks with k-mer')) +
    scale_x_discrete(position = 'top', expand = expansion(c(0.25, 0.25)), labels = table_to_set_names(plot_tbl, named_object = 'label', names =  'sample_probe')) +
    scale_fill_manual(values = table_to_set_names(plot_tbl, named_object = 'sample_type_color', names = 'sample_type'),  name = 'peak source') +
    guides(fill = guide_legend(override.aes = list(shape = NA))) +
    ylab('% peaks with Kmer') +
    xlab('probe') +
    theme(
      legend.position = 'bottom',
      axis.line.x.top = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      panel.spacing.x = unit(0, 'line'),
      panel.border = element_blank(),
      strip.background = element_blank(),
      strip.placement = 'inside',
    ) +
    geom_hline(yintercept = 0, linewidth = 0.25) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    )

  print(kmer_plot)
}

# -----------------------------------------------------------------------------
# K-MER ANALYSIS: POSITION DENSITY PLOTS
# -----------------------------------------------------------------------------

#' Plot k-mer position density across all sample types (paired samples)
#'
#' Creates density plots showing the distribution of k-mer positions within peaks.
#' This version includes all sample types and facets by sample_type_2.
#'
#' The function:
#' 1. Filters samples with sufficient k-mer counts
#' 2. Computes density curves for each sample
#' 3. Calculates ribbon bounds from shuffled controls (min/max range)
#' 4. Generates faceted density plot with colored strip backgrounds
#' 5. Generates mean shuffle plot with 95% CI ribbons
#'
#' @param plot_tbl Tibble with k-mer position data
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @param n_filter Minimum k-mer count to include sample (default 25)
#' @return Prints density plots with strip coloring by sample type
pos_table_to_pos_density_plot <- function(plot_tbl = kmer_pos_table, plot_title = kmer_rep_plot_title, plot_subtitle = kmer_rep_plot_subtitle, n_filter = 25) {
  # Filter to samples with sufficient k-mer counts and non-empty Length lists
  plot_tbl <- plot_tbl %>%
    filter(relative_position_counts > n_filter, lapply(Length, length) > 0)
  print('attempting to generate kmer position density plots')
  if(nrow(plot_tbl) == 0){
    return(print(qq('too few kmers passing filter (>= @{n_filter})')))
  }
  shuffle_exists <- sum(plot_tbl$type == 'shuffle') > 0
  print(ifelse(shuffle_exists, 'shuffle samples pass filter', 'shuffle samples do NOT pass filter'))

  shuffle_density_table <<- tibble()

  range <- range(lapply(plot_tbl$relative_position_list, FUN = range, na.rm = T) %>% unlist)

  plot_tbl %>%
    select(-c(Length, positions, center_distance_list)) %>%
    rowwise() %>%
    group_walk(~({
      current_table <- .
      current_relative_position_list <- current_table %>% pull(relative_position_list) %>% unlist
      current_table <- current_table %>% select(-relative_position_list)
      ggplot2:::compute_density(x = current_relative_position_list , from = range[1], to = range[2], w = NULL, bounds = c(0,1)) %>%
        tibble() %>%
        select(x, density) %>%
        mutate(
          sample = current_table$sample
        ) %>%
        left_join(., current_table, by = 'sample') %>%
        bind_rows(shuffle_density_table, .) ->> shuffle_density_table
    }))

  if(shuffle_exists){
    ribbon_table <- plot_tbl %>%
      filter(type == 'shuffle') %>%
      distinct(sample_type, sample_type_2, query_probe, density_color, sample_type_color)

    # generating plot from which ribbon data is extracted
    ribbon_extraction_plot <<- ggplot(shuffle_density_table %>% filter(type == 'shuffle')) +
      geom_line(aes(x = x, y = density, color = query_probe_rep)) +
      facet_grid(cols = vars(sample_type_2), rows = vars(query_probe))

    left_join(
      ggplot_build(ribbon_extraction_plot)$data[[1]],
      ggplot_build(ribbon_extraction_plot)$layout$layout %>% select(PANEL, sample_type_2, query_probe),
      by = 'PANEL'
    ) %>%
      as_tibble() %>%
      select(y, x, sample_type_2, query_probe) %>%
      left_join(ribbon_table, .,by = c('sample_type_2', 'query_probe')) %>%
      group_by(sample_type, sample_type_2, query_probe, x) %>%
      mutate(
        ymean = mean(y),
        ymin = min(y),
        ymax = max(y),
        ci_min = ymean - 1.96 * sd(y) / sqrt(n()),  # Lower 95% CI,
        ci_max = ymean + 1.96 * sd(y) / sqrt(n()),  # Upper 95% CI
      ) %>%
      ungroup %>%
      select(-y) %>%
      distinct() -> ribbon_table
  }

  # creating a table with colors matched with the peak source
  strip_color_table <<- plot_tbl %>% distinct(sample_type_2, sample_type_color)
  plot_table_category <<- left_join(shuffle_density_table, strip_color_table, by = c('sample_type_2', 'sample_type_color'))


  kmer_pos_plot <<- ggplot(plot_table_category %>% mutate(linewidth = ifelse(type == 'shuffle', 0.25, 0.5))) +
    ylim(c(0, NA)) +
    {if(shuffle_exists)geom_ribbon(data = ribbon_table, aes(x = x, ymin = ymin, ymax = ymax, fill = query_probe), alpha = 0.2, show.legend = FALSE)} +
    {if(shuffle_exists)scale_fill_manual(values = table_to_set_names(data.table = ribbon_table, named_object = 'density_color', names = 'query_probe'))} +
    geom_line(aes(x = x, y = density, color = query_probe_rep, linetype = type, linewidth = linewidth),show.legend = F) +
    scale_linewidth_identity() +
    scale_linetype_manual(values=c("solid", "dashed")) +
    facet_grid(cols = vars(sample_type_2)) +
    scale_color_manual(values = table_to_set_names(plot_table_category, named_object = 'density_color', names = 'query_probe_rep'),  name = "probe source") +
    xlab(label = 'kmer position along peak') +
    ylab(label = 'density') +
    theme(
      legend.position = "bottom"
    ) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    )

  # generating the final plot with strips filled according to colors
  kmer_pos_plot <<- strip_fill_plot(plot_object = kmer_pos_plot, strip_position = 't', color_column = 'sample_type_color', select_column = 'sample_type_2')

  print(kmer_pos_plot)

  # generating density plot across sample types showing the mean across shuffles
  kmer_pos_plot <<- ggplot() +
    ylim(c(0, NA)) +
    {if(shuffle_exists)geom_ribbon(data = ribbon_table, aes(x = x, ymin = ci_min, ymax = ci_max, fill = query_probe), alpha = 0.2, show.legend = FALSE)} +
    {if(shuffle_exists)scale_fill_manual(values = table_to_set_names(data.table = ribbon_table, named_object = 'density_color', names = 'query_probe'))} +
    {if(shuffle_exists)geom_line(data = ribbon_table, aes(x, ymean, color = density_color), linetype = 'twodash', show.legend = F)} +
    geom_line(data = plot_table_category %>% filter(type != 'shuffle'), aes(x = x, y = density, color = density_color), show.legend = F) +
    scale_color_manual(values = table_to_set_names(data.table = plot_table_category, named_object = 'density_color', names = 'density_color')) +
    facet_grid(cols = vars(sample_type_2)) +
    xlab(label = 'kmer position along peak') +
    ylab(label = 'density') +
    theme(
      legend.position = "bottom"
    ) +
    labs(
      title = qq('@{plot_title} | mean shuffle and CI'),
      subtitle = plot_subtitle
    )

  # generating the final plot with strips filled according to colors
  kmer_pos_plot <<- strip_fill_plot_2(input_tibble = plot_table_category, plot_object = kmer_pos_plot, strip_position = 't', color_column = 'sample_type_color', select_column = 'sample_type_2')

  print(kmer_pos_plot)
}

#' Plot k-mer position density (limited to matched probe targets)
#'
#' Creates density plots showing the distribution of k-mer positions within peaks,
#' filtering to show only samples where probe_level matches sample_type (i.e.,
#' even probes against even peaks, odd probes against odd peaks).
#'
#' @param plot_tbl Tibble with k-mer position data
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @param n_filter Minimum k-mer count to include sample (default 25)
#' @return Prints density plots
pos_table_to_pos_density_plot_2 <- function(plot_tbl = kmer_pos_table, plot_title = kmer_rep_plot_title, plot_subtitle = kmer_rep_plot_subtitle, n_filter = 25) {
  plot_tbl <- plot_tbl %>%
    filter(probe_level == sample_type, relative_position_counts > n_filter)
  print('attempting to generate kmer position density plots')
  if(nrow(plot_tbl) == 0){
    return(print(qq('too few kmers passing filter (>= @{n_filter})')))
  }
  shuffle_exists <- sum(plot_tbl$type == 'shuffle') > 0
  print(ifelse(shuffle_exists, 'shuffle samples pass filter', 'shuffle samples do NOT pass filter'))

  shuffle_density_table <<- tibble()

  range <- range(lapply(plot_tbl$relative_position_list, FUN = range, na.rm = T) %>% unlist)

  plot_tbl %>%
    select(-c(Length, positions, center_distance_list)) %>%
    rowwise() %>%
    group_walk(~({
      current_table <- .
      current_relative_position_list <- current_table %>% pull(relative_position_list) %>% unlist
      current_table <- current_table %>% select(-relative_position_list)
      ggplot2:::compute_density(x = current_relative_position_list , from = range[1], to = range[2], w = NULL, bounds = c(0,1)) %>%
        tibble() %>%
        select(x, density) %>%
        mutate(
          sample = current_table$sample
        ) %>%
        left_join(., current_table, by = 'sample') %>%
        bind_rows(shuffle_density_table, .) ->> shuffle_density_table
    }))

  if(shuffle_exists){
    ribbon_table <- plot_tbl %>%
      filter(type == 'shuffle') %>%
      distinct(sample_type, sample_type_2, query_probe, density_color, sample_type_color)

    ribbon_extraction_plot <<- ggplot(shuffle_density_table %>% filter(type == 'shuffle')) +
      geom_line(aes(x = x, y = density, color = query_probe_rep)) +
      facet_grid(cols = vars(sample_type_2), rows = vars(query_probe))

    left_join(
      ggplot_build(ribbon_extraction_plot)$data[[1]],
      ggplot_build(ribbon_extraction_plot)$layout$layout %>% select(PANEL, sample_type_2, query_probe),
      by = 'PANEL'
    ) %>%
      as_tibble() %>%
      select(y, x, sample_type_2, query_probe) %>%
      left_join(ribbon_table, .,by = c('sample_type_2', 'query_probe')) %>%
      group_by(sample_type, sample_type_2, query_probe, x) %>%
      mutate(
        ymean = mean(y),
        ymin = min(y),
        ymax = max(y),
        ci_min = ymean - 1.96 * sd(y) / sqrt(n()),
        ci_max = ymean + 1.96 * sd(y) / sqrt(n()),
      ) %>%
      ungroup %>%
      select(-y) %>%
      distinct() -> ribbon_table
  }

  strip_color_table <<- plot_tbl %>% distinct(sample_type_2, sample_type_color)
  plot_table_category <<- left_join(shuffle_density_table, strip_color_table, by = c('sample_type_2', 'sample_type_color'))


  kmer_pos_plot <<- ggplot(plot_table_category %>% mutate(linewidth = ifelse(type == 'shuffle', 0.25, 0.5))) +
    ylim(c(0, NA)) +
    {if(shuffle_exists)geom_ribbon(data = ribbon_table, aes(x = x, ymin = ymin, ymax = ymax, fill = query_probe), alpha = 0.2, show.legend = FALSE)} +
    {if(shuffle_exists)scale_fill_manual(values = table_to_set_names(data.table = ribbon_table, named_object = 'density_color', names = 'query_probe'))} +
    geom_line(aes(x = x, y = density, color = query_probe_rep, linetype = type, linewidth = linewidth),show.legend = F) +
    scale_linewidth_identity() +
    scale_linetype_manual(values=c("solid", "dashed")) +
    scale_color_manual(values = table_to_set_names(plot_table_category, named_object = 'density_color', names = 'query_probe_rep'),  name = "probe source") +
    xlab(label = 'kmer position along peak') +
    ylab(label = 'density') +
    theme(
      legend.position = "bottom"
    ) +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    )

  print(kmer_pos_plot)

  kmer_pos_plot <<- ggplot() +
    ylim(c(0, NA)) +
    {if(shuffle_exists)geom_ribbon(data = ribbon_table, aes(x = x, ymin = ci_min, ymax = ci_max, fill = query_probe), alpha = 0.2, show.legend = FALSE)} +
    {if(shuffle_exists)scale_fill_manual(values = table_to_set_names(data.table = ribbon_table, named_object = 'density_color', names = 'query_probe'))} +
    {if(shuffle_exists)geom_line(data = ribbon_table, aes(x, ymean, color = density_color), linetype = 'twodash', show.legend = F)} +
    geom_line(data = plot_table_category %>% filter(type != 'shuffle'), aes(x = x, y = density, color = density_color), show.legend = F) +
    scale_color_manual(values = table_to_set_names(data.table = plot_table_category, named_object = 'density_color', names = 'density_color')) +
    xlab(label = 'kmer position along peak') +
    ylab(label = 'density') +
    theme(
      legend.position = "bottom"
    ) +
    labs(
      title = qq('@{plot_title} | mean shuffle and CI'),
      subtitle = plot_subtitle
    )

  print(kmer_pos_plot)

}

#' Plot k-mer position density (single samples)
#'
#' Creates density plots showing the distribution of k-mer positions within peaks
#' for single-probe samples (not paired even/odd). Facets by individual sample.
#'
#' @param plot_tbl Tibble with k-mer position data
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @param n_filter Minimum k-mer count to include sample (default 25)
#' @return Prints density plot
pos_table_to_pos_density_plot_singles <- function(plot_tbl = kmer_pos_table, plot_title = kmer_rep_plot_title, plot_subtitle = kmer_rep_plot_subtitle, n_filter = 25) {
  # Clean up any existing global variables from previous runs
  rm(list = c('shuffle_density_table', 'shuffle_exists', 'ribbon_table', 'strip_color_table', 'plot_table_category', 'kmer_pos_plot_table'))
  plot_tbl <- plot_tbl %>%
    filter(relative_position_counts > n_filter)
  print('attempting to generate kmer position density plots')
  if(nrow(plot_tbl) == 0){
    return(print(qq('too few kmers passing filter (>= @{n_filter})')))
  }
  shuffle_exists <- sum(plot_tbl$type == 'shuffle') > 0
  print(ifelse(shuffle_exists, 'shuffle samples pass filter', 'shuffle samples do NOT pass filter'))

  shuffle_density_table <- tibble()

  range <- range(lapply(plot_tbl$relative_position_list, FUN = range, na.rm = T) %>% unlist)

  plot_tbl %>%
    select(-c(Length, positions, center_distance_list)) %>%
    rowwise() %>%
    group_walk(~({
      current_table <- .
      current_relative_position_list <- current_table %>% pull(relative_position_list) %>% unlist
      current_table <- current_table %>% select(-relative_position_list)
      shuffle_density_table <<- ggplot2:::compute_density(x = current_relative_position_list , from = range[1], to = range[2], w = NULL, bounds = c(0,1)) %>%
        tibble() %>%
        select(x, density) %>%
        mutate(
          sample = current_table$sample
        ) %>%
        left_join(., current_table, by = 'sample') %>%
        bind_rows(shuffle_density_table, .)
    }))

  if(shuffle_exists){
    print(unique(plot_tbl$type))
    ribbon_table <- plot_tbl %>%
      dplyr::filter(type == 'shuffle') %>%
      distinct(sample, sample_type, sample_type_2, query_probe, density_color, sample_type_color)
    print(head(shuffle_density_table))
    ribbon_extraction_plot <- ggplot(shuffle_density_table %>% filter(type == 'shuffle')) +
      geom_line(aes(x = x, y = density, color = query_probe_rep)) +
      facet_grid(cols = vars(sample), rows = vars(query_probe))

    ribbon_table <- left_join(
      ggplot_build(ribbon_extraction_plot)$data[[1]],
      ggplot_build(ribbon_extraction_plot)$layout$layout %>% select(PANEL, sample, query_probe),
      by = 'PANEL'
    ) %>%
      as_tibble() %>%
      select(y, x, sample, query_probe) %>%
      left_join(ribbon_table, .,by = c('sample', 'query_probe')) %>%
      group_by(sample, sample_type, sample_type_2, query_probe, x) %>%
      mutate(
        ymean = mean(y),
        ymin = min(y),
        ymax = max(y),
        ci_min = ymean - 1.96 * sd(y) / sqrt(n()),
        ci_max = ymean + 1.96 * sd(y) / sqrt(n()),
      ) %>%
      ungroup %>%
      select(-y) %>%
      distinct()
  }

  strip_color_table <- plot_tbl %>% distinct(sample, sample_type_color)
  plot_table_category <- left_join(shuffle_density_table, strip_color_table, by = c('sample', 'sample_type_color'))

  if(shuffle_exists){
    print(head(ribbon_table))
    print(colnames(plot_table_category))
    print(colnames(ribbon_table))
    print(intersect(colnames(plot_table_category), colnames(ribbon_table)))
    kmer_pos_plot_table <<- full_join(plot_table_category, ribbon_table, by = c('sample', 'query_probe', 'x'), suffix = c('.density', '.ribbon')) %>% mutate(linewidth = ifelse(type == 'shuffle', 0.25, 0.5))
    assign(x = 'temp_table', value = kmer_pos_plot_table, envir = .GlobalEnv)
  } else {
    kmer_pos_plot_table <<- plot_table_category %>% mutate(linewidth = ifelse(type == 'shuffle', 0.25, 0.5))
    assign(x = 'temp_table', value = kmer_pos_plot_table, envir = .GlobalEnv)
  }


  kmer_pos_plot <- ggplot(data = kmer_pos_plot_table) +
    ylim(c(0, NA)) +
    geom_line(aes(x = x, y = density, color = query_probe_rep, linetype = type, linewidth = linewidth),show.legend = F) +
    {if(shuffle_exists)geom_ribbon(aes(x = x, ymin = ymin, ymax = ymax, fill = query_probe), alpha = 0.2, show.legend = FALSE)} +
    {if(shuffle_exists)scale_fill_manual(values = table_to_set_names(data.table = ribbon_table, named_object = 'density_color', names = 'query_probe'))} +
    scale_linewidth_identity() +
    scale_linetype_manual(values=c("solid", "dashed")) +
    facet_grid(cols = vars(sample)) +
    scale_color_manual(values = table_to_set_names(plot_table_category, named_object = 'density_color', names = 'query_probe_rep'),  name = "probe source") +
    xlab(label = 'kmer position along peak') +
    ylab(label = 'density')

  kmer_pos_plot <- strip_fill_plot(plot_object = kmer_pos_plot, strip_position = 't', color_column = ifelse(shuffle_exists, 'sample_type_color.density', 'sample_type_color'), select_column = 'sample')

  rm('ribbon_table')
  print(kmer_pos_plot)
}

# -----------------------------------------------------------------------------
# K-MER ANALYSIS: DISTANCE FROM PEAK CENTER PLOTS
# -----------------------------------------------------------------------------

#' Plot k-mer distance from peak center (paired samples)
#'
#' Creates bar plots showing the distribution of k-mer positions relative to
#' peak centers, binned into 10-bp intervals. Compares matched probe-peak
#' combinations (e.g., even probes vs even peaks).
#'
#' @param plot_tbl Tibble with k-mer position data
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @return Prints faceted bar plot with colored strip backgrounds
kmer_pos_table_to_kmer_range_plot <- function(plot_tbl, plot_title, plot_subtitle) {
  kmer_range_table <<- plot_tbl %>%
    select(sample_type, query_probe, probe_level, type, center_distance_list, sample_type_color) %>%
    filter(sample_type == probe_level) %>%
    mutate(
      range_list = lapply(center_distance_list, function(center_distance_input) {
        cut(center_distance_input, seq(0, 200, 10), include.lowest = TRUE) %>%
          refine_range_factor(.)
      }),
      range_count_list = lapply(range_list, table),
      range_name_list = lapply(range_list, levels)
    ) %>%
    select(-c(range_list, center_distance_list)) %>%
    unnest(c(range_count_list, range_name_list)) %>%
    mutate(range_name_list = range_name_list %>% refine_range_factor_2(.)) %>%
    group_by(sample_type, query_probe, type, probe_level, range_name_list) %>%
    mutate(
      mean_range = mean(range_count_list),
      min_range = ifelse(test = str_detect(type, '^shuffle'), yes = min(range_count_list), no = NA),
      max_range = ifelse(test = str_detect(type, '^shuffle'), yes = max(range_count_list), no = NA),
      sample_type = as.character(sample_type)
    ) %>%
    ungroup %>%
    select(mutations, query_probe, sample_type, type, probe_level, range_name_list, mean_range, min_range, max_range, sample_type_color) %>%
    distinct() %>%
    complete(nesting(query_probe, sample_type, type, probe_level), range_name_list)

  if(nrow(kmer_range_table) > 0){
    kmer_range_plot <- ggplot(kmer_range_table, aes(x = range_name_list, y = `mean_range`, fill = sample_type)) +
      geom_col() +
      facet_grid(rows = vars(type), cols = vars(sample_type), scales = 'free_y') +
      {if(!all(is.na(kmer_range_table$min_range)))geom_errorbar(aes(ymin = min_range, ymax = max_range), colour = 'red', position =  position_dodge(0.75), width = 0.25, linewidth = 0.75)} +
      scale_fill_manual(values = table_to_set_names(kmer_range_table, named_object = 'sample_type_color', names = 'sample_type'),  name = "peak and probe source") +
      theme(axis.text.x = element_text(angle = 90)) +
      theme_classic() +
      theme(
        legend.position = "bottom",
        axis.text.x = element_text(angle=90),
        axis.title.x = element_blank(),
        strip.background.y = element_blank()
      ) +
      labs(
        title = plot_title,
        subtitle = plot_subtitle,
        caption = 'matched peaks and probes'
      ) +
      scale_y_continuous(
        breaks = function(x) unique(floor(pretty(seq(min(x), (max(x) + 1) * 1.1)))),
        labels = scales::number_format(accuracy = 1)
      ) +
      ylab(label = 'kmer count') +
      xlab(label = 'distance from peak center (10-bp bins)')

    kmer_range_plot <- strip_fill_plot(plot_object = kmer_range_plot, strip_position = 't', select_column = 'sample_type', color_column = 'sample_type_color')
    print(kmer_range_plot)
  }
}

#' Plot k-mer distance from peak center (single samples)
#'
#' Similar to kmer_pos_table_to_kmer_range_plot() but designed for single-probe
#' samples. Facets by individual sample instead of sample type.
#'
#' @param plot_tbl Tibble with k-mer position data
#' @param plot_title Main title for the plot
#' @param plot_subtitle Subtitle with additional context
#' @return Prints faceted bar plot with colored strip backgrounds
kmer_pos_table_to_kmer_range_plot_singles <- function(plot_tbl = kmer_pos_table_full, plot_title = kmer_range_plot_title, plot_subtitle = kmer_range_plot_subtitle) {
  kmer_range_table <- plot_tbl %>%
    select(sample, sample_type, query_probe, probe_level, type, center_distance_list, sample_type_color) %>%
    filter(sample_type == probe_level) %>%
    mutate(
      range_list = lapply(center_distance_list, function(center_distance_input) {
        cut(center_distance_input, seq(0, 200, 10), include.lowest = TRUE) %>%
          refine_range_factor(.)
      }),
      range_count_list = lapply(range_list, table),
      range_name_list = lapply(range_list, levels)
    ) %>%
    select(-c(range_list, center_distance_list)) %>%
    unnest(c(range_count_list, range_name_list)) %>%
    mutate(range_name_list = range_name_list %>% refine_range_factor_2(.)) %>%
    group_by(sample, sample_type, query_probe, type, probe_level, range_name_list) %>%
    mutate(
      mean_range = mean(range_count_list),
      min_range = ifelse(test = str_detect(type, '^shuffle'), yes = min(range_count_list), no = NA),
      max_range = ifelse(test = str_detect(type, '^shuffle'), yes = max(range_count_list), no = NA),
      sample_type = as.character(sample_type)
    ) %>%
    ungroup %>%
    select(mutations, sample, query_probe, sample_type, type, probe_level, range_name_list, mean_range, min_range, max_range, sample_type_color) %>%
    distinct() %>%
    complete(nesting(sample, query_probe, sample_type, type, probe_level), range_name_list)


  if(nrow(kmer_range_table) > 0){
    kmer_range_plot <- ggplot(kmer_range_table, aes(x = range_name_list, y = `mean_range`, fill = sample_type)) +
      geom_col() +
      facet_grid(rows = vars(type), cols = vars(sample), scales = 'free_y') +
      {if(!all(is.na(kmer_range_table$min_range)))geom_errorbar(aes(ymin = min_range, ymax = max_range), colour = 'red', position =  position_dodge(0.75), width = 0.25, linewidth = 0.75)} +
      scale_fill_manual(values = table_to_set_names(kmer_range_table, named_object = 'sample_type_color', names = 'sample_type'),  name = "peak and probe source") +
      theme(axis.text.x = element_text(angle = 90)) +
      theme_classic() +
      theme(
        legend.position = "bottom",
        axis.text.x = element_text(angle=90),
        axis.title.x = element_blank(),
        strip.background.y = element_blank()
      ) +
      labs(
        title = plot_title,
        subtitle = plot_subtitle,
        caption = 'matched peaks and probes'
      ) +
      scale_y_continuous(
        breaks = function(x) unique(floor(pretty(seq(min(x), (max(x) + 1) * 1.1)))),
        labels = scales::number_format(accuracy = 1)
      ) +
      ylab(label = 'kmer count') +
      xlab(label = 'distance from peak center (10-bp bins)')

    kmer_range_plot <- strip_fill_plot(plot_object = kmer_range_plot, strip_position = 't', select_column = 'sample', color_column = 'sample_type_color')
    print(kmer_range_plot)
  }
}

# -----------------------------------------------------------------------------
# END OF FUNCTIONS.R
# -----------------------------------------------------------------------------
