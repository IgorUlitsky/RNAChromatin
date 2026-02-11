#!/bin/bash
# =============================================================================
# RNAChromatin Pipeline Configuration - External Paths
# =============================================================================
# This file contains paths to external tools and directories required by the
# RNAChromatin pipeline. Users must update these paths to match their local
# environment before running the pipeline.
#
# Usage: Source this file at the beginning of shell scripts that require these paths
#   source "${CHIRP_CODE_DIR}/config/paths.sh"
#
# For R scripts, use:
#   system("source ${project_directory}code/config/paths.sh && echo $KMER_COUNT_TOOL")
# Or define equivalent R variables based on these values.
# =============================================================================

# -----------------------------------------------------------------------------
# Project Directory
# -----------------------------------------------------------------------------
# Base directory for the RNAChromatin project (should end without trailing slash)
export CHIRP_PROJECT_DIR=""

# -----------------------------------------------------------------------------
# External Tool Paths
# -----------------------------------------------------------------------------
# These tools were developed by Igor Ulitsky and are required for
# k-mer analysis and peak overlap detection.

# K-mer counting tool (scripts.lincs.CountKmers)
# Used for: Counting k-mer occurrences in peak sequences
# Called by: peak_processing_unified.sh, split_kmer_count.sh, paired_peaks_processing.sh
export KMER_COUNT_TOOL="run.csh scripts.lincs.CountKmers count_simple"

# K-mer counting tool with RAP mode flag
# Used for: K-mer counting in RAP (RNA Antisense Purification) experiments
# Called by: peak_processing_unified.sh, split_kmer_count.sh
export KMER_COUNT_TOOL_RAP="run.csh scripts.lincs.CountKmers count_simple -rapMode"

# Peak overlap analysis tool (scripts.lincs.AnalyzePeakOverlaps)
# Used for: Analyzing overlaps between paired peak sets (even/odd replicates)
# Called by: paired_peaks_processing.sh, pipeline_orchestrator.R
export ANALYZE_OVERLAPS_TOOL="run.csh scripts.lincs.AnalyzePeakOverlaps"

# Sequence shuffling tool (scripts.lincs.util.ShuffleSequences)
# Used for: Generating shuffled control sequences for motif analysis
# Called by: data_preparation.R
export SHUFFLE_SEQUENCES_TOOL="run.csh scripts.lincs.util.ShuffleSequences"

# -----------------------------------------------------------------------------
# HPC Configuration
# -----------------------------------------------------------------------------

# LSF queue name for job submission
# Used by: peak_processing.sh, paired_peaks_processing.sh, split_kmer_count.sh,
#          split_longest_kmer.sh, peak_processing_published.sh, peak_processing_unified.sh
export LSF_QUEUE=""

# -----------------------------------------------------------------------------
# Validation
# -----------------------------------------------------------------------------
# Uncomment the following block to validate paths exist when sourcing this file
# validate_paths() {
#     local missing=0
#     for tool in "$KMER_COUNT_TOOL" "$ANALYZE_OVERLAPS_TOOL" "$SHUFFLE_SEQUENCES_TOOL"; do
#         tool_path=$(echo "$tool" | awk '{print $1}')
#         if [[ ! -x "$tool_path" ]]; then
#             echo "WARNING: Tool not found or not executable: $tool_path" >&2
#             missing=1
#         fi
#     done
#     if [[ ! -d "$CHIRP_PROJECT_DIR" ]]; then
#         echo "WARNING: Project directory not found: $CHIRP_PROJECT_DIR" >&2
#         missing=1
#     fi
#     return $missing
# }
# validate_paths
