# =============================================================================
# RNAChromatin Pipeline Configuration - External Paths (R version)
# =============================================================================
# This file contains paths to external tools and directories required by the
# RNAChromatin pipeline. Users must update these paths to match their local
# environment before running the pipeline.
#
# Usage: Source this file at the beginning of R scripts that require these paths
#   source(file.path(project_directory, "code/config/paths.R"))
#
# Note: This file should be kept in sync with config/paths.sh
# =============================================================================

# -----------------------------------------------------------------------------
# Project Directory
# -----------------------------------------------------------------------------
# Base directory for the RNAChromatin project (should end without trailing slash)
# UPDATE THIS PATH to match your environment
CHIRP_PROJECT_DIR <- ""

# -----------------------------------------------------------------------------
# External Tool Paths
# -----------------------------------------------------------------------------
# These tools were developed by Igor Ulitsky and are required for
# k-mer analysis and peak overlap detection.

# K-mer counting tool (scripts.lincs.CountKmers)
# Used for: Counting k-mer occurrences in peak sequences
KMER_COUNT_TOOL <- "run.csh scripts.lincs.CountKmers count_simple"

# K-mer counting tool with RAP mode flag
# Used for: K-mer counting in RAP (RNA Antisense Purification) experiments
KMER_COUNT_TOOL_RAP <- "run.csh scripts.lincs.CountKmers count_simple -rapMode"

# Peak overlap analysis tool (scripts.lincs.AnalyzePeakOverlaps)
# Used for: Analyzing overlaps between paired peak sets (even/odd replicates)
ANALYZE_OVERLAPS_TOOL <- "run.csh scripts.lincs.AnalyzePeakOverlaps"

# Sequence shuffling tool (scripts.lincs.util.ShuffleSequences)
# Used for: Generating shuffled control sequences for motif analysis
SHUFFLE_SEQUENCES_TOOL <- "run.csh scripts.lincs.util.ShuffleSequences"

# -----------------------------------------------------------------------------
# HPC Configuration
# -----------------------------------------------------------------------------

# LSF queue name for job submission
# Used by: pipeline_orchestrator.R, job_submission.sh
LSF_QUEUE <- ""
