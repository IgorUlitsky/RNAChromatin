#!/bin/bash
# =============================================================================
# Script: overlap_summary.sh
# Description: Aggregates peak overlap analysis results from individual
#              AnalyzePeakOverlaps output files into a single summary TSV.
#              Each overlap file contains two lines: one for all peaks and
#              one for common-peaks-excluded analysis. This script extracts
#              peak counts, overlap counts, and random overlap values from
#              each file and combines them into a single table.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   ./overlap_summary.sh <input_dir> <output_file>
#
# Arguments:
#   input_dir   - Directory containing AnalyzePeakOverlaps .txt output files
#   output_file - Path for the combined summary TSV output
#
# Input:
#   - {input_dir}/*.txt files from AnalyzePeakOverlaps
#     Each file has 2 lines with columns: peak1_count, peak2_count,
#     overlapping_count, ..., ..., random_overlap_count
#
# Output:
#   - TSV with columns: peak1, peak2, overlapping, overlappingRandom,
#     pairName, peakSet
#   - Two rows per pair: "all peaks" and "common peaks excluded"
#
# Dependencies: None (uses standard awk/bash)
# =============================================================================

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -ne 2 ]; then
    echo "Usage: $0 <input_dir> <output_file>"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

input_dir="$1"
output_file="$2"

# -----------------------------------------------------------------------------
# MAIN PROCESSING
# -----------------------------------------------------------------------------

# Initialize the output file with headers
echo -e "peak_1\tpeak_2\toverlapping\toverlapping_random\tpair_name\tpeak_set" > "$output_file"

# Loop through each .txt file in the directory
for file in "$input_dir"/*.txt; do
    filename=$(basename "$file" .txt)

    # Extract peak counts (cols 1-3) and random overlap (col 6)
    # Line 1 = all peaks analysis, Line 2 = common peaks excluded
    awk -v filename="$filename" '
        BEGIN { OFS = "\t" }
        NR == 1 { print $1, $2, $3, $6, filename, "all peaks" }
        NR == 2 { print $1, $2, $3, $6, filename, "common peaks excluded" }
    ' "$file" >> "$output_file"
done
