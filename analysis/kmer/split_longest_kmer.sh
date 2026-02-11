#!/bin/bash
# =============================================================================
# Script: split_longest_kmer.sh
# Description: Processes large k-mer count files to find the longest matching
#              k-mer for each peak. Splits interlaced k-mer count files into
#              chunks for parallel processing, then merges results.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   ./split_longest_kmer.sh <root_directory> <species> <peak_directory_name> \
#                           <peak_name> <queue_name>
#
# Arguments:
#   root_directory        - Project root directory (e.g., ~/chirp)
#   species               - Species name (e.g., human, mouse)
#   peak_directory_name   - Subdirectory under peaks/ (e.g., current, published)
#   peak_name             - Sample name (e.g., GSM4947065)
#   queue_name            - LSF queue name
#
# Output:
#   longest_kmer/bed/{peak_name}.longest_kmer.bed           - BED file of longest k-mer positions
#   longest_kmer/summary/{peak_name}.longest_kmer.summary.txt - Summary statistics
#   longest_kmer/positions/{peak_name}.longest_kmer.positions.RDS - Position data for analysis
#
# Dependencies: R 4.3.1, split_longest_kmer_processing.R, longest_kmer_summary_merge.R,
#               longest_kmer_positions_merge.R
# =============================================================================

# Uncomment for debugging
# set -x

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -ne 5 ]; then
    echo "Usage: $0 <root_directory> <species> <peak_directory_name> <peak_name> <queue_name>"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

root_directory="$1"
species="$2"
peak_directory_name="$3"
peak_name="$4"
queue_name="$5"

# Processing parameters
lines_per_file=28000  # Number of lines per split file (14 k values * 2000 peaks)
k_min=7
k_max=20

# -----------------------------------------------------------------------------
# DIRECTORY SETUP
# -----------------------------------------------------------------------------

cd "$root_directory/$species/peaks/$peak_directory_name"
echo "=============================================="
echo "Split Longest K-mer Processing: ${peak_name}"
echo "=============================================="
echo "Working directory: $(pwd)"

module load R/4.3.1-foss-2022b

# Create output directories
mkdir -p longest_kmer/bed longest_kmer/summary longest_kmer/positions jobOutput

# -----------------------------------------------------------------------------
# CLEANUP PREVIOUS RUN
# -----------------------------------------------------------------------------

# Remove files from previous runs to avoid interference
rm -f longest_kmer/bed/${peak_name}.kcounts.*.interlaced.*.bed
rm -f longest_kmer/${peak_name}.kcounts.*.interlaced*.txt
rm -f longest_kmer/${peak_name}.header.txt
rm -f longest_kmer/positions/${peak_name}.kcounts.*.interlaced.positions.*.RDS
rm -f longest_kmer/summary/${peak_name}.kcounts.*.interlaced.summary.*.txt

# -----------------------------------------------------------------------------
# CREATE JOB GROUP
# -----------------------------------------------------------------------------

job_group="/longest_kmer_${peak_name}_$(date +%s)"
bgadd -L 100 $job_group
echo "Created job group: $job_group"

# -----------------------------------------------------------------------------
# INTERLACE AND SPLIT K-MER FILES
# -----------------------------------------------------------------------------

for muts in 0 1; do
    interlaced_file="longest_kmer/${peak_name}.kcounts.${muts}muts.interlaced.txt"

    # Different logic for file selection based on muts value
    if [ $muts -eq 0 ]; then
        grep_pattern="-v \"1muts\""
    else
        grep_pattern="\"1muts\""
    fi

    # Collect the k-mer count files for this mutation level (space-separated for paste)
    kmer_files=$(eval "ls kmer/${peak_name}.kcounts.* | grep ${grep_pattern} | sort -V" | tr '\n' ' ')
    num_kmer_files=$(echo "$kmer_files" | wc -w)
    echo "Found ${num_kmer_files} kcounts files for muts=${muts}"

    if [ "$num_kmer_files" -ne 14 ]; then
        echo "ERROR: Expected 14 kcounts files (k=7..20) but found ${num_kmer_files}. Aborting."
        exit 1
    fi

    # Extract header from the first file (all files share the same header)
    first_file=$(echo "$kmer_files" | awk '{print $1}')
    head -n 1 "$first_file" > "longest_kmer/${peak_name}.header.txt"

    # Create the interlaced file by interleaving k-mer count files across all k values
    # Skip header lines (one per file = 14 total)
    paste -d '\n' ${kmer_files} | tail -n +$((num_kmer_files + 1)) > "${interlaced_file}"
    
    # Check if the interlaced file is empty
    if [ ! -s "${interlaced_file}" ]; then
        echo "No data found in kcounts files for muts=${muts} (only headers present)."
        echo "Marking as complete and exiting."
        touch "jobOutput/longestKmer_${peak_name}.done"
        exit 0
    fi

    # Split into chunks for parallel processing
    output_prefix="longest_kmer/${peak_name}.kcounts.${muts}muts.interlaced."
    split -d --additional-suffix=.txt -l "$lines_per_file" "$interlaced_file" "${output_prefix}"

    # Submit processing jobs for each split file
    for file in ${output_prefix}*.txt; do
        job_name=$(echo $file | sed -E 's|/|_processing.|; s|\.kcounts||; s|\.txt$||')
        echo "Submitting job: $job_name"
        echo "Submitting job: $file"

        bsub -g $job_group \
            -J "${job_name}" \
            -R "rusage[mem=4GB] span[hosts=1]" \
            -oo "jobOutput/${job_name}.out" \
            -q "${queue_name}" \
            "Rscript ${root_directory}/code/analysis/kmer/split_longest_kmer_processing.R '${root_directory}/${species}/peaks/${peak_directory_name}/${file} ${k_min} ${k_max}'"

        sleep 2
    done
done

# -----------------------------------------------------------------------------
# WAIT FOR PROCESSING JOBS
# -----------------------------------------------------------------------------

echo "Waiting for all split processing jobs to complete..."
bwait -w "numdone($job_group, *)"
echo "All split processing jobs completed!"

# -----------------------------------------------------------------------------
# MERGE BED FILES
# -----------------------------------------------------------------------------

echo "Merging BED files..."
cat $(ls longest_kmer/bed/${peak_name}.kcounts.*.interlaced.*.bed | sort -V) > longest_kmer/bed/${peak_name}.longest_kmer.bed
rm -f longest_kmer/bed/${peak_name}.kcounts.*.interlaced.*.bed
echo "BED files merged: longest_kmer/bed/${peak_name}.longest_kmer.bed"

# -----------------------------------------------------------------------------
# MERGE SUMMARY FILES
# -----------------------------------------------------------------------------

if ls longest_kmer/summary/${peak_name}.kcounts.*.interlaced.summary.*.txt 1> /dev/null 2>&1; then
    echo "Merging summary files..."
    Rscript "${root_directory}/code/analysis/kmer/longest_kmer_summary_merge.R" "${peak_name}"
    rm -f longest_kmer/summary/${peak_name}.kcounts.*.interlaced.summary.*.txt
    echo "Summary files merged and split files removed."
else
    echo "No summary files found (no paired even/odd probes). Skipping."
fi

# -----------------------------------------------------------------------------
# MERGE POSITION FILES
# -----------------------------------------------------------------------------

echo "Submitting position merge job..."
bsub -J "longest_kmer_positions_merge_${peak_name}" \
    -R "rusage[mem=30GB]" \
    -oo "jobOutput/longest_kmer_positions_merge_${peak_name}.out" \
    -q "${queue_name}" \
    "Rscript ${root_directory}/code/analysis/kmer/longest_kmer_positions_merge.R '${peak_name}'"

# -----------------------------------------------------------------------------
# CLEANUP INTERMEDIATE FILES
# -----------------------------------------------------------------------------

# Remove interlaced files (no longer needed)
rm -f longest_kmer/${peak_name}.kcounts.*.interlaced*.txt
# Remove processing job output files (completed successfully)
rm -f jobOutput/longest_kmer_processing.${peak_name}.*muts.interlaced.*.out
# Remove header file
rm -f longest_kmer/${peak_name}.header.txt

# -----------------------------------------------------------------------------
# WAIT FOR POSITION MERGE
# -----------------------------------------------------------------------------

echo "Waiting for position merge to complete..."
bwait -w "done(longest_kmer_positions_merge_${peak_name})"

# Remove split position files after merge
rm -f longest_kmer/positions/${peak_name}.kcounts.*.interlaced.positions.*.RDS
rm -f jobOutput/longest_kmer_positions_merge_${peak_name}.out
echo "Position files merged and split files removed."

# Mark completion
touch jobOutput/longestKmer_${peak_name}.done

echo "=============================================="
echo "Split Longest K-mer Processing Complete: ${peak_name}"
echo "=============================================="
