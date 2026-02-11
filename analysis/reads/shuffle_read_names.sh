#!/bin/bash
set -e  # Exit immediately if a command exits with a non-zero status

# =============================================================================
# Script: shuffle_read_names.sh
# Description: Extracts read IDs from a FASTQ file and shuffles them
#              deterministically using the SRR ID as a seed. Used for
#              reproducible read subsampling in the downsampling analysis.
#
# Usage: shuffle_read_names.sh <input_fastq.gz> <output_directory>
#
# Arguments:
#   input_fastq.gz   - Input FASTQ file (gzipped)
#   output_directory  - Directory for output shuffled read names file
#
# Output:
#   <output_directory>/<SRR_ID>.shuffled_read_names.txt
#
# Details:
#   The SRR ID is extracted from the input filename and used as the seed
#   for deterministic shuffling via openssl AES-256-CTR. This ensures
#   reproducibility: the same input always produces the same shuffle order.
# =============================================================================

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../../config/paths.sh"

# Check arguments
if [ "$#" -ne 2 ]; then
    echo "Usage: $0 <input_fastq.gz> <output_directory>"
    exit 1
fi

input_file="$1"
output_directory="$2"

# Extract the SRR ID from the filename (e.g., SRR12345 from SRR12345_1.fastq.gz)
full_filename=$(basename "$input_file")
srr_id=$(echo "$full_filename" | grep -oE "SRR[0-9]+")

# Define output file path
output_file="${output_directory}/${srr_id}.shuffled_read_names.txt"

# Ensure output directory exists
mkdir -p "$output_directory"

# Check if input file exists
if [ ! -f "$input_file" ]; then
    echo "Error: Input file not found: $input_file"
    exit 1
fi

echo "Processing $srr_id from $input_file..."
echo "Seed: $srr_id"

# Extract read IDs from FASTQ and shuffle deterministically
# - zcat: decompress gzipped FASTQ
# - awk: extract every 4th line (read ID), strip leading '@'
# - shuf: shuffle using deterministic random source seeded by SRR ID
zcat "$input_file" | \
    awk 'NR%4==1 {print substr($1, 2)}' | \
    shuf --random-source=<(openssl enc -aes-256-ctr -pass pass:"$srr_id" -nosalt < /dev/zero 2>/dev/null) \
    > "$output_file"

count=$(wc -l < "$output_file")
echo "Done. Extracted and shuffled $count read IDs to $output_file"
