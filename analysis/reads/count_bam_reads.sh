#!/bin/bash
set -e  # Exit immediately if a command exits with a non-zero status

if [ $# -ne 2 ]; then
    echo "Usage: $0 <root_directory> <sample_name>"
    exit 1
fi

module load SAMtools/1.21-GCC-13.2.0

root_directory="$1"
sample_name="$2"

# Move into the read_kmer directory
cd "${root_directory}"
echo "Current directory: $(pwd)"
echo "Sample: ${sample_name}"

# Define input BAMs
bam_file="alignment/${sample_name}.bam"
bam_file_blFilter="alignment/${sample_name}_blFilter.bam"

# Check input files exist
if [ ! -f "$bam_file" ]; then
    echo "Error: BAM file '$bam_file' not found. Exiting."
    exit 1
fi

if [ ! -f "$bam_file_blFilter" ]; then
    echo "Error: BAM file '$bam_file_blFilter' not found. Exiting."
    exit 1
fi

# Count reads
total_reads=$(samtools view -c "$bam_file")
filtered_reads=$(samtools view -c "$bam_file_blFilter")
removed_reads=$(( total_reads - filtered_reads ))

# Create output directory
mkdir -p blFilterCount

# Write results to TSV
output_file="blFilterCount/${sample_name}_bam_counts.tsv"
echo -e "sample_name\ttotal_reads\tfiltered_reads\tremoved_reads" > "$output_file"
echo -e "${sample_name}\t${total_reads}\t${filtered_reads}\t${removed_reads}" >> "$output_file"

echo "Results written to ${output_file}"
