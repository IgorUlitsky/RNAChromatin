#!/bin/bash
set -e  # Exit immediately if a command exits with a non-zero status

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../../config/paths.sh"

# Check if correct number of arguments are provided
if [ $# -ne 4 ]; then
    echo "Usage: $0 <root_directory> <peak_directory_name> <peak_name> <chr_pattern>"
    exit 1
fi

module load BEDTools/2.30.0-GCC-10.2.0 SAMtools/1.19.2-GCC-13.2.0 picard/2.25.1-Java-11 R/4.3.1-foss-2022b

root_directory="$1"
peak_directory_name="$2"
peak_name="$3"
chr_pattern="$4"
home_directory=$(dirname "$root_directory")  # Parent of species directory

# Changing working directory to root directory
cd "$root_directory/peaks/$peak_directory_name/longest_kmer"
echo "Current directory: $(pwd)"

# Define input file paths
mark_duplicates_bam_file="intersecting_reads/${peak_name}.longest_kmer.MD.bam"
bed_file_intersection_removed="bed/${peak_name}.longest_kmer.intersection_removed.bed"


# Check if input files exist
if [ ! -f "$mark_duplicates_bam_file" ]; then
    echo "Error: BAM file '$mark_duplicates_bam_file' not found. Exiting."
    exit 1
fi

if [ ! -f "$bed_file_intersection_removed" ]; then
    echo "Error: BED file '$bed_file_intersection_removed' not found. Exiting."
    exit 1
fi

# Job 5: intersecting deduplicated reads with longest kmers (5 GB, depends on job 4)
job5="bamBedIntersect_${peak_name}"
bsub -J "$job5" -W "4:00" -R "rusage[mem=30GB] span[hosts=1]" \
     -oo "intersecting_reads/${job5}.out" -eo "intersecting_reads/${job5}.err" \
     "bedtools intersect -bed -wb \
      -abam \"${mark_duplicates_bam_file}\" \
      -b \"${bed_file_intersection_removed}\" > \"intersecting_reads/${peak_name}.longest_kmer.bed\""

# Wait for the final read processing job to finish
echo "Waiting for ${job5} complete..."
bwait -w "done($job5)"

# Create a unique job group for this run
job_group="/kmer_processing_${peak_name}_$(date +%s)"
bgadd -L 100 $job_group
echo "Created job group: $job_group"
# Track whether any jobs have been submitted
job_count=0

# Process the file and split based on the 17th column (probe_target_shuffle_rep)
awk -v out_dir="./intersecting_reads/" -v prefix="$peak_name" 'BEGIN {OFS="\t"} {
    # Extract probe_target_shuffle_rep from column 16
    split($16, parts, "_");
    probe_target_shuffle_rep = parts[1];
    for (i = 2; i <= length(parts)-2; i++) {
        probe_target_shuffle_rep = probe_target_shuffle_rep "_" parts[i];
    }

    # Extract mutations (last part of parts array)
    mutations = parts[length(parts)];

    # Define output file dynamically based on extracted name
    file = out_dir "/" prefix "." probe_target_shuffle_rep  "." mutations "muts.longest_kmer.bed";
    
    # Write first four columns to the respective file
    print $0 > file;
}' "intersecting_reads/${peak_name}.longest_kmer.bed"

for sample_probe_file in $(ls intersecting_reads/$peak_name*.bed | grep -v "intersecting_reads/$peak_name.longest_kmer.bed" | sed "s|intersecting_reads/||; s|.longest_kmer.bed$||"); do
    echo "$sample_probe_file"

    # Check if R job is already running
    rJobName="processing_kmerReadsIntersection_${sample_probe_file}_${chr_pattern}"
    rJobExists=$(bjobs -J "$rJobName" 2>/dev/null | tail -n +2)
    rOutFile="../jobOutput/${rJobName}.out"
    rDoneFile="../jobOutput/${rJobName}.done"

    # ls intersecting_reads/${sample_probe_file}.longest_kmer.bed

    # && ! -f "$rDoneFile" 


    # Submit job only if it's not running and hasn't completed before
    if [[ -z "$rJobExists" ]]; then
        echo "Submitting R job: $rJobName using kmerPositionsIntersectingReads.R"
        bsub -g $job_group -J "$rJobName" -W "48:0" -n 1 -R "rusage[mem=15GB] span[hosts=1]" \
             -oo "$rOutFile" \
             "Rscript ${home_directory}/code/analysis/reads/process_kmer_read_intersection_by_chr.R 'intersecting_reads/${sample_probe_file}.longest_kmer.bed ${chr_pattern}' && touch $rDoneFile"
        job_count=$((job_count + 1))
    else
        echo "Skipping $rJobName: Already running or .done file exists"
    fi
done

# Only run bwait if jobs were actually submitted
if [[ $job_count -gt 0 ]]; then
    echo "Waiting for $job_count jobs in $job_group to finish..."
    bwait -w "numdone($job_group, *)"
else
    echo "No jobs submitted. Skipping bwait."
fi

column_names="k\tmutations\tkmer_start_read_distance\tchr_category\tindividual_sum\tcumulative_sum\tquery_probe_rep"

# Write column names to the output file
echo -e "$column_names" > intersecting_reads/${peak_name}.longest_kmer.${chr_pattern}.summary.tsv

# ls intersecting_reads/${peak_name}.*.longest_kmer.summary.tsv
# Append the content of all summary files (without re-adding the header)
tail -q -n +2 intersecting_reads/${peak_name}.*.longest_kmer.${chr_pattern}.summary.tsv >> intersecting_reads/${peak_name}.longest_kmer.${chr_pattern}.summary.tsv

# removing intermediate files

rm -f "intersecting_reads/${peak_name}.longest_kmer.bed" "intersecting_reads/*${peak_name}*.out" "intersecting_reads/*${peak_name}*.err"
# removing intermediate summary tables
rm -f intersecting_reads/${peak_name}.*.longest_kmer.${chr_pattern}.summary.tsv
# removing intermediate bed files
rm -f intersecting_reads/${peak_name}.*.*.bed
# removing job output files for sample probe combinations to declutter folder (they finished successfully)
rm -f ../jobOutput/processing_kmerReadsIntersection_${peak_name}*.*.*
# creating file indicating job has completed
touch ../jobOutput/lkReadIntersection_${peak_name}_${chr_pattern}.done

echo "finsihed!"