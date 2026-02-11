#!/bin/bash
set -e  # Exit immediately if a command exits with a non-zero status
# Check if correct number of arguments are provided
if [ $# -ne 5 ]; then
    echo "Usage: $0 <root_directory> <peak_directory_name> <peak_name> <gse> <genome_assembly>"
    exit 1
fi

start_time=$(date +%s)

# module load BEDTools/2.30.0-GCC-10.2.0 SAMtools/1.19.2-GCC-13.2.0 picard/2.25.1-Java-11 R/4.3.1-foss-2022b

# example: ./extract_kmer_flanking_reads.sh ${CHIRP_PROJECT_DIR}human current GSM2801161 GSE104479 hg19

root_directory="$1"
peak_directory_name="$2"
peak_name="$3"
gse="$4"
genome_assembly="$5"

# Changing working directory to root directory
cd "$root_directory/peaks/$peak_directory_name/longest_kmer"
echo "Current directory: $(pwd)"

# Define input file paths
bam_file="${root_directory}/alignment/${peak_name}_blFilter.bam"
bed_file="bed/${peak_name}.longest_kmer.bed"
bed_file_intersection_removed="bed/${peak_name}.longest_kmer.intersection_removed.bed"

# Check if input files exist
if [ ! -f "$bam_file" ]; then
    echo "Error: BAM file '$bam_file' not found. Exiting."
    exit 1
fi

if [ ! -f "$bed_file" ]; then
    echo "Error: BED file '$bed_file_intersection_removed' not found. Exiting."
    exit 1
fi

echo "Splitting bed files according to their mutations, probe target and shuffle repeat..."


for muts in 0 1; do
    # Step 1: Create the interlaced file
    output_file="flanking_nonintersecting_reads/bed/${peak_name}.longest_kmer.intersection_removed.${muts}.bed"
    grep -P "${muts}$" "${bed_file_intersection_removed}" > "${output_file}"

    # Step 2: Add 'probe_target_shuffle_rep' column
    awk -v OFS="\t" '
        {
            split($4, parts, "_");
            probe_target_shuffle_rep = parts[1];
            for (i = 2; i <= length(parts)-2; i++) {
                probe_target_shuffle_rep = probe_target_shuffle_rep "_" parts[i];
            }
            print $0, probe_target_shuffle_rep;
        }
    ' "${output_file}" > "${output_file}.withkey"

    # Step 3: Split the file into separate files based on the new key (probe target, shuffle and rep)
    awk -v out_dir="flanking_nonintersecting_reads/bed" -v prefix="${peak_name}" -v mutations=".${muts}muts" -v OFS="\t" '
        {
            file = out_dir "/" prefix "." $NF mutations ".bed";
            NF--;  # remove the last column (the key) from the output
            print > file;
        }
    ' "${output_file}.withkey"

    rm -f "${output_file}" "${output_file}.withkey"
done

# Create a unique job group for this run
job_group="/flanking_lk_reads_${peak_name}_$(date +%s)"
bgadd -L 100 $job_group
echo "Created job group: $job_group"
# Track whether any jobs have been submitted
job_count=0

for sample_probe_file in $(ls flanking_nonintersecting_reads/bed/${peak_name}*muts.bed | sort -V | sed 's|.*/||; s|\.[01]muts\.bed$||' | uniq); do
    for muts in 0 1; do
        echo "$sample_probe_file"

        # Check if R job is already running
        rJobName="flank_lk_reads_${sample_probe_file}.${muts}muts"
        rJobExists=$(bjobs -J "$rJobName" 2>/dev/null | tail -n +2)
        rOutFile="../jobOutput/${rJobName}.out"
        rDoneFile="../jobOutput/${rJobName}.done"


        # Submit job only if it's not running and hasn't completed before
        if [[ -z "$rJobExists" ]]; then
            echo "Submitting R job: $rJobName"
            bsub -g $job_group -J "$rJobName" -W "48:0" -n 1 -R "rusage[mem=35GB] span[hosts=1]" \
                 -oo "$rOutFile" \
                 "${root_directory}/../code/analysis/reads/process_flanking_lk_reads.sh ${root_directory} ${genome_assembly} ${sample_probe_file} ${muts} ${peak_name} ${gse} && touch $rDoneFile"
            job_count=$((job_count + 1))
        else
            echo "Skipping $rJobName: Already running or .done file exists"
        fi
    done    
done

# Only run bwait if jobs were actually submitted
if [[ $job_count -gt 0 ]]; then
    echo "Waiting for $job_count jobs in $job_group to finish..."
    bwait -w "numdone($job_group, *)"
else
    echo "No jobs submitted. Skipping bwait."
fi

echo "All jobs in group $job_group are done. Starting summary step..."


column_names="k\tkmer_distance\tcount\tquery_probe_rep\tmutationst\tflank_end"
echo -e "$column_names" > flanking_nonintersecting_reads/summary/${peak_name}.combined.summary.tsv
# rm -f flanking_nonintersecting_reads/summary/${peak_name}.combined.summary.tsv

# Run the summary step directly
for file in flanking_nonintersecting_reads/summary/${peak_name}*[01]muts.[35]flank.summary.tsv; do 
    muts=$(echo "$file" | grep -o "[01]muts" | cut -c1)
    flank=$(echo "$file" | grep -o "[35]flank" | cut -c1)

    awk -v muts="$muts" -v flank="$flank" '
        {
            len = $7 - $6;
            key = len "\t" $11;
            sum[key] += $4;
            label[key] = $8;
        }
        END {
            for (key in sum) {
                printf "%s\t%d\t%s\t%s\t%s\n", key, sum[key], label[key], muts, flank;
            }
        }
    ' "$file"
done >> flanking_nonintersecting_reads/summary/${peak_name}.combined.summary.tsv

echo "Summary complete: ${peak_name}.combined.summary.tsv"

rm -f "flanking_nonintersecting_reads/fasta/${peak_name}*" "flanking_nonintersecting_reads/bed/${peak_name}*bed" "flanking_nonintersecting_reads/reads/${peak_name}*" 

find flanking_nonintersecting_reads/summary/ -maxdepth 1 -type f -name "${peak_name}*" ! -name "${peak_name}.combined.summary.tsv" -exec rm {} +

end_time=$(date +%s)
elapsed=$(( end_time - start_time ))

echo "Elapsed time: ${elapsed} seconds"

echo "All jobs submitted!"