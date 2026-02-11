#!/bin/bash
set -e  # Exit immediately if a command exits with a non-zero status

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../../config/paths.sh"

# Check arguments: 3 required, 4th is optional
if [ $# -lt 3 ] || [ $# -gt 4 ]; then
    echo "Usage: $0 <root_directory> <peak_directory_name> <bam_peak_name> [bed_peak_name]"
    exit 1
fi

module load BEDTools/2.30.0-GCC-10.2.0 SAMtools/1.19.2-GCC-13.2.0 picard/2.25.1-Java-11 R/4.3.1-foss-2022b

root_directory="$1"
peak_directory_name="$2"
bam_peak_name="$3"
bed_peak_name="${4:-$bam_peak_name}"  # Use 4th arg if provided, otherwise default to 3rd
home_directory=$(dirname "$root_directory")  # Parent of species directory

# Determine work_prefix
if [ "$bed_peak_name" == "$bam_peak_name" ]; then
    work_prefix="$bam_peak_name"
else
    work_prefix="${bed_peak_name}__${bam_peak_name}"
fi

# Change working directory
cd "$root_directory/peaks/$peak_directory_name/longest_kmer"
echo "Current directory: $(pwd)"

# Input file paths
bam_file="${root_directory}/alignment/${bam_peak_name}_blFilter.bam"
bed_file="bed/${bed_peak_name}.longest_kmer.bed"

# Check if input files exist
if [ ! -f "$bam_file" ]; then
    echo "Error: BAM file '$bam_file' not found. Exiting."
    exit 1
fi

if [ ! -f "$bed_file" ]; then
    echo "Error: BED file '$bed_file' not found. Exiting."
    exit 1
fi

############ module for removing longest kmers of shuffle probes with their nonshuffled probes

for muts in 0 1; do
    # Create the interlaced file
    eval "grep -P  \"${muts}$\" ${bed_file} > bed/${work_prefix}.longest_kmer.${muts}.bed"
done

echo "split longest kmer bed according to mutation tolerance..."

# Function to process each subset
process_bed_file() {
    local input_file=$1
    local base_name=$(basename "$input_file" .bed)

    # Step 2: Split based on "shuffle" presence
    grep "shuffle" "$input_file" > "bed/${base_name}.shuffle.bed"
    grep -v "shuffle" "$input_file" > "bed/${base_name}.nonshuffle.bed"

    # Step 3: Process each file
    for subset in "shuffle" "nonshuffle"; do
        file="bed/${base_name}.${subset}.bed"
        [[ ! -s "$file" ]] && continue # Skip if empty

        awk 'BEGIN {OFS="\t"} {
            split($4, parts, "_");
            probe_target_shuffle_rep = parts[1];
            for (i = 2; i <= length(parts)-2; i++) {
                probe_target_shuffle_rep = probe_target_shuffle_rep "_" parts[i];
            }
            split(probe_target_shuffle_rep, probe_target_parts, ".");
            probe_target_level = probe_target_parts[1] "." probe_target_parts[2];
            print $0, probe_target_level;
        }'  "$file" > "bed/${base_name}.${subset}.processed.bed"


        # Step 4: Split based on column 5
        awk -v out_dir="bed" -v prefix="${base_name}.${subset}" 'BEGIN {OFS="\t"} {
            file = out_dir "/" prefix "." $5 ".bed";
            print $1, $2, $3, $4 > file;
        }' "bed/${base_name}.${subset}.processed.bed"

        rm -f "bed/${base_name}.${subset}.processed.bed"

        # Step 5: Sort each output file by column 1 (character) and column 2 (numeric)
        for out_file in "bed/${base_name}.${subset}."*.bed; do
            sort -k1,1 -k2,2n "$out_file" -o "$out_file"
        done
    done
}


echo "Splitting bed files according to their probe target, probel level and shuffle repeat..."

# Process both 0 and 1 groups
process_bed_file "bed/${work_prefix}.longest_kmer.0.bed"
process_bed_file "bed/${work_prefix}.longest_kmer.1.bed"

echo "Splitting complete!"

echo "Processing bed file to remove shuffle kmers overlapping their nonshuffle cognate probes..."

for nonshuffle_file in "bed"/${work_prefix}.longest_kmer.*.nonshuffle.*.bed; do
    echo $nonshuffle_file
    shuffle_file="${nonshuffle_file/nonshuffle/shuffle}"  # Replace 'nonshuffle' with 'shuffle'
    echo $shuffle_file


    if [[ -f "$shuffle_file" ]]; then
        intersection_file="${nonshuffle_file/.nonshuffle./.intersected.}"
        
        # Perform bedtools intersect (find shuffle entries intersecting nonshuffle by ≤7 bases)
        bedtools intersect -a "$shuffle_file" -b "$nonshuffle_file" -wao | awk '$NF < 7' > "$intersection_file"
    fi
done

echo "Intersection files created"

bed_file_intersection_removed="bed/${work_prefix}.longest_kmer.intersection_removed.bed"

# keeping first four columns of all split nonshuffle probe bed files as well as for all split shuffle probe bed files (after intersection with their concordant nonshuffle probe is removed)
cut -f 1-4 bed/${work_prefix}.longest_kmer.*nonshuffle*.*.bed bed/${work_prefix}.longest_kmer.*intersected*.bed > ${bed_file_intersection_removed}
# removing intermediate files
ls bed/${work_prefix}.longest_kmer.*.bed | grep -v "intersection_removed" | while read intermediate_file; do rm -f ${intermediate_file}; done

echo "Processing complete. Files saved in bed/ folder"


############



# Job 1: Retrieve intersecting reads (30 GB)
job1="getReads_${work_prefix}"
bsub -J "$job1" -W "4:00" -R "rusage[mem=30GB] span[hosts=1]" \
     -oo "intersecting_reads/${job1}.out" -eo "intersecting_reads/${job1}.err" \
     "bedtools intersect -abam \"$bam_file\" -b \"$bed_file_intersection_removed\" | \
      java -jar \"$EBROOTPICARD/picard.jar\" SortSam -I /dev/stdin -O /dev/stdout -SORT_ORDER queryname | \
      samtools view - | cut -f 1 | uniq > \"intersecting_reads/${work_prefix}.longest_kmer.readNames.txt\""

# Job 2: Extract reads by name (15 GB, depends on job 1)
job2="extractReads_${work_prefix}"
bsub -J "$job2" -W "4:00" -R "rusage[mem=15GB] span[hosts=1]" \
     -oo "intersecting_reads/${job2}.out" -eo "intersecting_reads/${job2}.err" \
     -w "done($job1)" \
     "java -jar \"$EBROOTPICARD/picard.jar\" FilterSamReads -I \"$bam_file\" \
      -O \"intersecting_reads/${work_prefix}.longest_kmer.readNames.bam\" \
      -READ_LIST_FILE \"intersecting_reads/${work_prefix}.longest_kmer.readNames.txt\" \
      -FILTER includeReadList"

# Job 3: Sort reads (15 GB, depends on job 2)
job3="sortReads_${work_prefix}"
bsub -J "$job3" -W "4:00" -R "rusage[mem=15GB] span[hosts=1]" \
     -oo "intersecting_reads/${job3}.out" -eo "intersecting_reads/${job3}.err" \
     -w "done($job2)" \
     "samtools sort -o \"intersecting_reads/${work_prefix}.longest_kmer.readNames.sorted.bam\" \
      \"intersecting_reads/${work_prefix}.longest_kmer.readNames.bam\""

# Job 4: Mark duplicates (15 GB, depends on job 3)
job4="markDups_${work_prefix}"
bsub -J "$job4" -W "4:00" -R "rusage[mem=25GB] span[hosts=1]" \
     -oo "intersecting_reads/${job4}.out" -eo "intersecting_reads/${job4}.err" \
     -w "done($job3)" \
     "java -jar \"$EBROOTPICARD/picard.jar\" MarkDuplicates \
      -I \"intersecting_reads/${work_prefix}.longest_kmer.readNames.sorted.bam\" \
      -O \"intersecting_reads/${work_prefix}.longest_kmer.MD.bam\" \
      -M \"intersecting_reads/${work_prefix}.longest_kmer.MD.txt\" \
      -REMOVE_DUPLICATES true \
      -ASSUME_SORT_ORDER coordinate \
      -CREATE_INDEX true"

# Job 5: intersecting deduplicated reads with longest kmers (5 GB, depends on job 4)
job5="bamBedIntersect_${work_prefix}"
bsub -J "$job5" -W "4:00" -R "rusage[mem=30GB] span[hosts=1]" \
     -oo "intersecting_reads/${job5}.out" -eo "intersecting_reads/${job5}.err" \
     -w "done($job4)" \
     "bedtools intersect -bed -wb \
      -abam \"intersecting_reads/${work_prefix}.longest_kmer.MD.bam\" \
      -b \"${bed_file_intersection_removed}\" > \"intersecting_reads/${work_prefix}.longest_kmer.bed\""

# Wait for the final read processing job to finish
echo "Waiting for read extraction jobs to complete..."
bwait -w "done($job5)"

# Create a unique job group for this run
job_group="/kmer_processing_${work_prefix}_$(date +%s)"
bgadd -L 100 $job_group
echo "Created job group: $job_group"
# Track whether any jobs have been submitted
job_count=0

# Process the file and split based on the 17th column (probe_target_shuffle_rep)
awk -v out_dir="./intersecting_reads/" -v prefix="$work_prefix" 'BEGIN {OFS="\t"} {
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
}' "intersecting_reads/${work_prefix}.longest_kmer.bed"

for sample_probe_file in $(ls intersecting_reads/$work_prefix*.bed | grep -v "intersecting_reads/$work_prefix.longest_kmer.bed" | sed "s|intersecting_reads/||; s|.longest_kmer.bed$||"); do
    echo "$sample_probe_file"

    # Check if R job is already running
    rJobName="processing_kmerReadsIntersection_${sample_probe_file}"
    rJobExists=$(bjobs -J "$rJobName" 2>/dev/null | tail -n +2)
    rOutFile="../jobOutput/${rJobName}.out"
    rDoneFile="../jobOutput/${rJobName}.done"

    # ls intersecting_reads/${sample_probe_file}.longest_kmer.bed

    # && ! -f "$rDoneFile" 


    # Submit job only if it's not running and hasn't completed before
    if [[ -z "$rJobExists" ]]; then
        echo "Submitting R job: $rJobName using kmerPositionsIntersectingReads.R"
        bsub -g $job_group -J "$rJobName" -W "48:0" -n 1 -R "rusage[mem=25GB] span[hosts=1]" \
             -oo "$rOutFile" \
             "Rscript ${home_directory}/code/analysis/reads/process_kmer_read_intersection.R 'intersecting_reads/${sample_probe_file}.longest_kmer.bed' && touch $rDoneFile"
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

column_names="k\tmutations\tkmer_start_read_distance\tindividual_sum\tcumulative_sum\tquery_probe_rep"

# Write column names to the output file
echo -e "$column_names" > intersecting_reads/${work_prefix}.longest_kmer.summary.tsv

# ls intersecting_reads/${work_prefix}.*.longest_kmer.summary.tsv
# Append the content of all summary files (without re-adding the header)
tail -q -n +2 intersecting_reads/${work_prefix}.*.longest_kmer.summary.tsv >> intersecting_reads/${work_prefix}.longest_kmer.summary.tsv

# removing intermediate files

rm -f "intersecting_reads/${work_prefix}.longest_kmer.bed" "intersecting_reads/${work_prefix}.longest_kmer.readNames.txt" "intersecting_reads/${work_prefix}.longest_kmer.readNames.bam" "intersecting_reads/${work_prefix}.longest_kmer.readNames.sorted.bam" "intersecting_reads/*${work_prefix}*.out" "intersecting_reads/*${work_prefix}*.err"
# removing intermediate summary tables
rm -f intersecting_reads/${work_prefix}.*.longest_kmer.summary.tsv
# removing intermediate bed files
rm -f intersecting_reads/${work_prefix}.*.*.bed
# removing job output files for sample probe combinations to declutter folder (they finished successfully)
rm -f ../jobOutput/processing_kmerReadsIntersection_${work_prefix}*.*.*
# creating file indicating job has completed
touch ../jobOutput/lkReadIntersection_${work_prefix}.done

echo "finsihed!"