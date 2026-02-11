#!/bin/bash
# =============================================================================
# Script: common_peaks.sh
# Description: Identifies common and very common peaks across independent
#              RNA-chromatin studies. Merges all peaks, creates a boolean intersection
#              matrix, then calls common_peak_calling.R to classify peaks by
#              how many independent studies they appear in.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   ./common_peaks.sh <root_directory> <species> <peak_directory_name> \
#                     <sample_name_prefix> <genome_assembly> \
#                     <common_threshold> <very_common_threshold>
#
# Arguments:
#   root_directory         - Project root directory (e.g., ~/chirp)
#   species                - Species name (e.g., human, mouse)
#   peak_directory_name    - Subdirectory under peaks/ (e.g., common)
#   sample_name_prefix     - Sample name prefix (e.g., GSM)
#   genome_assembly        - Genome assembly name (e.g., hg19, mm10)
#   common_threshold       - Minimum number of independent studies for "common" peaks (inclusive)
#   very_common_threshold  - Minimum number of independent studies for "very common" peaks (exclusive)
#
# Output:
#   very_common_peaks.bed                       - Peaks in > very_common_threshold studies
#   common_peaks.bed                            - Peaks in >= common_threshold and <= very_common_threshold studies
#   peakVSmerged/merged_peaks.vs.all.txt        - Count matrix of merged peaks vs all samples
#   peakVSmerged/merged_peaks.vs.all.boolean.txt - Boolean matrix of merged peaks vs all samples
#   peak_count_table.txt                          - Per-sample counts of total, common, and very common peaks
#   data/common_peaks.RData                     - R data file with full peak tables
#
# Dependencies: BEDTools, R 4.1.1, common_peak_calling.R
# =============================================================================

# Uncomment for debugging
# set -x

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -ne 7 ]; then
    echo "Usage: $0 <root_directory> <species> <peak_directory_name> <sample_name_prefix> <genome_assembly> <common_threshold> <very_common_threshold>"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

root_directory="$1"
species="$2"
peak_directory_name="$3"
sample_name_prefix="$4"
genome_assembly="$5"
common_threshold="$6"
very_common_threshold="$7"
auxiliary_directory="$root_directory/$species/auxiliary"

# -----------------------------------------------------------------------------
# DIRECTORY SETUP
# -----------------------------------------------------------------------------

echo "$auxiliary_directory"
cd "$root_directory/$species/peaks/$peak_directory_name"
echo "Current directory: $(pwd)"

module load BEDTools/2.30.0-GCC-10.2.0

mkdir -p peakVSmerged/ peakVScommonPeaks/ peakVSveryCommonPeaks/ jobOutput/ "${root_directory}/${species}/plots/common_peaks/"

if [ -f "input_peaks.tsv" ]; then
    echo "Sorting and merging all peaks"
    while read -r GSE GSM FILE; do
        cat "${FILE}"
    done < input_peaks.tsv | bedtools sort -i stdin -g "${auxiliary_directory}/${genome_assembly}_chr.txt" > all_peaks_sorted.bed

    bedtools merge -i all_peaks_sorted.bed > merged_peaks.bed
    wc -l all_peaks_sorted.bed merged_peaks.bed > peak_numbers.txt
    echo "finished..."

    echo "Intersecting peak files with all peaks merged"
    while read -r GSE GSM FILE; do
        bedtools intersect -c -a merged_peaks.bed -b "${FILE}" | awk -F '\t' '{print $4}' > "peakVSmerged/merged_peaks.vs.${GSM}.txt"
    done < input_peaks.tsv
    echo "finished..."

    echo "creating table of merged peaks vs all peaks"
    paste merged_peaks.bed $(awk -F'\t' '{print "peakVSmerged/merged_peaks.vs." $2 ".txt"}' input_peaks.tsv) > peakVSmerged/merged_peaks.vs.all.txt
    # paste merged_peaks.bed peakVSmerged/merged_peaks.vs.${sample_name_prefix}*.txt > peakVSmerged/merged_peaks.vs.all.txt
    echo "finished..."
    awk -F '\t' '{OFS="\t"; for (i=1; i<=3; i++) printf "%s\t", $i; for (i=4; i<=NF; i++) printf "%s\t", ($i != 0) ? "TRUE" : "FALSE"; printf "\n"}' peakVSmerged/merged_peaks.vs.all.txt > peakVSmerged/merged_peaks.vs.all.boolean.txt
    
    column_names=$(echo -e "chr\tstart\tend\t$(awk -F'\t' '{print $1 "." $2}' input_peaks.tsv | paste -s -d '\t')" )
    echo "$column_names" | cat - peakVSmerged/merged_peaks.vs.all.txt > peakVSmerged/temp.txt
    mv -f peakVSmerged/temp.txt peakVSmerged/merged_peaks.vs.all.txt

    echo "$column_names" | cat - peakVSmerged/merged_peaks.vs.all.boolean.txt > peakVSmerged/temp.txt
    mv -f peakVSmerged/temp.txt peakVSmerged/merged_peaks.vs.all.boolean.txt

    # Rscript processing merged_peaks.vs.all.boolean.txt
    # module load R/4.1.1
    module load R/4.1.1-foss-2021a

    echo "calling common and very common peaks"
    Rscript ${root_directory}/code/analysis/other/common_peak_calling.R ${root_directory}/${species}/peaks/${peak_directory_name} ${common_threshold} ${very_common_threshold}

    echo "Intersecting peak files common and very common peaks"
    rm -f peak_count_table.txt
    while read -r GSE GSM FILE; do
        bedtools intersect -a "${FILE}" -b common_peaks.bed | cut -f 1-4 > "peakVScommonPeaks/${GSM}_common_peaks.bed"
        bedtools intersect -a "${FILE}" -b very_common_peaks.bed | cut -f 1-4 > "peakVSveryCommonPeaks/${GSM}_very_common_peaks.bed"
    
    # Collect the counts and remove the trailing tab
    counts=$(wc -l ${FILE} peakVScommonPeaks/${GSM}_common_peaks.bed peakVSveryCommonPeaks/${GSM}_very_common_peaks.bed | awk '{print $1}' | head -n -1 | tr '\n' '\t' | sed 's/\t$//')
    
    echo -e "${GSM}\t${counts}" >> peak_count_table.txt
    done < all_peaks.tsv

    column_names=$(echo -e "gsm\ttotal_peaks\tcommon_peaks\tvery_common_peaks")
    echo "$column_names" | cat -  peak_count_table.txt > temp.txt
    mv -f temp.txt peak_count_table.txt

    echo "Finished"
else
    echo "File input_peaks.tsv does not exist. Exiting the script."
    exit 1
fi
