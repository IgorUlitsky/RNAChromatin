#!/bin/bash
# =============================================================================
# Script: antisense_sense_overlap.sh
# Description: Computes peak overlap between antisense (control) and sense
#              (experimental) probe samples. For each antisense/sense pair,
#              concatenates and merges antisense peaks, then counts overlapping
#              peaks per chromosome using bedtools intersect.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   bash antisense_sense_overlap.sh <input_tsv> <output_tsv> <root_directory>
#
# Arguments:
#   input_tsv      - TSV with columns: species, gse, antisense_gsm, sense_gsm,
#                    target_transcript, peak_directory
#   output_tsv     - Output TSV path for overlap results
#   root_directory - Base project directory (e.g., /path/to/chirp)
#
# Input Files:
#   - Peak files: {root_directory}/{species}/peaks/{peak_directory}/peaks/{gsm}_peaks.narrowPeak
#
# Output Files:
#   - Overlap TSV with columns: species, gse, antisense_gsm, sense_gsm,
#     target_transcript, peak_directory, chromosome, antisense_count,
#     sense_count, antisense_overlap_count, sense_overlap_count
#
# Dependencies: bedtools, awk, sort
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# 1. ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -lt 3 ]; then
    echo "Usage: $0 <input_tsv> <output_tsv> <root_directory>"
    exit 1
fi

input_tsv="$1"
output_tsv="$2"
root_directory="$3"

# -----------------------------------------------------------------------------
# 2. WRITE OUTPUT HEADER
# -----------------------------------------------------------------------------

echo -e "species\tgse\tantisense_gsm\tsense_gsm\ttarget_transcript\tpeak_directory\tchromosome\tantisense_count\tsense_count\tantisense_overlap_count\tsense_overlap_count" > "$output_tsv"

# -----------------------------------------------------------------------------
# 3. PROCESS EACH ANTISENSE/SENSE PAIR
# -----------------------------------------------------------------------------

# Skip header and process rows
tail -n +2 "$input_tsv" | while IFS=$'\t' read -r species gse gsm_list sense_gsm target_transcript peak_directory; do
    sense_file="${root_directory}/${species}/peaks/${peak_directory}/peaks/${sense_gsm}_peaks.narrowPeak"

    # Check sense file exists
    if [[ ! -f "$sense_file" ]]; then
        echo "Skipping $gsm_list vs $sense_gsm (sense file missing)" >&2
        continue
    fi

    # Temporary files for antisense peak merging
    gsm_cat=$(mktemp)
    gsm_merged=$(mktemp)
    gsm_names=()
    IFS=',' read -ra gsm_arr <<< "$gsm_list"

    # Concatenate all antisense GSMs that exist
    for gsm in "${gsm_arr[@]}"; do
        gsm_file="${root_directory}/${species}/peaks/${peak_directory}/peaks/${gsm}_peaks.narrowPeak"
        if [[ -f "$gsm_file" ]]; then
            cat "$gsm_file" >> "$gsm_cat"
            gsm_names+=("$gsm")
        else
            echo "Missing antisense file for $gsm" >&2
        fi
    done

    if [[ ! -s "$gsm_cat" ]]; then
        echo "Skipping $gsm_list vs $sense_gsm (no valid antisense files)" >&2
        rm -f "$gsm_cat" "$gsm_merged"
        continue
    fi

    # Sort and merge antisense peaks
    sort -k1,1 -k2,2n "$gsm_cat" | bedtools merge > "$gsm_merged"

    # Collect all chromosomes from both files
    chromosomes=$( (cut -f1 "$gsm_merged"; cut -f1 "$sense_file") | sort -u )

    # -------------------------------------------------------------------------
    # 4. COMPUTE PER-CHROMOSOME OVERLAP COUNTS
    # -------------------------------------------------------------------------

    for chr in $chromosomes; do
        antisense_count=$(awk -v c="$chr" '$1==c' "$gsm_merged" | wc -l)
        sense_count=$(awk -v c="$chr" '$1==c' "$sense_file" | wc -l)

        if [[ $antisense_count -eq 0 && $sense_count -eq 0 ]]; then
            continue
        fi

        antisense_overlap_count=$(bedtools intersect -wa -a "$gsm_merged" -b "$sense_file" | awk -v c="$chr" '$1==c' | sort -u | wc -l)
        sense_overlap_count=$(bedtools intersect -wa -a "$sense_file" -b "$gsm_merged" | awk -v c="$chr" '$1==c' | sort -u | wc -l)

        echo -e "${species}\t${gse}\t${gsm_list}\t${sense_gsm}\t${target_transcript}\t${peak_directory}\t${chr}\t${antisense_count}\t${sense_count}\t${antisense_overlap_count}\t${sense_overlap_count}" >> "$output_tsv"
    done

    rm -f "$gsm_cat" "$gsm_merged"
done
