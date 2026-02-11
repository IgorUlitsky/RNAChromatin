#!/bin/bash
# =============================================================================
# Script: process_flanking_lk_reads.sh
# Description: Processes flanking regions around longest k-mer (LK) positions
#              within peaks. For each sample-probe-mutation combination, extracts
#              sequences, determines strand orientation, then for both 3' and 5'
#              flanks: identifies reads intersecting the flank (but not the k-mer
#              region), removes duplicates, generates coverage bedgraphs, and
#              computes distances to the k-mer position.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   ./process_flanking_lk_reads.sh <root_directory> <genome_assembly> \
#       <sample_probe_file> <muts> <peak_name> <gse>
#
# Arguments:
#   root_directory     - Species-level directory (e.g., {project_dir}/{species}/peaks/{peak_dir}/)
#   genome_assembly    - Genome assembly name (e.g., hg38, mm10)
#   sample_probe_file  - Sample-probe file prefix (without extension)
#   muts               - Mutation tolerance for k-mer matching
#   peak_name          - Peak sample name for BAM file lookup
#   gse                - GEO series accession (e.g., GSE162221)
#
# Input Files:
#   - {root_directory}/auxiliary/{genome_assembly}.fa
#   - {root_directory}/auxiliary/{genome_assembly}.chrom.sizes
#   - flanking_nonintersecting_reads/bed/{sample_probe_file}.{muts}muts.bed
#   - {root_directory}/alignment/{peak_name}_blFilter.bam
#
# Output Files:
#   - flanking_nonintersecting_reads/fasta/{sample_probe_file}.{muts}muts.fa
#   - flanking_nonintersecting_reads/bed/{sample_probe_file}.{muts}muts.strand_sort.bed
#   - flanking_nonintersecting_reads/bed/{sample_probe_file}.{muts}muts.{3|5}flank.bed
#   - flanking_nonintersecting_reads/reads/{sample_probe_file}.{muts}muts.{3|5}flank.MD.bam
#   - flanking_nonintersecting_reads/reads/{sample_probe_file}.{muts}muts.{3|5}flank.MD.bedgraph
#   - flanking_nonintersecting_reads/summary/{sample_probe_file}.{muts}muts.{3|5}flank.summary.tsv
#
# Processing Steps:
#   1. Convert BED to FASTA (bedtools getfasta)
#   2. Assign strand orientation (longest_kmer_strand.R)
#   3. For each flank direction (3' and 5'):
#      a. Generate flanking regions (bedtools flank, 25bp)
#      b. Extract reads intersecting flank but not k-mer region
#      c. Remove duplicate reads (Picard MarkDuplicates)
#      d. Generate coverage bedgraph (samtools/genomeCoverageBed)
#      e. Compute distance to nearest k-mer (bedtools closest)
#
# Dependencies: BEDTools/2.30.0, SAMtools/1.19.2, picard/2.25.1, R/4.3.1
# =============================================================================

set -e

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ "$#" -ne 6 ]; then
    echo "Usage: $0 <root_directory> <genome_assembly> <sample_probe_file> <muts> <peak_name> <gse>"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

root_directory="$1"
genome_assembly="$2"
sample_probe_file="$3"
muts="$4"
peak_name="$5"
gse="$6"

# -----------------------------------------------------------------------------
# MODULE LOADING
# -----------------------------------------------------------------------------

module load BEDTools/2.30.0-GCC-10.2.0 SAMtools/1.19.2-GCC-13.2.0 picard/2.25.1-Java-11 R/4.3.1-foss-2022b

# -----------------------------------------------------------------------------
# STEP 1: CONVERT BED TO FASTA
# -----------------------------------------------------------------------------

echo "[INFO] Processing: ${sample_probe_file}.${muts}muts"
echo "[INFO] Extracting sequences with bedtools getfasta"
bedtools getfasta -fi ${root_directory}/auxiliary/${genome_assembly}.fa \
  -bed flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.bed \
  > flanking_nonintersecting_reads/fasta/${sample_probe_file}.${muts}muts.fa

# -----------------------------------------------------------------------------
# STEP 2: DETERMINE STRAND ORIENTATION
# -----------------------------------------------------------------------------

echo "[INFO] Running R script to assign strand"
Rscript ${root_directory}/../code/analysis/kmer/longest_kmer_strand.R "flanking_nonintersecting_reads/fasta/${sample_probe_file}.${muts}muts.fa ${gse} 7 20"

# -----------------------------------------------------------------------------
# STEP 3: PROCESS 3' AND 5' FLANKING REGIONS
# -----------------------------------------------------------------------------

for flank_end in 3 5; do
    echo "[INFO] === Starting flank_end: ${flank_end}' ==="

    if [ "$flank_end" == "3" ]; then
        flank_args="-l 25 -r 0"
    else
        flank_args="-l 0 -r 25"
    fi

    if [ "$flank_end" == "3" ]; then
        intersect_arg="-S"
    else
        intersect_arg="-s"
    fi

    # -------------------------------------------------------------------------
    # STEP 3a: Generate flanking regions (25bp)
    # -------------------------------------------------------------------------

    echo "[INFO] Running bedtools flank with args: $flank_args"
    bedtools flank $flank_args -s \
      -i flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      -g ${root_directory}/auxiliary/${genome_assembly}.chrom.sizes \
      > flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.${flank_end}flank.bed

    # -------------------------------------------------------------------------
    # STEP 3b: Extract reads intersecting flank (excluding k-mer region)
    # -------------------------------------------------------------------------

    echo "[INFO] Getting intersecting reads minus kmer region"
    bedtools intersect $intersect_arg -abam ${root_directory}/alignment/${peak_name}_blFilter.bam \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.${flank_end}flank.bed | \
      bedtools intersect -v -abam - \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      > flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.bam

    # -------------------------------------------------------------------------
    # STEP 3c: Remove duplicate reads
    # -------------------------------------------------------------------------

    echo "[INFO] Removing duplicate reads with Picard"
    java -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
      -I "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.bam" \
      -O "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bam" \
      -M "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.txt" \
      -REMOVE_DUPLICATES true \
      -ASSUME_SORT_ORDER coordinate \
      -CREATE_INDEX true

    # -------------------------------------------------------------------------
    # STEP 3d: Generate coverage bedgraph
    # -------------------------------------------------------------------------

    echo "[INFO] Calculating coverage and converting to bedgraph"
    samtools sort flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bam | \
      genomeCoverageBed -5 -bg -ibam - | \
      bedtools makewindows -b stdin -s 1 -w 1 -i src | \
      LC_COLLATE=C sort -k1,1 -k2,2n \
      > flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bedgraph

    # -------------------------------------------------------------------------
    # STEP 3e: Find closest distance to k-mer
    # -------------------------------------------------------------------------

    echo "[INFO] Finding closest feature distance"
    bedtools closest -d \
      -a flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bedgraph \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      > flanking_nonintersecting_reads/summary/${sample_probe_file}.${muts}muts.${flank_end}flank.summary.tsv

    echo "[INFO] === Done with flank_end: ${flank_end}' ==="
done

echo "[INFO] Finished processing ${sample_probe_file}.${muts}muts"
