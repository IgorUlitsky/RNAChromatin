#!/bin/bash
set -e

if [ "$#" -ne 6 ]; then
    echo "Usage: $0 <root_directory> <genome_assembly> <sample_probe_file> <muts> <peak_name> <gse>"
    exit 1
fi

root_directory="$1"
genome_assembly="$2"
sample_probe_file="$3"
muts="$4"
peak_name="$5"
gse="$6"

module load BEDTools/2.30.0-GCC-10.2.0 SAMtools/1.19.2-GCC-13.2.0 picard/2.25.1-Java-11 R/4.3.1-foss-2022b

echo "[INFO] Processing: ${sample_probe_file}.${muts}muts"

# Step 1: Convert bed to fasta
echo "[INFO] Extracting sequences with bedtools getfasta"
bedtools getfasta -fi ${root_directory}/auxiliary/${genome_assembly}.fa \
  -bed flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.bed \
  > flanking_nonintersecting_reads/fasta/${sample_probe_file}.${muts}muts.fa

# Step 2: Determine strand
echo "[INFO] Running R script to assign strand"
Rscript ${root_directory}/../code/longestKmer_strand.R "flanking_nonintersecting_reads/fasta/${sample_probe_file}.${muts}muts.fa ${gse} 7 20"

# Step 3: Loop over 3' and 5' flanks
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

    echo "[INFO] Running bedtools flank with args: $flank_args"
    bedtools flank $flank_args -s \
      -i flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      -g ${root_directory}/auxiliary/${genome_assembly}.chrom.sizes \
      > flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.${flank_end}flank.bed

    # Step 4: Get reads intersecting flank only
    echo "[INFO] Getting intersecting reads minus kmer region"
    # bedtools intersect -S -abam ${root_directory}/alignment/${peak_name}_blFilter.bam \
    bedtools intersect $intersect_arg -abam ${root_directory}/alignment/${peak_name}_blFilter.bam \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.${flank_end}flank.bed | \
      bedtools intersect -v -abam - \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      > flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.bam

    # Step 5: Remove duplicates
    echo "[INFO] Removing duplicate reads with Picard"
    java -jar "$EBROOTPICARD/picard.jar" MarkDuplicates \
      -I "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.bam" \
      -O "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bam" \
      -M "flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.txt" \
      -REMOVE_DUPLICATES true \
      -ASSUME_SORT_ORDER coordinate \
      -CREATE_INDEX true

    # Step 6: Generate bedgraph
    echo "[INFO] Calculating coverage and converting to bedgraph"
    samtools sort flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bam | \
      genomeCoverageBed -5 -bg -ibam - | \
      bedtools makewindows -b stdin -s 1 -w 1 -i src | \
      LC_COLLATE=C sort -k1,1 -k2,2n \
      > flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bedgraph

    # Step 7: Find closest distance to kmer
    echo "[INFO] Finding closest feature distance"
    bedtools closest -d \
      -a flanking_nonintersecting_reads/reads/${sample_probe_file}.${muts}muts.${flank_end}flank.MD.bedgraph \
      -b flanking_nonintersecting_reads/bed/${sample_probe_file}.${muts}muts.strand_sort.bed \
      > flanking_nonintersecting_reads/summary/${sample_probe_file}.${muts}muts.${flank_end}flank.summary.tsv

    echo "[INFO] === Done with flank_end: ${flank_end}' ==="
done

echo "[INFO] Finished processing ${sample_probe_file}.${muts}muts"