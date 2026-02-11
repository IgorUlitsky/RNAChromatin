#!/bin/bash
# =============================================================================
# Script: pairModule.sh
# Description: Analyze overlapping peaks between paired even/odd probe samples
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/paths.sh"
#
# This script compares peaks from two paired samples (typically even and odd
# probe sets targeting the same RNA) and performs:
#   1. Statistical overlap analysis (AnalyzePeakOverlaps)
#   2. Generation of intersect (narrow) and union (wide) peak sets
#   3. HOMER and STREME motif discovery on overlapping peaks
#   4. FIMO motif scanning against target transcript
#   5. K-mer counting on overlap regions
#   6. Count k-mers from probe sequences in peaks
#   7. Run longest k-mer processing (after k-mer counting completes)
#
# Usage:
#   ./pairModule.sh <root_directory> <pair_output_directory> <pair_name> \
#                   <pair_input_directory> <pair_1> <pair_2> <pair_file_suffix> \
#                   <genome_assembly> <probe_prefix> <tx_name> <queue_name>
#
# Arguments:
#   root_directory       - Species directory (e.g., ~/chirp/human)
#   pair_output_directory - Output subdirectory name under peaks/ (e.g., "pairs")
#   pair_name            - Unique identifier for this pair analysis
#   pair_input_directory - Input subdirectory under peaks/ (e.g., "current")
#   pair_1               - GSM accession for first sample (typically even probes)
#   pair_2               - GSM accession for second sample (typically odd probes)
#   pair_file_suffix     - Peak file extension (e.g., _peaks.narrowPeak)
#   genome_assembly      - Genome assembly name (e.g., hg19)
#   probe_prefix         - GSE accession for probe files
#   tx_name              - Target transcript name for FIMO
#   queue_name           - LSF queue name
#
# Example:
#   ./pairModule.sh ~/chirp/human pairs GSE125266.DINO current \
#                   GSM2011201 GSM2011202 _peaks.narrowPeak hg19 \
#                   GSE76418 DINO ulitsky
#
# Output:
#   peaks/{pair_name}.intersect.bed  - Peaks present in both samples (narrow overlap)
#   peaks/{pair_name}.union.bed      - Merged peaks from both samples (wide overlap)
#   analyze_overlaps/                - Statistical overlap analysis results
#   homer/                           - HOMER motif results for overlaps
#   streme/                          - STREME motif results for overlaps
#   fimo/                            - FIMO results for overlaps
#   kmer/                            - K-mer count results for overlaps
#
# Dependencies:
#   - BEDTools 2.30.0
#   - HOMER 4.11
#   - MEME Suite 5.5.0
#   - Java (JRE) for k-mer counting and overlap analysis
#   - Custom tools: AnalyzePeakOverlaps, CountKmers
# =============================================================================

# Uncomment for debugging
# set -x

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -ne 11 ]; then
    echo "Usage: $0 <root_directory> <pair_output_directory> <pair_name> <pair_input_directory> <pair_1> <pair_2> <pair_file_suffix> <genome_assembly> <probe_prefix> <tx_name> <queue_name>"
    echo ""
    echo "Arguments:"
    echo "  root_directory        - Species directory (e.g., ~/chirp/human)"
    echo "  pair_output_directory - Output subdirectory under peaks/"
    echo "  pair_name             - Unique identifier for this pair"
    echo "  pair_input_directory  - Input subdirectory under peaks/"
    echo "  pair_1                - GSM for first sample (even probes)"
    echo "  pair_2                - GSM for second sample (odd probes)"
    echo "  pair_file_suffix      - Peak file extension"
    echo "  genome_assembly       - Genome assembly (hg19, mm10)"
    echo "  probe_prefix          - GSE accession for probes"
    echo "  tx_name               - Target transcript name"
    echo "  queue_name            - LSF queue name"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

# Command line arguments
root_directory="$1"
pair_output_directory="$2"
pair_name="$3"
pair_input_directory="$root_directory/peaks/$4/peaks"
pair_1="$5"
pair_2="$6"
pair_file_suffix="$7"
genome_assembly="$8"
probe_prefix="$9"
tx_name="${10}"
queue_name="${11}"

# Derived paths
auxiliary_directory="$root_directory/auxiliary"
probe_directory="$root_directory/probes"
transcript_directory="$root_directory/transcripts"
home_directory="${root_directory}/.."
species=$(basename "$root_directory")

# -----------------------------------------------------------------------------
# DIRECTORY SETUP
# -----------------------------------------------------------------------------

# Create output directory structure
mkdir -p "$root_directory/peaks/$pair_output_directory"
cd "$root_directory/peaks/$pair_output_directory"
echo "=============================================="
echo "Pair Module Processing: ${pair_name}"
echo "=============================================="
echo "Working directory: $(pwd)"
echo "Sample 1: ${pair_1}"
echo "Sample 2: ${pair_2}"

# Create output subdirectories
mkdir -p peaks/              # Overlap BED files
mkdir -p peaks_fasta/        # FASTA sequences of overlaps
mkdir -p peaks_nuc/          # Nucleotide content
mkdir -p top_peaks/          # Top scoring peaks (if needed)
mkdir -p top_peaks_fasta/    # FASTA of top peaks
mkdir -p homer/              # HOMER results
mkdir -p streme/             # STREME results
mkdir -p kmer/               # K-mer counts
mkdir -p analyze_overlaps/   # Overlap statistics
mkdir -p fimo/homer/         # FIMO with HOMER motifs
mkdir -p fimo/streme/        # FIMO with STREME motifs
mkdir -p jobOutput/          # Job logs

# -----------------------------------------------------------------------------
# OVERLAP ANALYSIS SETUP
# -----------------------------------------------------------------------------

# Path to custom overlap analysis tool (from config/paths.sh)
analyze_overlaps="$ANALYZE_OVERLAPS_TOOL"

# Build exclusion BED file list
# Exclusion regions are removed from overlap significance calculations:
# - very_common_peaks.bed: peaks found across many studies (likely artifacts)
# - {tx_name}.bed4: the target locus itself (expected to have peaks)
if [ -f "${root_directory}/peaks/common/very_common_peaks.bed" ] && [ -f "${transcript_directory}/${tx_name}.bed4" ]; then
    echo "Using very common peaks AND target locus for exclusion"
    tx_bed="${transcript_directory}/${tx_name}.bed4"
    very_common_bed="${root_directory}/peaks/common/very_common_peaks.bed"
    exclusion_bed="$very_common_bed,$tx_bed"
elif [ -f "${root_directory}/peaks/common/very_common_peaks.bed" ]; then
    echo "Using only very common peaks for exclusion"
    very_common_bed="${root_directory}/peaks/common/very_common_peaks.bed"
    exclusion_bed="$very_common_bed"
else
    echo "No exclusion BED files found - proceeding without exclusions"
    exclusion_bed=""
fi
echo "Exclusion BED: $exclusion_bed"

# -----------------------------------------------------------------------------
# INPUT VALIDATION
# -----------------------------------------------------------------------------

# Check if input peak files exist and are non-empty
if [ ! -s "${pair_input_directory}/${pair_1}${pair_file_suffix}" ]; then
    echo "ERROR: ${pair_input_directory}/${pair_1}${pair_file_suffix} is empty or missing"
    echo "${pair_name}" >> emptyPeak.out
    touch "${root_directory}/jobs/pairModule_${pair_name}.done"
    exit 1
fi

if [ ! -s "${pair_input_directory}/${pair_2}${pair_file_suffix}" ]; then
    echo "ERROR: ${pair_input_directory}/${pair_2}${pair_file_suffix} is empty or missing"
    echo "${pair_name}" >> emptyPeak.out
    touch "${root_directory}/jobs/pairModule_${pair_name}.done"
    exit 1
fi

# -----------------------------------------------------------------------------
# STATISTICAL OVERLAP ANALYSIS
# -----------------------------------------------------------------------------

# AnalyzePeakOverlaps performs permutation-based statistical testing
# to determine if overlap between two peak sets is greater than expected by chance
# Arguments: DB1 DB2 EXCLUDE_DBs CHR_LENs ITERATIONS OUTPUT

analyze_overlap_command="${analyze_overlaps} \
    analyze_overlaps/${pair_1}.bed analyze_overlaps/${pair_2}.bed \
    ${exclusion_bed} \
    ${auxiliary_directory}/${genome_assembly}.chrom.sizes \
    10 \
    analyze_overlaps/${pair_name}.txt"

echo "Overlap analysis command: $analyze_overlap_command"

module load jre

if [ ! -e "jobOutput/analyze_overlaps.${pair_name}.done" ]; then
    # Convert narrowPeak to simple BED (first 3 columns: chr, start, end)
    cut -f 1-3 ${pair_input_directory}/${pair_1}${pair_file_suffix} > analyze_overlaps/${pair_1}.bed &
    cut -f 1-3 ${pair_input_directory}/${pair_2}${pair_file_suffix} > analyze_overlaps/${pair_2}.bed
    wait  # Wait for background process to complete

    # Submit overlap analysis job
    bsub -q "${queue_name}" \
        -R "rusage[mem=4GB]" \
        -J "analyze_overlaps.${pair_name}" \
        -oo "jobOutput/analyze_overlaps.${pair_name}.out" \
        "${analyze_overlap_command} \
        && rm -f analyze_overlaps/${pair_1}.bed && rm -f analyze_overlaps/${pair_2}.bed \
        && touch jobOutput/analyze_overlaps.${pair_name}.done"
else
    echo "Overlap analysis for ${pair_name} previously completed"
fi

# -----------------------------------------------------------------------------
# GENERATE OVERLAP PEAK FILES
# -----------------------------------------------------------------------------

# Load BEDTools
module load BEDTools/2.30.0-GCC-10.2.0

# INTERSECT: Narrow overlap - only regions present in BOTH samples
# These are high-confidence peaks supported by both probe sets
bedtools intersect \
    -a ${pair_input_directory}/${pair_1}${pair_file_suffix} \
    -b ${pair_input_directory}/${pair_2}${pair_file_suffix} | \
    bedtools sort -g ${auxiliary_directory}/${genome_assembly}_chr.txt -i - | \
    awk -v OFS='\t' '{print $1, $2, $3}' > peaks/${pair_name}.intersect.bed

# UNION: Wide overlap - merged regions that overlap between samples
# First merge all peaks, then keep only those that had some overlap
cat ${pair_input_directory}/${pair_1}${pair_file_suffix} \
    ${pair_input_directory}/${pair_2}${pair_file_suffix} | \
    bedtools sort -g ${auxiliary_directory}/${genome_assembly}_chr.txt -i - | \
    bedtools merge -i - | \
    bedtools intersect -wa -a - -b peaks/${pair_name}.intersect.bed | \
    uniq > peaks/${pair_name}.union.bed

# Check if intersection produced any peaks
if [ ! -s "peaks/${pair_name}.intersect.bed" ]; then
    echo "ERROR: No intersection between peak files"
    echo "${pair_name}" >> emptyIntersect.out
    touch "${root_directory}/jobs/pairModule_${pair_name}.done"
    exit 1
fi

# -----------------------------------------------------------------------------
# PROCESS BOTH OVERLAP TYPES
# -----------------------------------------------------------------------------

# Loop through both intersect (narrow) and union (wide) overlap types
for overlap_type in "intersect" "union"; do
    echo "----------------------------------------------"
    echo "Processing ${overlap_type} peaks"
    echo "----------------------------------------------"

    # -------------------------------------------------------------------------
    # GENERATE FASTA SEQUENCES
    # -------------------------------------------------------------------------

    bedtools getfasta \
        -fi ${auxiliary_directory}/${genome_assembly}.fa \
        -bed peaks/${pair_name}.${overlap_type}.bed \
        > peaks_fasta/${pair_name}.${overlap_type}.fa

    number_of_peaks=$(wc -l < "peaks/${pair_name}.${overlap_type}.bed")
    echo "Number of ${overlap_type} peaks: $number_of_peaks"

    # Create output directories for this overlap type
    mkdir -p homer/${pair_name}.${overlap_type}/
    mkdir -p streme/${pair_name}.${overlap_type}/

    # Define inputs for motif analysis
    streme_input="peaks_fasta/${pair_name}.${overlap_type}.fa"
    homer_input="peaks/${pair_name}.${overlap_type}.bed"

    echo "STREME input: $streme_input"
    echo "HOMER input: $homer_input"

    # -------------------------------------------------------------------------
    # NUCLEOTIDE CONTENT
    # -------------------------------------------------------------------------

    bedtools nuc \
        -fi ${auxiliary_directory}/${genome_assembly}.fa \
        -bed peaks/${pair_name}.${overlap_type}.bed \
        > peaks_nuc/${pair_name}.${overlap_type}.nuc.sbed

    # -------------------------------------------------------------------------
    # HOMER MOTIF DISCOVERY
    # -------------------------------------------------------------------------

    # Load HOMER and R for motif analysis
    module load Homer/4.11-foss-2019b
    module load R/4.3.1-foss-2022b

    if [ ! -e "jobOutput/homerPeaks_${pair_name}.${overlap_type}.done" ]; then
        homer_job_ID=$(bsub \
            -J "homerPeaks_${pair_name}.${overlap_type}" \
            -R "rusage[mem=12GB]" \
            -oo "jobOutput/homerPeaks_${pair_name}.${overlap_type}.out" \
            -q "${queue_name}" \
            "findMotifsGenome.pl ${homer_input} ${auxiliary_directory}/${genome_assembly}.fa homer/${pair_name}.${overlap_type}/ \
            -len 8,9,10,11,12,13,14,15 \
            -size 200 \
            -p 4 \
            && touch jobOutput/homerPeaks_${pair_name}.${overlap_type}.done" | \
            awk -F'[<>]' '{print $2}')

        echo "HOMER job ID: ${homer_job_ID}"
    else
        echo "HOMER job previously completed"
    fi

    # -------------------------------------------------------------------------
    # HOMER TO MEME CONVERSION
    # -------------------------------------------------------------------------

    # Convert HOMER motifs to MEME format using custom R script
    # (replaces deprecated chen2meme from older MEME versions)
    motif2meme_script="${root_directory}/../code/analysis/other/movrs_motif_to_meme.R"

    if [ ! -e "jobOutput/motif2meme_${pair_name}.${overlap_type}.done" ]; then
        if [ -n "${homer_job_ID}" ]; then
            # Submit with dependency on HOMER job
            motif2meme_job_ID=$(bsub \
                -w "done(${homer_job_ID})" \
                -J "motif2meme_${pair_name}.${overlap_type}" \
                -R "rusage[mem=2GB]" \
                -oo "jobOutput/motif2meme_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "Rscript ${motif2meme_script} homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs.txt \
                && touch jobOutput/motif2meme_${pair_name}.${overlap_type}.done" | \
                awk -F'[<>]' '{print $2}')
        else
            # Submit without dependency (HOMER already done)
            motif2meme_job_ID=$(bsub \
                -J "motif2meme_${pair_name}.${overlap_type}" \
                -R "rusage[mem=2GB]" \
                -oo "jobOutput/motif2meme_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "Rscript ${motif2meme_script} homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs.txt \
                && touch jobOutput/motif2meme_${pair_name}.${overlap_type}.done" | \
                awk -F'[<>]' '{print $2}')
        fi

        echo "motif2meme job ID: ${motif2meme_job_ID}"
    else
        echo "motif2meme job previously completed"
    fi

    # -------------------------------------------------------------------------
    # STREME MOTIF DISCOVERY
    # -------------------------------------------------------------------------

    module load MEME/5.5.0-GCC-10.3.0

    if [ ! -e "jobOutput/stremePeaks_${pair_name}.${overlap_type}.done" ]; then
        streme_job_ID=$(bsub \
            -J "stremePeaks_${pair_name}.${overlap_type}" \
            -R "rusage[mem=25GB]" \
            -oo "jobOutput/stremePeaks_${pair_name}.${overlap_type}.out" \
            -q "${queue_name}" \
            "streme --p ${streme_input} --oc streme/${pair_name}.${overlap_type}/ \
            && touch jobOutput/stremePeaks_${pair_name}.${overlap_type}.done" | \
            awk -F'[<>]' '{print $2}')

        echo "STREME job ID: ${streme_job_ID}"
    else
        echo "STREME job previously completed"
    fi

    # -------------------------------------------------------------------------
    # FIMO MOTIF SCANNING
    # -------------------------------------------------------------------------

    if [ -f "${transcript_directory}/${tx_name}.fa" ]; then
        echo "Transcript FASTA found, running FIMO"

        # FIMO with STREME motifs
        if [ ! -z "${streme_job_ID}" ]; then
            echo "Submitting FIMO-STREME with dependency"
            bsub \
                -J "fimoStreme_${pair_name}.${overlap_type}" \
                -w "done(${streme_job_ID})" \
                -R "rusage[mem=0.5GB]" \
                -oo "jobOutput/fimoStreme_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "fimo --oc fimo/streme/${pair_name}.${overlap_type}/ --verbosity 1 --thresh 1.0E-4 streme/${pair_name}.${overlap_type}/streme.html ${transcript_directory}/${tx_name}.fa \
                && touch jobOutput/fimoStreme_${pair_name}.${overlap_type}.done"
        else
            echo "Submitting FIMO-STREME (STREME already done)"
            bsub \
                -J "fimoStreme_${pair_name}.${overlap_type}" \
                -R "rusage[mem=0.5GB]" \
                -oo "jobOutput/fimoStreme_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "fimo --oc fimo/streme/${pair_name}.${overlap_type}/ --verbosity 1 --thresh 1.0E-4 streme/${pair_name}.${overlap_type}/streme.html ${transcript_directory}/${tx_name}.fa \
                && touch jobOutput/fimoStreme_${pair_name}.${overlap_type}.done"
        fi

        # FIMO with HOMER motifs (requires motif2meme conversion)
        if [ ! -z "${motif2meme_job_ID}" ]; then
            bsub \
                -J "fimoHomer_${pair_name}.${overlap_type}" \
                -w "done(${motif2meme_job_ID})" \
                -R "rusage[mem=0.5GB]" \
                -oo "jobOutput/fimoHomer_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "fimo --oc fimo/homer/${pair_name}.${overlap_type}/ --verbosity 1 --thresh 1.0E-4 homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs.txt ${transcript_directory}/${tx_name}.fa \
                && touch jobOutput/fimoHomer_${pair_name}.${overlap_type}.done"
        else
            bsub \
                -J "fimoHomer_${pair_name}.${overlap_type}" \
                -R "rusage[mem=0.5GB]" \
                -oo "jobOutput/fimoHomer_${pair_name}.${overlap_type}.out" \
                -q "${queue_name}" \
                "fimo --oc fimo/homer/${pair_name}.${overlap_type}/ --verbosity 1 --thresh 1.0E-4 homer/${pair_name}.${overlap_type}/homerMotifs.all.motifs.txt ${transcript_directory}/${tx_name}.fa \
                && touch jobOutput/fimoHomer_${pair_name}.${overlap_type}.done"
        fi
    else
        echo "Transcript FASTA not found, skipping FIMO"
    fi

    # -------------------------------------------------------------------------
    # K-MER COUNTING
    # -------------------------------------------------------------------------

    # kmer_count from config/paths.sh
    kmer_count="$KMER_COUNT_TOOL"

    # Find probe files
    probe_filenames=$(ls ${probe_directory}/${probe_prefix}.*.fa 2>/dev/null | grep -v shuffle)

    if [ -n "$probe_filenames" ]; then
        module load jre

        # Create a unique job group for tracking k-mer jobs
        job_group="/countKmers_${pair_name}.${overlap_type}_$(date +%s)"
        bgadd -L 100 $job_group
        echo "Created job group: $job_group"

        # Track whether any jobs have been submitted
        job_count=0

        # Use split mode for large peak sets (>5K peaks)
        if [ "$number_of_peaks" -gt 5000 ]; then
            echo "Large peak set: using split mode for k-mer counting"

            for muts in {0..1}; do
                for i in {7..20}; do
                    if [ ! -e "jobOutput/countKmers_${pair_name}.${overlap_type}.${muts}.$i.done" ]; then
                        bsub -q "${queue_name}" \
                            -J "countKmers_${pair_name}.${overlap_type}.${muts}.$i" \
                            -g $job_group \
                            -R "rusage[mem=2GB]" \
                            -oo "jobOutput/countKmers_${pair_name}.${overlap_type}.${muts}.$i.out" \
                            "${home_directory}/code/analysis/kmer/split_kmer_count.sh ${root_directory} ${pair_name}.${overlap_type} ${probe_prefix} ${pair_output_directory} ${queue_name} 5000 ${i} ${muts} 10"
                        job_count=$((job_count + 1))
                    else
                        echo "K-mer counting (k=${i}, muts=${muts}) already completed"
                    fi
                done
            done
        else
            # Standard mode for smaller peak sets
            echo "Standard mode for k-mer counting"

            # Format probe files
            probe_files=$(echo "$probe_filenames" | paste -sd ",")
            echo "Probe files: $probe_files"

            probe_names=$(echo "$probe_filenames" | sed -n 's/.*\.\(.*\)\.\(.*\)\.probes\.fa/\1.\2/p' | paste -sd ",")
            echo "Probe names: $probe_names"

            for muts in {0..1}; do
                for i in {7..20}; do
                    if [ ! -e "jobOutput/countKmers_${pair_name}.${overlap_type}.${muts}.$i.done" ]; then
                        bsub -q "${queue_name}" \
                            -J "countKmers_${pair_name}.${overlap_type}.${muts}.$i" \
                            -g $job_group \
                            -R "rusage[mem=55GB]" \
                            -oo "jobOutput/countKmers_${pair_name}.${overlap_type}.${muts}.$i.out" \
                            "${kmer_count} ${probe_files} ${probe_names} peaks_fasta/${pair_name}.${overlap_type}.fa $i $i ${muts} 10 kmer/${pair_name}.${overlap_type} \
                            && touch jobOutput/countKmers_${pair_name}.${overlap_type}.${muts}.$i.done"
                        job_count=$((job_count + 1))
                    else
                        echo "K-mer counting (k=${i}, muts=${muts}) already completed"
                    fi
                done
            done
        fi

        # -------------------------------------------------------------------------
        # LONGEST K-MER PROCESSING
        # -------------------------------------------------------------------------

        # Submit longest k-mer processing job with dependency on k-mer counting completion
        # Uses bgadd job group to track when all k-mer jobs finish

        if [ "$job_count" -gt 0 ]; then
            echo "Submitting longest k-mer processing with dependency on ${job_count} k-mer jobs"
            bsub \
                -q "${queue_name}" \
                -J "longestKmer_${pair_name}.${overlap_type}" \
                -w "numdone($job_group, *)" \
                -R "rusage[mem=4GB]" \
                -oo "jobOutput/longestKmer_${pair_name}.${overlap_type}.out" \
                "${home_directory}/code/analysis/kmer/split_longest_kmer.sh ${home_directory} ${species} ${pair_output_directory} ${pair_name}.${overlap_type} ${queue_name} \
                && touch jobOutput/longestKmer_${pair_name}.${overlap_type}.done"
        elif [ "$job_count" -eq 0 ] && [ ! -f "jobOutput/longestKmer_${pair_name}.${overlap_type}.done" ]; then
            echo "All k-mer jobs completed, submitting longest k-mer processing without dependencies"
            bsub \
                -q "${queue_name}" \
                -J "longestKmer_${pair_name}.${overlap_type}" \
                -R "rusage[mem=4GB]" \
                -oo "jobOutput/longestKmer_${pair_name}.${overlap_type}.out" \
                "${home_directory}/code/analysis/kmer/split_longest_kmer.sh ${home_directory} ${species} ${pair_output_directory} ${pair_name}.${overlap_type} ${queue_name} \
                && touch jobOutput/longestKmer_${pair_name}.${overlap_type}.done"
        elif [ "$job_count" -eq 0 ] && [ -f "jobOutput/longestKmer_${pair_name}.${overlap_type}.done" ]; then
            echo "Longest k-mer processing for ${pair_name}.${overlap_type} has previously completed"
        fi
    else
        echo "No probe files found for ${probe_prefix}, skipping k-mer counting and longest k-mer processing"
    fi
done

echo "=============================================="
echo "Pair Module Processing Complete: ${pair_name}"
echo "=============================================="
