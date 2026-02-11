#!/bin/bash
# =============================================================================
# Script: peak_processing_unified.sh
# Description: Unified peak processing for RNA-chromatin peaks - handles both
#              MACS2-called (current) peaks and externally published peaks.
#              Performs motif discovery, k-mer analysis, and longest k-mer
#              processing.
#
# Author: Micah Goldrich
# Date: 2026-02-03
#
# This script performs the following steps for each peak file:
#   1. Sort peaks by score and generate FASTA sequences
#   2. Calculate nucleotide content (GC%, etc.)
#   3. Run HOMER de novo motif discovery
#   4. Convert HOMER motifs to MEME format
#   5. Run STREME motif discovery
#   6. Run FIMO to scan motifs against target transcript
#   7. Count k-mers from probe sequences in peaks
#   8. Run longest k-mer processing (after k-mer counting completes)
#
# Usage:
#   ./peak_processing_unified.sh <root_directory> <peak_directory_name> <peak_name> \
#                                <peak_file_suffix> <genome_assembly> <probe_prefix> \
#                                <tx_name> <queue_name> [PUBLISHED] [RAP]
#
# Arguments:
#   root_directory      - Species directory (e.g., ${CHIRP_PROJECT_DIR}human)
#   peak_directory_name - Subdirectory under peaks/ (e.g., "current", "published")
#   peak_name           - Sample name (e.g., GSM4563972)
#   peak_file_suffix    - Peak file extension (e.g., _peaks.narrowPeak, .bed)
#   genome_assembly     - Genome assembly name (e.g., hg19, mm10)
#   probe_prefix        - Probe file prefix for k-mer counting (e.g., GSE148958)
#   tx_name             - Target transcript name for FIMO analysis
#   queue_name          - LSF queue name for job submission
#   PUBLISHED           - Optional: Set to "TRUE" for published peaks (use all peaks for motif discovery)
#   RAP                 - Optional: Set to "TRUE" for RAP-specific k-mer counting mode
#
# Behavior Differences:
#   PUBLISHED=FALSE (default): For MACS2-called peaks
#     - Large peak sets (>10K peaks): Uses top 10K peaks for motif discovery
#     - Peaks are sorted by score before processing
#
#   PUBLISHED=TRUE: For externally published peaks
#     - Uses ALL peaks for motif discovery regardless of count
#     - Trusts that published peaks are already quality-filtered
#
# Examples:
#   # Standard processing (MACS2 peaks)
#   ./peak_processing_unified.sh ~/chirp/human current GSM4563972 _peaks.narrowPeak hg19 GSE148958 NEAT1 ulitsky
#
#   # Published peaks processing
#   ./peak_processing_unified.sh ~/chirp/human published GSM4563972 .bed hg19 GSE148958 NEAT1 ulitsky TRUE
#
#   # RAP sample with MACS2 peaks
#   ./peak_processing_unified.sh ~/chirp/human current GSM123456 _peaks.narrowPeak hg19 GSE12345 XIST ulitsky FALSE TRUE
#
#   # Published RAP peaks
#   ./peak_processing_unified.sh ~/chirp/human published GSM123456 .bed hg19 GSE12345 XIST ulitsky TRUE TRUE
#
# Output:
#   peaks/              - Sorted peak files
#   peaks_fasta/        - FASTA sequences of peaks
#   peaks_nuc/          - Nucleotide content statistics
#   top_peaks/          - Top 10K peaks (for large non-published datasets)
#   top_peaks_fasta/    - FASTA of top peaks
#   homer/{sample}/     - HOMER motif results
#   streme/{sample}/    - STREME motif results
#   fimo/homer/         - FIMO results using HOMER motifs
#   fimo/streme/        - FIMO results using STREME motifs
#   kmer/               - K-mer count files
#   longest_kmer/       - Longest k-mer analysis results
#   jobOutput/          - LSF job logs and completion markers
#
# Dependencies:
#   - BEDTools 2.30.0
#   - HOMER 4.11
#   - MEME Suite 5.5.0 (STREME, FIMO)
#   - R 4.3.1 (for motif conversion and longest k-mer processing)
#   - Java (JRE) for k-mer counting
#   - Custom k-mer counting tool (configured in config/paths.sh)
# =============================================================================

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/paths.sh"

# Uncomment for debugging
# set -x

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -lt 8 ] || [ $# -gt 10 ]; then
    echo "Usage: $0 <root_directory> <peak_directory_name> <peak_name> <peak_file_suffix> <genome_assembly> <probe_prefix> <tx_name> <queue_name> [PUBLISHED] [RAP]"
    echo ""
    echo "Arguments:"
    echo "  root_directory      - Species directory (e.g., ~/chirp/human)"
    echo "  peak_directory_name - Subdirectory under peaks/ (current, published, etc.)"
    echo "  peak_name           - Sample name (e.g., GSM4563972)"
    echo "  peak_file_suffix    - Peak file extension (_peaks.narrowPeak, .bed)"
    echo "  genome_assembly     - Genome assembly (hg19, hg38, mm10)"
    echo "  probe_prefix        - GSE accession for probe files"
    echo "  tx_name             - Target transcript name"
    echo "  queue_name          - LSF queue name"
    echo "  PUBLISHED           - Optional: TRUE for published peaks (default: FALSE)"
    echo "  RAP                 - Optional: TRUE for RAP mode (default: FALSE)"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

# Command line arguments
root_directory="$1"
peak_directory_name="$2"
peak_name="$3"
peak_file_suffix="$4"
genome_assembly="$5"
probe_prefix="$6"
tx_name="$7"
queue_name="$8"
PUBLISHED="${9:-FALSE}"   # Default to FALSE (MACS2-called peaks)
RAP="${10:-FALSE}"        # Default to FALSE (standard mode)

# Derived paths
auxiliary_directory="$root_directory/auxiliary"
probe_directory="$root_directory/probes"
transcript_directory="$root_directory/transcripts"
kmer_directory="$root_directory/kmer"
home_directory=$(dirname "$root_directory")
species=$(basename "$root_directory")

# File paths for validation
genome_fa="${auxiliary_directory}/${genome_assembly}.fa"
peak_bed="peaks/${peak_name}${peak_file_suffix}"
transcript_fa="${root_directory}/transcripts/${tx_name}.fa"
motif2meme_script="${root_directory}/../code/analysis/other/movrs_motif_to_meme.R"

# Processing parameters
SPLIT_KMER_THRESHOLD=5000       # Threshold for split k-mer counting mode
TOP_PEAKS_THRESHOLD=10000       # Threshold for extracting top peaks (non-published only)

# -----------------------------------------------------------------------------
# INPUT VALIDATION
# -----------------------------------------------------------------------------

echo "=============================================="
echo "Peak Module Processing: ${peak_name}"
echo "=============================================="
echo "Mode: $([ "$PUBLISHED" == "TRUE" ] && echo "PUBLISHED PEAKS" || echo "MACS2-CALLED PEAKS")"
echo "RAP Mode: $RAP"
echo "Home directory: $home_directory"
echo "Species: $species"
echo "Auxiliary directory: $auxiliary_directory"

# Validate genome FASTA exists
if [ ! -f "$genome_fa" ]; then
    echo "ERROR: Genome FASTA file not found: $genome_fa"
    exit 1
fi

# Validate peak file exists (after cd to working directory)
cd "$root_directory/peaks/$peak_directory_name"
echo "Working directory: $(pwd)"

if [ ! -f "$peak_bed" ]; then
    echo "ERROR: Peak BED file not found: $peak_bed"
    exit 1
fi

# Validate probe directory exists
if [ ! -d "$probe_directory" ]; then
    echo "ERROR: Probe directory not found: $probe_directory"
    exit 1
fi

# Validate motif conversion script exists
if [ ! -f "$motif2meme_script" ]; then
    echo "ERROR: motif2meme R script not found: $motif2meme_script"
    exit 1
fi

# Transcript file is optional (needed for FIMO) - just warn if missing
if [ ! -f "$transcript_fa" ]; then
    echo "WARNING: Transcript FASTA not found: $transcript_fa"
    echo "         FIMO analysis will be skipped."
fi

# -----------------------------------------------------------------------------
# DIRECTORY SETUP
# -----------------------------------------------------------------------------

# Create output directories if they don't exist
# These directories store different stages of analysis output
mkdir -p peaks/              # Sorted peak files
mkdir -p peaks_fasta/        # FASTA sequences from peaks
mkdir -p peaks_nuc/          # Nucleotide content analysis
mkdir -p top_peaks/          # Top-scoring peaks (for large datasets)
mkdir -p top_peaks_fasta/    # FASTA of top peaks
mkdir -p homer/${peak_name}/ # HOMER motif results
mkdir -p streme/${peak_name}/ # STREME motif results
mkdir -p fimo/homer/         # FIMO results with HOMER motifs
mkdir -p fimo/streme/        # FIMO results with STREME motifs
mkdir -p kmer/               # K-mer count results
mkdir -p longest_kmer/       # Longest k-mer analysis results
mkdir -p jobOutput/          # LSF job logs and completion markers

# -----------------------------------------------------------------------------
# PEAK PROCESSING
# -----------------------------------------------------------------------------

# Load BEDTools for genomic operations
module load BEDTools/2.30.0-GCC-10.2.0

# Count peaks in input file
number_of_peaks=$(wc -l < "peaks/${peak_name}${peak_file_suffix}")
echo "Number of peaks: $number_of_peaks"

# Determine motif analysis input based on PUBLISHED flag and peak count
if [ "$PUBLISHED" == "TRUE" ]; then
    # PUBLISHED MODE: Use all peaks for motif analysis
    # Published peaks are trusted to be quality-filtered by original authors
    echo "Published peaks mode: using ALL peaks for motif analysis"

    # Generate FASTA for all peaks
    bedtools getfasta \
        -fi ${auxiliary_directory}/${genome_assembly}.fa \
        -bed peaks/${peak_name}${peak_file_suffix} \
        > peaks_fasta/${peak_name}.fa

    # Use all peaks for motif analysis
    streme_input="peaks_fasta/${peak_name}.fa"
    homer_input="peaks/${peak_name}${peak_file_suffix}"

else
    # MACS2-CALLED MODE: Filter large peak sets
    # For internally called peaks, use top 10K to focus on high-confidence peaks

    if [ "$number_of_peaks" -gt "$TOP_PEAKS_THRESHOLD" ]; then
        echo "Large peak set detected (>${TOP_PEAKS_THRESHOLD} peaks)"
        echo "Processing top ${TOP_PEAKS_THRESHOLD} peaks for motif analysis"

        # Extract top peaks by score (column 5 for narrowPeak format)
        sort -k5,5nr peaks/${peak_name}${peak_file_suffix} | head -n ${TOP_PEAKS_THRESHOLD} > top_peaks/${peak_name}_top.bed

        # Generate FASTA for top peaks (used for STREME)
        bedtools getfasta \
            -fi ${auxiliary_directory}/${genome_assembly}.fa \
            -bed top_peaks/${peak_name}_top.bed \
            > top_peaks_fasta/${peak_name}_top.fa

        # Generate FASTA for all peaks (used for k-mer counting)
        sort -k5,5nr peaks/${peak_name}${peak_file_suffix} | \
            bedtools getfasta \
                -fi ${auxiliary_directory}/${genome_assembly}.fa \
                -bed - \
                > peaks_fasta/${peak_name}.fa

        # Set inputs for motif analysis (use top peaks)
        streme_input="top_peaks_fasta/${peak_name}_top.fa"
        homer_input="top_peaks/${peak_name}_top.bed"

    else
        echo "Standard peak set (<=${TOP_PEAKS_THRESHOLD} peaks)"

        # Generate FASTA for all peaks
        sort -k5,5nr peaks/${peak_name}${peak_file_suffix} | \
            bedtools getfasta \
                -fi ${auxiliary_directory}/${genome_assembly}.fa \
                -bed - \
                > peaks_fasta/${peak_name}.fa

        # Use all peaks for motif analysis
        streme_input="peaks_fasta/${peak_name}.fa"
        homer_input="peaks/${peak_name}${peak_file_suffix}"
    fi
fi

echo "STREME input: $streme_input"
echo "HOMER input: $homer_input"

# -----------------------------------------------------------------------------
# NUCLEOTIDE CONTENT ANALYSIS
# -----------------------------------------------------------------------------

# Calculate nucleotide composition (GC content, etc.) for each peak
# bedtools nuc adds columns: %AT, %GC, #A, #C, #G, #T, #N, other bases, seq length
bedtools nuc \
    -fi ${auxiliary_directory}/${genome_assembly}.fa \
    -bed peaks/${peak_name}${peak_file_suffix} \
    > peaks_nuc/${peak_name}.nuc.sbed

# -----------------------------------------------------------------------------
# HOMER MOTIF DISCOVERY
# -----------------------------------------------------------------------------

# Load HOMER and R for motif analysis
module load Homer/4.11-foss-2019b
module load R/4.3.1-foss-2022b

# Run HOMER de novo motif discovery
# Parameters:
#   -len 8-15: Search for motifs of length 8 to 15 bp
#   -size 200: Use 200bp window centered on peaks
#   -p 4: Use 4 threads
if [ ! -f "jobOutput/homerPeaks_${peak_name}.done" ]; then
    homer_job_ID=$(bsub \
        -J "homerPeaks_${peak_name}" \
        -R "rusage[mem=12GB]" \
        -oo "jobOutput/homerPeaks_${peak_name}.out" \
        -q "${queue_name}" \
        "findMotifsGenome.pl ${homer_input} ${auxiliary_directory}/${genome_assembly}.fa homer/${peak_name}/ \
        -len 8,9,10,11,12,13,14,15 \
        -size 200 \
        -p 4 \
        && touch jobOutput/homerPeaks_${peak_name}.done" | \
        awk -F'[<>]' '{print $2}')

    echo "HOMER job ID: ${homer_job_ID}"
else
    echo "HOMER job previously completed, skipping"
fi

# -----------------------------------------------------------------------------
# HOMER TO MEME FORMAT CONVERSION
# -----------------------------------------------------------------------------

# Convert HOMER motifs to MEME format for downstream FIMO analysis
# This step depends on HOMER completion
if [ ! -f "jobOutput/motif2meme_${peak_name}.done" ]; then
    if [ -n "${homer_job_ID}" ]; then
        # Submit with dependency on HOMER job
        motif2meme_job_ID=$(bsub \
            -w "done(${homer_job_ID})" \
            -J "motif2meme_${peak_name}" \
            -R "rusage[mem=2GB]" \
            -oo "jobOutput/motif2meme_${peak_name}.out" \
            -q "${queue_name}" \
            "Rscript ${root_directory}/../code/analysis/other/movrs_motif_to_meme.R homer/${peak_name}/homerMotifs.all.motifs homer/${peak_name}/homerMotifs.all.motifs.txt \
            && touch jobOutput/motif2meme_${peak_name}.done" | \
            awk -F'[<>]' '{print $2}')
    else
        # Submit without dependency (HOMER already done)
        motif2meme_job_ID=$(bsub \
            -J "motif2meme_${peak_name}" \
            -R "rusage[mem=2GB]" \
            -oo "jobOutput/motif2meme_${peak_name}.out" \
            -q "${queue_name}" \
            "Rscript ${root_directory}/../code/analysis/other/movrs_motif_to_meme.R homer/${peak_name}/homerMotifs.all.motifs homer/${peak_name}/homerMotifs.all.motifs.txt \
            && touch jobOutput/motif2meme_${peak_name}.done" | \
            awk -F'[<>]' '{print $2}')
    fi
    echo "motif2meme job ID: ${motif2meme_job_ID}"
else
    echo "motif2meme job previously completed, skipping"
fi

# -----------------------------------------------------------------------------
# STREME MOTIF DISCOVERY
# -----------------------------------------------------------------------------

# Load MEME Suite for STREME and FIMO
module load MEME/5.5.0-GCC-10.3.0

# Run STREME for discriminative motif discovery
# STREME finds motifs enriched in peaks vs shuffled sequences
if [ ! -f "jobOutput/stremePeaks_${peak_name}.done" ]; then
    streme_job_ID=$(bsub \
        -J "stremePeaks_${peak_name}" \
        -R "rusage[mem=25GB]" \
        -oo "jobOutput/stremePeaks_${peak_name}.out" \
        -q "${queue_name}" \
        "streme --p ${streme_input} --oc streme/${peak_name}/ \
        && touch jobOutput/stremePeaks_${peak_name}.done" | \
        awk -F'[<>]' '{print $2}')

    echo "STREME job ID: ${streme_job_ID}"
else
    echo "STREME job previously completed, skipping"
fi

# -----------------------------------------------------------------------------
# FIMO MOTIF SCANNING
# -----------------------------------------------------------------------------

# Run FIMO to scan discovered motifs against target transcript sequence
# This identifies where the motifs occur in the target RNA
if [ -f "${root_directory}/transcripts/${tx_name}.fa" ]; then
    echo "Transcript FASTA found, running FIMO analysis"

    # FIMO with STREME motifs
    if [ ! -z "${streme_job_ID}" ]; then
        echo "Submitting FIMO-STREME job with dependency"
        bsub \
            -J "fimoStreme_${peak_name}" \
            -w "done(${streme_job_ID})" \
            -R "rusage[mem=0.5GB]" \
            -oo "jobOutput/fimoStreme_${peak_name}.out" \
            -q "${queue_name}" \
            "fimo --oc fimo/streme/${peak_name}/ --verbosity 1 --thresh 1.0E-4 streme/${peak_name}/streme.html ${root_directory}/transcripts/${tx_name}.fa \
            && touch jobOutput/fimoStreme_${peak_name}.done"
    else
        echo "Submitting FIMO-STREME job (STREME already completed)"
        bsub \
            -J "fimoStreme_${peak_name}" \
            -R "rusage[mem=0.5GB]" \
            -oo "jobOutput/fimoStreme_${peak_name}.out" \
            -q "${queue_name}" \
            "fimo --oc fimo/streme/${peak_name}/ --verbosity 1 --thresh 1.0E-4 streme/${peak_name}/streme.html ${root_directory}/transcripts/${tx_name}.fa \
            && touch jobOutput/fimoStreme_${peak_name}.done"
    fi

    # FIMO with HOMER motifs (requires motif2meme conversion)
    if [ ! -z "${homer_job_ID}" ]; then
        echo "Submitting FIMO-HOMER job with dependency"
        bsub \
            -J "fimoHomer_${peak_name}" \
            -w "done(${motif2meme_job_ID})" \
            -R "rusage[mem=0.5GB]" \
            -oo "jobOutput/fimoHomer_${peak_name}.out" \
            -q "${queue_name}" \
            "fimo --oc fimo/homer/${peak_name}/ --verbosity 1 --thresh 1.0E-4 homer/${peak_name}/homerMotifs.all.motifs.txt ${root_directory}/transcripts/${tx_name}.fa \
            && touch jobOutput/fimoHomer_${peak_name}.done"
    else
        echo "Submitting FIMO-HOMER job (HOMER already completed)"
        bsub \
            -J "fimoHomer_${peak_name}" \
            -R "rusage[mem=0.5GB]" \
            -oo "jobOutput/fimoHomer_${peak_name}.out" \
            -q "${queue_name}" \
            "fimo --oc fimo/homer/${peak_name}/ --verbosity 1 --thresh 1.0E-4 homer/${peak_name}/homerMotifs.all.motifs.txt ${root_directory}/transcripts/${tx_name}.fa \
            && touch jobOutput/fimoHomer_${peak_name}.done"
    fi
else
    echo "Transcript FASTA not found, skipping FIMO analysis"
fi

# -----------------------------------------------------------------------------
# K-MER COUNTING
# -----------------------------------------------------------------------------

# Set up k-mer counting command (from config/paths.sh)
# RAP mode uses different parameters for the k-mer counter
if [ "$RAP" == "TRUE" ]; then
    kmer_count="$KMER_COUNT_TOOL_RAP"
    echo "Using RAP mode for k-mer counting"
else
    kmer_count="$KMER_COUNT_TOOL"
fi

# Find probe FASTA files matching the probe prefix (excluding shuffled versions)
probe_filenames=$(ls ${probe_directory}/${probe_prefix}.*.fa 2>/dev/null | grep -v shuffle)

# Skip k-mer counting if no probe files found
if [ -n "$probe_filenames" ]; then
    # Load Java for k-mer counting tool
    module load jre

    # Create a unique job group for tracking k-mer jobs
    job_group="/countKmers_${peak_name}_$(date +%s)"
    bgadd -L 100 $job_group
    echo "Created job group: $job_group"

    # Track whether any jobs have been submitted
    job_count=0

    # Determine if we need split mode based on peak count
    if [ "$number_of_peaks" -gt "$SPLIT_KMER_THRESHOLD" ]; then
        echo "Large peak set (>${SPLIT_KMER_THRESHOLD} peaks): running k-mer counting in split mode"
        echo "Peaks will be processed in chunks of 5000"

        # Loop over mutation tolerance (0 = exact match, 1 = allow 1 mismatch)
        for muts in {0..1}; do
            # Loop over k-mer lengths (7 to 20 bp)
            for i in {7..20}; do
                if [ ! -f "jobOutput/countKmers_${peak_name}.${muts}.$i.done" ]; then
                    # Submit split k-mer counting job
                    # split_kmer_count.sh handles chunking and merging results
                    bsub \
                        -q "${queue_name}" \
                        -J "countKmers_${peak_name}.${muts}.$i" \
                        -g $job_group \
                        -R "rusage[mem=2GB]" \
                        -oo "jobOutput/countKmers_${peak_name}.${muts}.$i.out" \
                        "${home_directory}/code/analysis/kmer/split_kmer_count.sh ${root_directory} ${peak_name} ${probe_prefix} ${peak_directory_name} ${queue_name} 5000 ${i} ${muts} 10"
                    job_count=$((job_count + 1))
                else
                    echo "K-mer counting (k=${i}, muts=${muts}) already completed for ${peak_name}"
                fi
            done
        done
    else
        # Standard mode: count all k-mers in single job
        echo "Standard mode (${number_of_peaks} peaks): running k-mer counting on full peak set"

        # Format probe files for k-mer counter
        # Input format: comma-separated list of FASTA files
        probe_files=$(echo "$probe_filenames" | paste -sd ",")
        echo "Probe files: $probe_files"

        # Extract probe names from filenames (format: PREFIX.TARGET.LEVEL.probes.fa)
        probe_names=$(echo "$probe_filenames" | sed -n 's/.*\.\(.*\)\.\(.*\)\.probes\.fa/\1.\2/p' | paste -sd ",")
        echo "Probe names: $probe_names"

        # Loop over mutation tolerance and k-mer lengths
        for muts in {0..1}; do
            for i in {7..20}; do
                if [ ! -f "jobOutput/countKmers_${peak_name}.${muts}.$i.done" ]; then
                    # Submit k-mer counting job
                    # Parameters: probe_files probe_names peaks_fasta k_min k_max mutations shuffles output_prefix
                    bsub \
                        -q "${queue_name}" \
                        -J "countKmers_${peak_name}.${muts}.$i" \
                        -g $job_group \
                        -R "rusage[mem=55GB]" \
                        -oo "jobOutput/countKmers_${peak_name}.${muts}.$i.out" \
                        "${kmer_count} ${probe_files} ${probe_names} peaks_fasta/${peak_name}.fa $i $i ${muts} 10 kmer/${peak_name} \
                        && touch jobOutput/countKmers_${peak_name}.${muts}.$i.done"
                    job_count=$((job_count + 1))
                else
                    echo "K-mer counting (k=${i}, muts=${muts}) already completed for ${peak_name}"
                fi
            done
        done
    fi

    # -----------------------------------------------------------------------------
    # LONGEST K-MER PROCESSING
    # -----------------------------------------------------------------------------

    # Submit longest k-mer processing job with dependency on k-mer counting completion
    # Uses bgadd job group to track when all k-mer jobs finish

    if [ "$job_count" -gt 0 ]; then
        echo "Submitting longest k-mer processing with dependency on ${job_count} k-mer jobs"
        bsub \
            -q "${queue_name}" \
            -J "longestKmer_${peak_name}" \
            -w "numdone($job_group, *)" \
            -R "rusage[mem=4GB]" \
            -oo "jobOutput/longestKmer_${peak_name}.out" \
            "${home_directory}/code/analysis/kmer/split_longest_kmer.sh ${home_directory} ${species} ${peak_directory_name} ${peak_name} ${queue_name} \
            && touch jobOutput/longestKmer_${peak_name}.done"
    elif [ "$job_count" -eq 0 ] && [ ! -f "jobOutput/longestKmer_${peak_name}.done" ]; then
        echo "All k-mer jobs completed, submitting longest k-mer processing without dependencies"
        bsub \
            -q "${queue_name}" \
            -J "longestKmer_${peak_name}" \
            -R "rusage[mem=4GB]" \
            -oo "jobOutput/longestKmer_${peak_name}.out" \
            "${home_directory}/code/analysis/kmer/split_longest_kmer.sh ${home_directory} ${species} ${peak_directory_name} ${peak_name} ${queue_name} \
            && touch jobOutput/longestKmer_${peak_name}.done"
    elif [ "$job_count" -eq 0 ] && [ -f "jobOutput/longestKmer_${peak_name}.done" ]; then
        echo "Longest k-mer processing for ${peak_name} has previously completed"
    fi
else
    echo "No probe files found for prefix '${probe_prefix}', skipping k-mer counting and longest k-mer processing"
fi

echo "=============================================="
echo "Peak Module Processing Complete: ${peak_name}"
echo "=============================================="
echo "Summary:"
echo "  - Mode: $([ "$PUBLISHED" == "TRUE" ] && echo "PUBLISHED" || echo "MACS2-CALLED")"
echo "  - RAP: $RAP"
echo "  - Peaks processed: $number_of_peaks"
echo "  - K-mer jobs submitted: ${job_count:-0}"
echo "=============================================="
