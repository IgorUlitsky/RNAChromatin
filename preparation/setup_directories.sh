#!/bin/bash
# =============================================================================
# Script: setup_directories.sh
# Description: Creates the complete directory structure required by the RNAChromatin
#              pipeline for one or more species. This script should be run once
#              during initial project setup, before any pipeline steps.
#
# Author: Micah Goldrich
# Date: 2026
#
# The directory structure is organized as:
#   {project_root}/
#   ├── input/                      - Configuration files (config.xlsx, srr_list.txt)
#   ├── commands/                   - Generated job submission tables (.tsv)
#   ├── figures/                    - for general figures not specific to a species
#   └── {species}/                  - Per-species data directories
#       ├── reads/                  - Raw FASTQ files from SRA
#       ├── alignment/              - Bowtie2 BAM files
#       ├── coverage/               - BigWig coverage tracks
#       ├── chr_count/              - Per-chromosome read count files
#       ├── auxiliary/              - Genome FASTA, chromosome sizes, etc.
#       ├── transcripts/            - Target transcript FASTA files
#       ├── probes/                 - Probe sequences and controls
#       │   └── blat/               - Probe BLAT alignment results
#       │       ├── blat_genome/
#       │       └── blat_transcript/
#       ├── jobs/                   - LSF job logs and .done markers
#       ├── peaks/                  - Peak calling and analysis results
#       │   ├── current/            - MACS2-called peaks
#       │   ├── published/          - Externally published peaks
#       │   ├── pairs/              - Even/odd probe overlap analysis
#       │   ├── subsample/          - Subsampled peak analysis
#       │   │   ├── sampling/           - subsampling read names for sampling
#       │   │   ├── reads/              - subsampling reads files
#       │   │   ├── alignment/          - subsampling alignment files
#       │   │   ├── chr_count/          - subsampled per-chromosome read counts
#       │   │   ├── coverage/           - subsampled BigWig coverage tracks
#       │   │   ├── peaks/              - subsampled peak files
#       │   │   └── jobOutput/          - subsampling job logs
#       │   └── common/             - Cross-study common peak analysis
#       │   │   ├── peakVSmerged/       - individual peak vs merged peaks
#       │   │   ├── peakVScommonPeaks/  - individual peak vs common peaks
#       │   │   ├── peakVSveryCommonPeaks/ - individual peak vs very common peaks
#       │   │   └── jobOutput/          - common peaks job logs
#       └── plots/                  - Analysis visualizations
#           ├── kmer/               - K-mer analysis plots and data
#           ├── kmer_read_position/ - K-mer positions relative to reads intersecting longest K-mer
#           ├── motif_across_transcripts/ - Motif position analysis
#           └── goi_hits_ratio/       - GOI kmer hits as a percent of total kmer hits
#
# Within each peak directory (current/, published/, pairs/), the following
# subdirectories are created:
#       ├── peaks/                  - Peak coordinate files (BED/narrowPeak)
#       ├── peaks_fasta/            - FASTA sequences extracted from peaks
#       ├── peaks_nuc/              - Nucleotide content (GC%) statistics
#       ├── top_peaks/              - Top-scoring peaks (for large datasets)
#       ├── top_peaks_fasta/        - FASTA of top peaks
#       ├── homer/                  - HOMER motif discovery results
#       ├── streme/                 - STREME motif discovery results
#       ├── fimo/                   - FIMO motif scanning results
#       │   ├── homer/
#       │   └── streme/
#       ├── kmer/                   - K-mer count matrices
#       ├── longest_kmer/           - Longest matching k-mer analysis
#       │   ├── bed/
#       │   ├── summary/
#       │   ├── positions/
#       │   └── intersecting_reads/ - Read intersection with k-mer positions
#       ├── analyze_overlaps/       - Overlap statistics (pairs only)
#       └── jobOutput/              - LSF job logs for this module
#
# Usage:
#   ./setup_directories.sh <project_root> <species_1> [species_2] [species_3] ...
#
# Arguments:
#   project_root - Project root directory (e.g., ~/chirp)
#   species_N    - One or more species names (e.g., human mouse)
#
# Example:
#   ./setup_directories.sh ~/chirp human mouse
#
# Dependencies: None (standard POSIX commands only)
# =============================================================================

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -lt 2 ]; then
    echo "Usage: $0 <project_root> <species_1> [species_2] ..."
    echo ""
    echo "Arguments:"
    echo "  project_root - Project root directory (e.g., ~/chirp)"
    echo "  species_N    - One or more species names (e.g., human mouse)"
    echo ""
    echo "Example:"
    echo "  $0 ~/chirp human mouse"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

project_root="$1"
shift
species_list=("$@")

# -----------------------------------------------------------------------------
# PROJECT-LEVEL DIRECTORIES
# -----------------------------------------------------------------------------

echo "=============================================="
echo "RNAChromatin Directory Setup"
echo "=============================================="
echo "Project root: ${project_root}"
echo "Species: ${species_list[*]}"
echo ""

echo "Creating project-level directories..."
mkdir -p "${project_root}/input"
mkdir -p "${project_root}/commands"
mkdir -p "${project_root}/figures"
# -----------------------------------------------------------------------------
# SPECIES-LEVEL DIRECTORIES
# -----------------------------------------------------------------------------

for species in "${species_list[@]}"; do
    echo "----------------------------------------------"
    echo "Creating directories for species: ${species}"
    echo "----------------------------------------------"

    species_root="${project_root}/${species}"

    # -------------------------------------------------------------------------
    # DATA PROCESSING DIRECTORIES
    # -------------------------------------------------------------------------

    # Raw reads and alignment
    mkdir -p "${species_root}/reads"
    mkdir -p "${species_root}/alignment"
    mkdir -p "${species_root}/coverage"
    mkdir -p "${species_root}/chr_count"

    # Reference files
    mkdir -p "${species_root}/auxiliary"
    mkdir -p "${species_root}/transcripts"

    # Probe sequences and BLAT results
    mkdir -p "${species_root}/probes/blat/blat_genome"
    mkdir -p "${species_root}/probes/blat/blat_transcript"

    # Job tracking
    mkdir -p "${species_root}/jobs"

    # -------------------------------------------------------------------------
    # PEAK DIRECTORIES
    # -------------------------------------------------------------------------

    # Create identical subdirectory structure for each peak processing pipeline
    for peak_dir in "current" "published" "pairs"; do
        peak_root="${species_root}/peaks/${peak_dir}"

        # Peak files and sequences
        mkdir -p "${peak_root}/peaks"
        mkdir -p "${peak_root}/peaks_fasta"
        mkdir -p "${peak_root}/peaks_nuc"
        mkdir -p "${peak_root}/top_peaks"
        mkdir -p "${peak_root}/top_peaks_fasta"

        # Motif discovery
        mkdir -p "${peak_root}/homer"
        mkdir -p "${peak_root}/streme"

        # Motif scanning
        mkdir -p "${peak_root}/fimo/homer"
        mkdir -p "${peak_root}/fimo/streme"

        # Longest k-mer analysis
        mkdir -p "${peak_root}/longest_kmer/bed"
        mkdir -p "${peak_root}/longest_kmer/summary"
        mkdir -p "${peak_root}/longest_kmer/positions"
        mkdir -p "${peak_root}/longest_kmer/intersecting_reads"
        mkdir -p "${peak_root}/longest_kmer/flanking_nonintersecting_reads/bed"
        mkdir -p "${peak_root}/longest_kmer/flanking_nonintersecting_reads/fasta"
        mkdir -p "${peak_root}/longest_kmer/flanking_nonintersecting_reads/reads"
        mkdir -p "${peak_root}/longest_kmer/flanking_nonintersecting_reads/summary"

        # Job output
        mkdir -p "${peak_root}/jobOutput"
    done

    # Pairs-specific: overlap analysis directory
    mkdir -p "${species_root}/peaks/pairs/analyze_overlaps"

    # Common peaks analysis
    mkdir -p "${species_root}/peaks/common/peakVSmerged"
    mkdir -p "${species_root}/peaks/common/peakVScommonPeaks"
    mkdir -p "${species_root}/peaks/common/peakVSveryCommonPeaks"
    mkdir -p "${species_root}/peaks/common/jobOutput"

    # subsample peaks analysis
    mkdir -p "${species_root}/peaks/subsample/alignment"
    mkdir -p "${species_root}/peaks/subsample/jobOutput"
    mkdir -p "${species_root}/peaks/subsample/peaks"
    mkdir -p "${species_root}/peaks/subsample/reads"
    mkdir -p "${species_root}/peaks/subsample/sampling"
    mkdir -p "${species_root}/peaks/subsample/coverage"
    mkdir -p "${species_root}/peaks/subsample/chr_count"

    # -------------------------------------------------------------------------
    # PLOT DIRECTORIES
    # -------------------------------------------------------------------------

    # K-mer analysis plots
    mkdir -p "${species_root}/plots/kmer/input"
    mkdir -p "${species_root}/plots/kmer/count"
    mkdir -p "${species_root}/plots/kmer/signal_background"
    mkdir -p "${species_root}/plots/kmer/jobs"

    # K-mer GOI hit analysis plots
    mkdir -p "${species_root}/plots/kmer/goi_hits_ratio/input"
    mkdir -p "${species_root}/plots/kmer/goi_hits_ratio/count"
    mkdir -p "${species_root}/plots/kmer/goi_hits_ratio/signal_background"
    mkdir -p "${species_root}/plots/kmer/goi_hits_ratio/jobs"

    # Read position plots
    mkdir -p "${species_root}/plots/kmer_read_position/intersecting"
    mkdir -p "${species_root}/plots/kmer_read_position/flanking"

    # Motif across transcript plots
    mkdir -p "${species_root}/plots/motif_across_transcripts/homer/data"
    mkdir -p "${species_root}/plots/motif_across_transcripts/streme/data"

    echo "  Directories created for: ${species}"
done

echo ""
echo "=============================================="
echo "Directory Setup Complete"
echo "=============================================="
echo ""
echo "Next steps:"
echo "  1. Place config.xlsx in ${project_root}/input/"
echo "  2. Place srr_list.txt in ${project_root}/input/"
echo "  3. Place genome FASTA files in {species}/auxiliary/"
echo "  4. Place txCoords12.bed in {species}/auxiliary/"
echo "  5. Run data_preparation.R to download reads and generate probes"
