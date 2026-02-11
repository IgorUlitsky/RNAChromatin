#!/bin/bash
# =============================================================================
# Script: shuffle_probes_positional.sh
# Description: Generates positionally-shuffled probe control sequences for RAP
#              experiments. Unlike dinucleotide shuffling (which shuffles each
#              probe independently), this approach:
#              1. Shuffles the entire target transcript sequence (10 times)
#              2. Aligns probes to the original transcript using BLAT
#              3. Extracts sequences from the shuffled transcripts at the same
#                 positions where the probes originally mapped
#              This preserves probe positions relative to the transcript while
#              randomizing the underlying sequence.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage:
#   bash shuffle_probes_positional.sh <transcript_fasta> <probe_fasta> [-f|--force]
#
# Arguments:
#   transcript_fasta - Path to target transcript FASTA file (e.g., Xist.fa)
#   probe_fasta      - Path to probe FASTA file (e.g., GSE137305.Xist.single.probes.fa)
#   -f | --force     - Optional: force re-shuffling even if output files exist
#
# Input Files:
#   - Transcript FASTA: {species}/transcripts/{transcript}.fa
#   - Probe FASTA: {species}/probes/{gse}.{target}.{level}.probes.fa
#
# Output Files:
#   - Shuffled transcripts: {transcript}.shuffle.{1-10}.fa (next to transcript FASTA)
#   - Shuffled probes: {probe_prefix}.shuffle.{1-10}.fa (next to probe FASTA)
#   - Merged BED: {probe_prefix}.merged.bed (probe alignment coordinates)
#
# Dependencies: BLAT, BEDTools, bedops (psl2bed), and a Java-based shuffling tool
# =============================================================================

set -euo pipefail

# -----------------------------------------------------------------------------
# 1. ARGUMENT VALIDATION AND ENVIRONMENT SETUP
# -----------------------------------------------------------------------------

if [ $# -lt 2 ]; then
    echo "Usage: $0 <transcript_fasta> <probe_fasta> [-f | --force]"
    exit 1
fi

transcript_fasta="$1"
probe_fasta="$2"

force_shuffle=0
if [ "${3:-}" == "-f" ] || [ "${3:-}" == "--force" ]; then
    force_shuffle=1
fi

module load Java/21.0.2
module load BEDTools/2.30.0-GCC-10.2.0
module load bedops/2.4.41
module load BLAT/3.7-GCC-11.3.0

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../config/paths.sh"

# Path to custom overlap analysis tool (from config/paths.sh)
shuffle_sequences="$SHUFFLE_SEQUENCES_TOOL"

# -----------------------------------------------------------------------------
# 2. DEFINE OUTPUT FILENAMES
# -----------------------------------------------------------------------------

psl_output="${probe_fasta%.fa}.psl"
bed_output="${probe_fasta%.fa}.bed"
sorted_bed_output="${probe_fasta%.fa}.sorted.bed"
filtered_bed_output="${probe_fasta%.fa}.filtered.bed"
merged_bed_output="${probe_fasta%.fa}.merged.bed"

# -----------------------------------------------------------------------------
# 3. SHUFFLE TRANSCRIPT SEQUENCES
# -----------------------------------------------------------------------------

echo "Starting transcript shuffling..."
for i in {1..10}; do
    transcript_shuffle="${transcript_fasta%.fa}.shuffle.${i}.fa"

    if [[ ! -f "$transcript_shuffle" ]] || [ "$force_shuffle" -eq 1 ]; then
        echo "Creating shuffled transcript file: $transcript_shuffle"
        $shuffle_sequences "$transcript_fasta" "$transcript_shuffle" REGULAR_SHUFFLE
    else
        echo "Shuffled transcript file $transcript_shuffle already exists, skipping..."
    fi
done
echo "Transcript shuffling complete."

# -----------------------------------------------------------------------------
# 4. ALIGN PROBES TO TRANSCRIPT WITH BLAT
# -----------------------------------------------------------------------------

echo "Running BLAT..."
blat -stepSize=5 -repMatch=2253 -minScore=20 -minIdentity=0 "$transcript_fasta" "$probe_fasta" "$psl_output"

echo "Converting PSL to BED..."
psl2bed < "$psl_output" > "$bed_output"

echo "Sorting BED file..."
bedtools sort -i "$bed_output" > "$sorted_bed_output"

# -----------------------------------------------------------------------------
# 5. FILTER FOR BEST PROBE ALIGNMENTS
# -----------------------------------------------------------------------------

# Keep only best match per probe query: highest score, fewest blocks, fewest mismatches
awk '
{
    key = $4;  # Query name (4th column)

    if (key != prev) {
        for (i in best_hits) print best_hits[i];
        delete best_hits;
        best_match = $5;
        best_blocks = $18;
        best_mismatches = $8;
        best_hits[0] = $0;
        count = 1;
    } else {
        if ($5 > best_match) {
            delete best_hits;
            best_match = $5;
            best_blocks = $18;
            best_mismatches = $8;
            best_hits[0] = $0;
            count = 1;
        } else if ($5 == best_match) {
            if ($18 < best_blocks) {
                delete best_hits;
                best_blocks = $18;
                best_mismatches = $8;
                best_hits[0] = $0;
                count = 1;
            } else if ($18 == best_blocks) {
                if ($8 < best_mismatches) {
                    delete best_hits;
                    best_mismatches = $8;
                    best_hits[0] = $0;
                    count = 1;
                } else if ($8 == best_mismatches) {
                    best_hits[count++] = $0;
                }
            }
        }
    }

    prev = key;
}
END {
    for (i in best_hits) print best_hits[i];
}' "$sorted_bed_output" > "$filtered_bed_output"

# -----------------------------------------------------------------------------
# 6. EXTRACT SHUFFLED PROBES AT ORIGINAL POSITIONS
# -----------------------------------------------------------------------------

for i in {1..10}; do
    transcript_shuffle="${transcript_fasta%.fa}.shuffle.${i}.fa"
    probe_shuffle="${probe_fasta%.fa}.shuffle.${i}.fa"

    if [[ ! -f "$probe_shuffle" ]] || [ "$force_shuffle" -eq 1 ]; then
        echo "Creating shuffled probe file: $probe_shuffle"
        bedtools getfasta -nameOnly -fi "$transcript_shuffle" -bed "$sorted_bed_output" -fo "$probe_shuffle"
    else
        echo "Shuffled probe file $probe_shuffle already exists, skipping..."
    fi
done

# -----------------------------------------------------------------------------
# 7. CLEANUP
# -----------------------------------------------------------------------------

echo "Merging BED file..."
bedtools merge -i "$filtered_bed_output" > "$merged_bed_output"

echo "Removing intermediate files..."
rm -f "$psl_output" "$bed_output" "$sorted_bed_output" "$filtered_bed_output"

echo "Processing complete!"
