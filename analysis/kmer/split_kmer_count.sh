#!/bin/bash
# =============================================================================
# Script: split_kmer_count.sh
# Description: Splits large peak FASTA files and counts k-mers in parallel.
#              Used for peak sets larger than 5000 peaks to manage memory.
#
# Author: Micah Goldrich
# Date: 2026
#
# Usage:
#   ./split_kmer_count.sh <root_directory> <peak_name> <probe_prefix> \
#                         <peak_directory_name> <queue_name> <split_size> \
#                         <kmer_length> <muts> <number_shuffled_probes> [RAP]
#
# Arguments:
#   root_directory        - Species directory (e.g., ~/chirp/human)
#   peak_name             - Sample name (e.g., GSM4563972)
#   probe_prefix          - Probe file prefix (e.g., GSE148958)
#   peak_directory_name   - Subdirectory under peaks/ (e.g., current, published)
#   queue_name            - LSF queue name
#   split_size            - Number of sequences per split (e.g., 5000)
#   kmer_length           - K-mer length to count (e.g., 7-20)
#   muts                  - Mutation tolerance (0 or 1)
#   number_shuffled_probes - Number of shuffled probe controls (e.g., 10)
#   RAP                   - Optional: TRUE for RAP mode
#
# Output:
#   kmer/{peak_name}.kcounts.{k}.txt     - K-mer count tables
#   kmer/{peak_name}.kall.{k}.txt        - All k-mers found
#   kmer/{peak_name}.queryHits.*.txt     - Probe-specific hit counts
#
# Dependencies: SeqKit, Java, custom k-mer counting tool (from config/paths.sh)
# =============================================================================

# Source configuration file for external tool paths
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
source "${SCRIPT_DIR}/../../config/paths.sh"

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ $# -lt 9 ] || [ $# -gt 10 ]; then
    echo "Usage: $0 <root_directory> <peak_name> <probe_prefix> <peak_directory_name> <queue_name> <split_size> <kmer_length> <muts> <number_shuffled_probes> [RAP]"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

root_directory="$1"
peak_name="$2"
probe_prefix="$3"
peak_directory_name="$4"
queue_name="$5"
split_size="$6"
kmer_length="$7"
muts="$8"
number_shuffled_probes="$9"
RAP="${10:-FALSE}"

# Derived paths
probe_directory="$root_directory/probes"
peak_directory="$root_directory/peaks/$peak_directory_name"

# Set muts_name suffix for filenames
muts_name=""
if [ "$muts" -ne 0 ]; then
    muts_name=".${muts}muts"
fi

# -----------------------------------------------------------------------------
# DIRECTORY SETUP
# -----------------------------------------------------------------------------

cd "$peak_directory"
echo "Current directory: $(pwd)"
mkdir -p "jobOutput" "split_fasta" "split_kmer" "kmer"

# Clean up files from previous runs
# NOTE: Patterns must be specific to this kmer_length to avoid colliding with
# concurrently running instances (e.g., k=8 cleanup must not match k=18 files)
rm -f split_kmer/${peak_name}.part_*.kcounts.${kmer_length}${muts_name}.txt \
      split_kmer/${peak_name}.part_*.kall.${kmer_length}${muts_name}.txt \
      split_kmer/${peak_name}.part_*.queryHits.*.${kmer_length}${muts_name}.txt \
      split_fasta/${peak_name}.${kmer_length}.${muts}/${peak_name}.part_* \
      merge_kall_${peak_name}.${kmer_length}${muts_name}.sh \
      merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh \
      merge_queryHits.${peak_name}.*.${kmer_length}${muts_name}.sh \
      split_kmer/countKmers_${peak_name}.part_*.${muts}.${kmer_length}.out \
      split_kmer/countKmers_${peak_name}.part_*.${muts}.${kmer_length}.done

# -----------------------------------------------------------------------------
# SPLIT FASTA FILE
# -----------------------------------------------------------------------------

module load SeqKit/2.3.1
seqkit split2 -f -s $split_size peaks_fasta/${peak_name}.fa -O split_fasta/${peak_name}.${kmer_length}.${muts}/

# -----------------------------------------------------------------------------
# K-MER COUNTING (PARALLEL)
# -----------------------------------------------------------------------------

# Select k-mer counting tool based on RAP mode
if [ "$RAP" == "TRUE" ]; then
    kmer_count="$KMER_COUNT_TOOL_RAP"
else
    kmer_count="$KMER_COUNT_TOOL"
fi

probe_filenames=$(ls ${probe_directory}/${probe_prefix}.*.fa | grep -v shuffle)

if [ -z "$probe_filenames" ]; then
    echo "Probes for this sample are not listed"
    exit 1
fi

# Create job group for k-mer counting jobs
count_job_group="/countKmers_${peak_name}.${kmer_length}.${muts}_$(date +%s)"
bgadd -L 200 $count_job_group
echo "Created counting job group: $count_job_group"

probe_files=$(echo "$probe_filenames" | paste -sd ",")
probe_names=$(echo "$probe_filenames" | sed -n 's/.*\.\(.*\)\.\(.*\)\.probes\.fa/\1.\2/p' | paste -sd ",")
echo "probe_files: $probe_files"
echo "probe_names: $probe_names"

module load Java/11.0.20

# Submit k-mer counting jobs for each split file
for split_file in split_fasta/${peak_name}.${kmer_length}.${muts}/${peak_name}.part_*; do
    split_name=$(basename -s '.fa' "$split_file")
    bsub -q "${queue_name}" \
        -g $count_job_group \
        -J "countKmers_${split_name}.${muts}.${kmer_length}" \
        -R "rusage[mem=20GB]" \
        -oo "split_kmer/countKmers_${split_name}.${muts}.${kmer_length}.out" \
        "module load Java/11.0.20 && ${kmer_count} ${probe_files} ${probe_names} ${split_file} ${kmer_length} ${kmer_length} ${muts} ${number_shuffled_probes} split_kmer/${split_name} && touch split_kmer/countKmers_${split_name}.${muts}.${kmer_length}.done"
done

echo "Waiting for all k-mer counting jobs to complete..."
bwait -w "numdone($count_job_group, *)"
echo "All k-mer counting jobs completed!"

# -----------------------------------------------------------------------------
# CREATE MERGE SCRIPTS
# -----------------------------------------------------------------------------

# Merge script for kall files
cat > merge_kall_${peak_name}.${kmer_length}${muts_name}.sh << 'KALL_EOF'
#!/bin/bash
cat split_kmer/${peak_name}.part_*kall*.${kmer_length}${muts_name}.txt | sort -k1,1 | awk 'BEGIN { OFS="\t" } {
    count[$1] += $2;
} END {
    for (kmer in count) {
        print kmer, count[kmer];
    }
}' | sort -k1,1 > kmer/${peak_name}.kall.${kmer_length}${muts_name}.txt
KALL_EOF
# Replace variables in the script
sed -i "s/\${peak_name}/${peak_name}/g; s/\${kmer_length}/${kmer_length}/g; s/\${muts_name}/${muts_name}/g" merge_kall_${peak_name}.${kmer_length}${muts_name}.sh
chmod +x merge_kall_${peak_name}.${kmer_length}${muts_name}.sh

# Merge script for kcounts files
cat > merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh << 'KCOUNTS_EOF'
#!/bin/bash
ls split_kmer/${peak_name}.part_*.kcounts.${kmer_length}${muts_name}.txt | while read p; do
  cat ${p} | head -n 1 > kmer/${peak_name}.kcounts.${kmer_length}${muts_name}.txt
  break
done
ls split_kmer/${peak_name}.part_*.kcounts.${kmer_length}${muts_name}.txt | while read p; do
  cat ${p} | tail -n +2 >> kmer/${peak_name}.kcounts.${kmer_length}${muts_name}.txt
done
KCOUNTS_EOF
sed -i "s/\${peak_name}/${peak_name}/g; s/\${kmer_length}/${kmer_length}/g; s/\${muts_name}/${muts_name}/g" merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh
chmod +x merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh

# -----------------------------------------------------------------------------
# MERGE JOBS (PARALLEL)
# -----------------------------------------------------------------------------

# Create job group for merge jobs
merge_job_group="/mergeKmers_${peak_name}.${kmer_length}.${muts}_$(date +%s)"
bgadd -L 200 $merge_job_group
echo "Created merge job group: $merge_job_group"

# Submit merge jobs for each probe
IFS=',' read -r -a probe_names_array <<< "$probe_names"
for probe_name in "${probe_names_array[@]}"; do
    # Create merge script for this probe
    cat > merge_queryHits.${peak_name}.${probe_name}.${kmer_length}${muts_name}.sh << QUERY_EOF
#!/bin/bash
# Print the header from the first file
ls split_kmer/${peak_name}.part_*.queryHits.${probe_name}.${kmer_length}${muts_name}.txt | while read p; do
  head -n 1 \${p} > kmer/${peak_name}.queryHits.${probe_name}.${kmer_length}${muts_name}.txt
  break
done
# Process the rest of the files to sum the third column
tail -q -n +2 split_kmer/${peak_name}.part_*.queryHits.${probe_name}.${kmer_length}${muts_name}.txt | awk 'BEGIN { OFS="\t" }
{
    count[\$1] += \$3;
    rest[\$1] = \$2;
} END {
    for (key in count) {
        print key, rest[key], count[key];
    }
}' | sort -k1,1V >> kmer/${peak_name}.queryHits.${probe_name}.${kmer_length}${muts_name}.txt
QUERY_EOF
    chmod +x merge_queryHits.${peak_name}.${probe_name}.${kmer_length}${muts_name}.sh

    # Submit merge job
    bsub -q "${queue_name}" \
        -g $merge_job_group \
        -J "merge_queryHits.${peak_name}.${probe_name}.${kmer_length}${muts_name}" \
        -R "rusage[mem=1GB]" \
        -oo "split_kmer/merge_queryHits.${peak_name}.${probe_name}.${kmer_length}${muts_name}.out" \
        ./merge_queryHits.${peak_name}.${probe_name}.${kmer_length}${muts_name}.sh

    # Handle shuffled probe names
    for ((shuffle=1; shuffle<=number_shuffled_probes; shuffle++)); do
        cat > merge_queryHits.${peak_name}.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.sh << SHUFFLE_EOF
#!/bin/bash
ls split_kmer/${peak_name}.part_*.queryHits.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.txt | while read p; do
  head -n 1 \${p} > kmer/${peak_name}.queryHits.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.txt
  break
done
tail -q -n +2 split_kmer/${peak_name}.part_*.queryHits.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.txt | awk 'BEGIN { OFS="\t" }
{
    count[\$1] += \$3;
    rest[\$1] = \$2;
} END {
    for (key in count) {
        print key, rest[key], count[key];
    }
}' | sort -k1,1V >> kmer/${peak_name}.queryHits.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.txt
SHUFFLE_EOF
        chmod +x merge_queryHits.${peak_name}.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.sh

        bsub -q "${queue_name}" \
            -g $merge_job_group \
            -J "merge_queryHits.${peak_name}.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}" \
            -R "rusage[mem=1GB]" \
            -oo "split_kmer/merge_queryHits.${peak_name}.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.out" \
            ./merge_queryHits.${peak_name}.${probe_name}.shuffle.${shuffle}.${kmer_length}${muts_name}.sh
    done
done

# Submit kall and kcounts merge jobs
bsub -q "${queue_name}" \
    -g $merge_job_group \
    -J "merge_kall_${peak_name}.${kmer_length}${muts_name}" \
    -R "rusage[mem=10GB]" \
    -oo "split_kmer/merge_kall_${peak_name}.${kmer_length}${muts_name}.out" \
    ./merge_kall_${peak_name}.${kmer_length}${muts_name}.sh

bsub -q "${queue_name}" \
    -g $merge_job_group \
    -J "merge_kcounts_${peak_name}.${kmer_length}${muts_name}" \
    -R "rusage[mem=10GB]" \
    -oo "split_kmer/merge_kcounts_${peak_name}.${kmer_length}${muts_name}.out" \
    ./merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh

echo "Waiting for all merge jobs to complete..."
bwait -w "numdone($merge_job_group, *)"
echo "All merge jobs completed!"

# -----------------------------------------------------------------------------
# CLEANUP
# -----------------------------------------------------------------------------

echo "Cleaning up split files..."
rm -f split_kmer/${peak_name}.part_*.kcounts.${kmer_length}${muts_name}.txt \
      split_kmer/${peak_name}.part_*.kall.${kmer_length}${muts_name}.txt \
      split_kmer/${peak_name}.part_*.queryHits.*.${kmer_length}${muts_name}.txt \
      split_fasta/${peak_name}.${kmer_length}.${muts}/${peak_name}.part_* \
      merge_kall_${peak_name}.${kmer_length}${muts_name}.sh \
      merge_kcounts_${peak_name}.${kmer_length}${muts_name}.sh \
      merge_queryHits.${peak_name}.*.${kmer_length}${muts_name}.sh \
      split_kmer/countKmers_${peak_name}.part_*.${muts}.${kmer_length}.out \
      split_kmer/countKmers_${peak_name}.part_*.${muts}.${kmer_length}.done \
      split_kmer/merge_*.${peak_name}.*.${kmer_length}${muts_name}.out

rmdir split_fasta/${peak_name}.${kmer_length}.${muts}/ 2>/dev/null || true

# Mark completion
touch jobOutput/countKmers_${peak_name}.${muts}.${kmer_length}.done

echo "=============================================="
echo "K-mer counting complete: ${peak_name}"
echo "  k=${kmer_length}, muts=${muts}"
echo "=============================================="
