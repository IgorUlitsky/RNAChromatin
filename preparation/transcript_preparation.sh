#!/bin/bash

if [ $# -ne 2 ]; then
    echo "Usage: $0 <root_directory> <genome_assembly>"
    exit 1
fi

root_directory="$1"
genome_assembly="$2"
auxiliary_directory="$root_directory/auxiliary"

transcript_directory="$root_directory/transcripts"
mkdir -p ${transcript_directory}

module load kentUtils BEDTools

# 1. Generate fasta file
bedtools getfasta -nameOnly -s -split -fo ${auxiliary_directory}/txCoords12.fa -fi ${auxiliary_directory}/${genome_assembly}.fa -bed ${auxiliary_directory}/txCoords12.bed

# 2. Remove (+) and (-) from the headers in the main file immediately
# This regex matches an opening paren, a + or -, and a closing paren
sed -i 's/([+-])//g' ${auxiliary_directory}/txCoords12.fa

# 3. Split fasta into individual transcript files (e.g., Jpx.fa, NEAT1.fa)
faSplit byname ${auxiliary_directory}/txCoords12.fa ${transcript_directory}/

# 4. Split BED into individual transcript BED4 files (e.g., Jpx.bed4, NEAT1.bed4)
# Column 4 is used as the file name; first 4 columns (chr, start, end, name) are kept
awk -v dir="${transcript_directory}" -F'\t' '{print $1"\t"$2"\t"$3"\t"$4 > dir"/"$4".bed4"}' ${auxiliary_directory}/txCoords12.bed

# 5. Split BED into individual transcript BED12 files (e.g., Jpx.bed, NEAT1.bed)
# Column 4 is used as the file name; all 12 columns are kept
awk -v dir="${transcript_directory}" -F'\t' '{print $0 > dir"/"$4".bed"}' ${auxiliary_directory}/txCoords12.bed

# 6. Generate Index
cd "$root_directory"
samtools faidx $auxiliary_directory/txCoords12.fa

# 7. Extract lengths (Simplified awk since names are already clean)
# We just print columns 1 and 2 of the .fai file
awk '{print $1"\t"$2}' $auxiliary_directory/txCoords12.fa.fai > $auxiliary_directory/txCoords12.nt_length.txt