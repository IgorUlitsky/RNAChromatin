# Dependencies and Software Versions

This document lists all software dependencies required to run the RNAChromatin analysis pipeline.

---

## HPC Environment

### Job Scheduler
- **LSF (Load Sharing Facility)** - IBM Spectrum LSF
  - Required commands: `bsub`, `bjobs`
  - Used for job submission, dependency management, and resource allocation

### Module System
- Environment modules for loading software
- Command: `module load <software>/<version>`

---

## Bioinformatics Software

### Sequence Alignment

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| Bowtie2 | 2.5.1 | `Bowtie2/2.5.1-GCC-12.3.0` | Read alignment to reference genome |
| BLAT | 3.7 | `BLAT/3.7-GCC-11.3.0` | Probe sequence alignment |

### BAM/SAM Processing

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| SAMtools | 1.21 | `SAMtools/1.21-GCC-13.2.0` | BAM manipulation, indexing, viewing |
| Picard | 2.25.1 | `Picard/2.25.1` | BAM processing utilities |

### Genomic Interval Operations

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| BEDTools | 2.30.0 | `BEDTools/2.30.0-GCC-10.2.0` | Intersect, merge, getfasta, nuc |
| bedops | 2.4.41 | `bedops/2.4.41` | BED/PSL format conversion (psl2bed) |

### Peak Calling

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| MACS2 | 2.2.9.1 | `MACS2/2.2.9.1-foss-2023a` | ChIP-seq peak calling |

**Note:** MACS2 requires Python 3.11.3 (`Python/3.11.3-GCCcore-12.3.0`)

### Coverage Analysis

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| deepTools | 3.5.2 | `deepTools/3.5.2-foss-2022a` | bamCoverage for BigWig generation |

### Motif Discovery

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| HOMER | 4.11 | `Homer/4.11-foss-2019b` | De novo motif finding |
| MEME Suite | 5.5.0 | `MEME/5.5.0-GCC-10.3.0` | STREME, FIMO |

**HOMER Commands Used:**
- `findMotifsGenome.pl` - De novo motif discovery

**MEME Suite Commands Used:**
- `streme` - Motif discovery
- `fimo` - Motif scanning on sequences

### Data Download

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| SRA-Toolkit | 3.0.10 | `SRA-Toolkit/3.0.10-gompi-2023a` | Download FASTQ from SRA |

**Commands Used:**
- `fastq-dump --split-files --split-spot --gzip`

### Runtime Environments

| Software | Version | Module Name | Purpose |
|----------|---------|-------------|---------|
| Java (JRE) | - | `jre` | Custom k-mer counting tools |

---

## R Environment

### R Version
- **R 4.3.1** (`R/4.3.1-foss-2022b`)

### Core Tidyverse Packages

| Package | Purpose |
|---------|---------|
| `dplyr` | Data manipulation |
| `tidyr` | Data tidying |
| `stringr` | String manipulation |
| `readr` | Data import/export |
| `tibble` | Modern data frames |
| `purrr` | Functional programming |
| `magrittr` | Pipe operators |

### Bioconductor Packages

| Package | Purpose |
|---------|---------|
| `Biostrings` | DNA/RNA sequence handling |
| `GenomicRanges` | Genomic interval operations |
| `IRanges` | Integer range operations |
| `rtracklayer` | Import/export genomic data formats |

### Data Import

| Package | Purpose |
|---------|---------|
| `readxl` | Read Excel files |
| `XML` | Parse XML data |
| `reutils` | NCBI E-utilities interface |

### Visualization

| Package | Purpose |
|---------|---------|
| `ggplot2` | Main plotting system |
| `hrbrthemes` | Typography themes |
| `cowplot` | Plot composition |
| `patchwork` | Plot composition and layout |
| `ggh4x` | Extended ggplot2 facets (facet_nested) |
| `tidyplot` | Streamlined ggplot2 wrapper |
| `ggseqlogo` | Sequence logos |
| `ggpattern` | Patterned fills |
| `geomtextpath` | Text along paths |
| `ggplotify` | Convert plots to ggplot objects |
| `ggrepel` | Non-overlapping text labels |
| `viridis` | Color palettes |
| `grid` | Low-level graphics |
| `gridExtra` | Grid-based plot arrangement |

### Command Line Parsing

| Package | Purpose |
|---------|---------|
| `GetoptLong` | Parse command-line arguments with qq() interpolation |

### Parallel Processing

| Package | Purpose |
|---------|---------|
| `furrr` | Parallel map functions |
| `future` | Parallel backend |

### Other Utilities

| Package | Purpose |
|---------|---------|
| `scales` | Scale functions for visualization |
| `rlang` | R language tools |

---

## R Package Installation

```r
# Install CRAN packages
install.packages(c(
  "dplyr", "tidyr", "stringr", "readr", "tibble", "purrr", "magrittr",
  "ggplot2", "hrbrthemes", "cowplot", "patchwork", "ggh4x", "tidyplot",
  "ggpattern", "geomtextpath", "ggplotify", "ggrepel", "gridExtra",
  "readxl", "XML", "GetoptLong", "furrr", "future", "scales", "viridis"
))

# Install Bioconductor packages
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install(c(
  "Biostrings", "GenomicRanges", "IRanges", "rtracklayer", "reutils", "ggseqlogo"
))
```

---

## Custom External Tools

### K-mer Counting Tools

**Configuration:** Paths are set in `config/paths.sh` and `config/paths.R`

| Tool | Config Variable | Purpose |
|------|-----------------|---------|
| CountKmers | `$KMER_COUNT_TOOL` | Count k-mers in sequences |
| AnalyzePeakOverlaps | `$ANALYZE_OVERLAPS_TOOL` | Statistical overlap analysis |
| ShuffleSequences | `$SHUFFLE_SEQUENCES_TOOL` | Dinucleotide shuffling |

**Requirements:**
- Java Runtime Environment (JRE)
- Access to the shared library path

---

## Module Load Commands

Here are the exact module load commands used in the pipeline:

```bash
# Alignment
module load Bowtie2/2.5.1-GCC-12.3.0
module load SAMtools/1.21-GCC-13.2.0

# Peak calling
module load Python/3.11.3-GCCcore-12.3.0
module load MACS2/2.2.9.1-foss-2023a

# Genomic operations
module load BEDTools/2.30.0-GCC-10.2.0
module load bedops/2.4.41

# Coverage
module load deepTools/3.5.2-foss-2022a

# Motif analysis
module load Homer/4.11-foss-2019b
module load MEME/5.5.0-GCC-10.3.0

# Probe alignment
module load BLAT/3.7-GCC-11.3.0

# R environment
module load R/4.3.1-foss-2022b

# SRA download
module load SRA-Toolkit/3.0.10-gompi-2023a

# Java
module load jre
```

---

## Memory Requirements by Job Type

| Job Type | Memory | Notes |
|----------|--------|-------|
| Bowtie2 alignment | 8 GB | 4 cores requested |
| Blacklist filtering | 0.3 GB | Quick operation |
| BAM indexing | 0.2 GB | Quick operation |
| BAM coverage | 2 GB | BigWig generation |
| MACS2 peak calling | 6 GB | Can vary with data size |
| HOMER motif finding | 12 GB | - |
| STREME | 25 GB | - |
| FIMO | 0.5 GB | - |
| K-mer counting (small) | 55 GB | <15K peaks |
| K-mer counting (large) | 0.5 GB per split | >15K peaks, uses split mode |
| Longest k-mer processing | 25 GB | - |
| K-mer analysis (pairs) | 50 GB | - |
| K-mer analysis (singles) | 100 GB | - |

---

## Version Compatibility Notes

1. **MACS2** requires Python 3.x - ensure the Python module is loaded before MACS2
2. **HOMER** and **MEME Suite** may have version-specific behavior; the pipeline was tested with the versions listed above
3. **R packages** should be compatible with R 4.3.x; some may need updates for newer R versions
4. **BEDTools** version 2.30.0 has specific behavior for `-sorted` operations; older versions may behave differently

---

## Checking Installed Versions

```bash
# Check software versions
bowtie2 --version
samtools --version
bedtools --version
macs2 --version
findMotifsGenome.pl
streme --version
fimo --version
blat
R --version

# In R, check package versions
packageVersion("dplyr")
packageVersion("Biostrings")
# etc.
```
