# =============================================================================
# Script: pipeline_orchestrator_subsample.R
# Description: Orchestrates the read subsampling pipeline for downsampling
#              analysis. Subsamples reads at specified fractions (50%, 25%,
#              10%, 5%) and runs alignment, peak calling, and peak processing
#              on each subsample. Used to assess pipeline robustness across
#              varying sequencing depths.
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Dependencies: stringr, tidyr, dplyr, magrittr, readr, GetoptLong
# =============================================================================

## ---- library loading ---------------------
library(stringr)
library(tidyr)
library(dplyr)
library(magrittr)
library(readr)
library(GetoptLong)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "pipeline_orchestrator_subsample.R"

# =============================================================================
# CONFIGURATION
# =============================================================================
# Source configuration file for external tool paths
# Determine script directory: works when sourced, run via Rscript, or run interactively
script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) dirname(rstudioapi::getSourceEditorContext()$path)
)
source(file.path(script_dir, "../config/paths.R"))

# Set the base project directory from config
project_directory <- CHIRP_PROJECT_DIR

## ---- loading utility functions ---------------------
# Load utility functions first (includes validation helpers)
# Functions loaded: validate_*, stop_error(), extract_step(), etc.
source(qq('@{project_directory}/code/utils/functions.R'))

# =============================================================================
# INPUT VALIDATION
# =============================================================================
info_message("Starting subsample pipeline orchestrator", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

# Validate configuration files and load tables
config <- validate_pipeline_config(project_directory, SCRIPT_NAME)
config_table <- config$config_table
sample_table <- config$sample_table

# Join sample table with config to get species-specific paths
sample_table <- sample_table %>%
  left_join(., config_table, by = 'species') %>%
  mutate(output_directory = qq('@{project_directory}/@{species}', collapse = F)) %>%
  group_by(gse, cell_line, probe_target, probe_type, sample_type, treatment1, treatment2, genotype) %>%
  mutate(
    gsm_reps = str_c(gsm, collapse = ' '),
    rep_num = 1:n()
  ) %>%
  ungroup

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

# =============================================================================
# SUBSAMPLE STUDY SELECTION
# =============================================================================
# Define which studies to include in the subsampling analysis
subsample_studies <- c(
  'GSE85842', 'GSE156121', 'GSE167504', 'GSE94498', 'GSE66819',
  'GSE142169', 'GSE53499', 'GSE174195', 'GSE227804', 'GSE159132',
  'GSE134287'
)

# -----------------------------------------------------------------------------
# SRR READ DOWNLOAD
# -----------------------------------------------------------------------------
# Download raw read files for the selected studies

srr_download_job_table <- sample_table %>%
  filter(gse %in% subsample_studies) %>%
  separate_rows(run, sep = ' ', convert = T) %>%
  select(gse, run, species, read_level) %>%
  rowwise() %>%
  mutate(
    job_directory = qq('@{project_directory}/@{species}/jobs/'),

    ### fastq_dump job columns
    fastq_dump_job_name = qq('fastqDump_@{run}'),
    fastq_dump_command = if (read_level == 'single') {
      qq("fastq-dump --split-files --split-spot --gzip --outdir @{project_directory}/@{species}/reads/ -A @{run} && mv @{project_directory}/@{species}/reads/@{run}_1.fastq.gz @{project_directory}/@{species}/reads/@{run}.fastq.gz")
    } else {
      qq("fastq-dump --split-files --split-spot --gzip --outdir @{project_directory}/@{species}/reads/ -A @{run}")
    },
    fastq_dump_job = NA,
    fastq_dump_dependency = NA,

    ### fastq_dump tech info
    fastq_dump_output_directory = job_directory,
    fastq_dump_hours = 48,
    fastq_dump_memory = 8,
    fastq_dump_command_header = 'module load SRA-Toolkit/3.0.10-gompi-2023a'
  ) %>%
  ungroup

# Export SRR download jobs
srr_download_job_table %>%
  select(-job_directory) %>% {
  bind_rows(
    extract_step(., "fastq_dump", base_cols = gse:read_level)
  )
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  distinct() %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/subsample_srr_download_job_table.tsv'), col_names = F, na = 'NA', escape = "none")

# Command for submitting to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/subsample_srr_download_job_table.tsv')

# -----------------------------------------------------------------------------
# SUBSAMPLING PIPELINE
# -----------------------------------------------------------------------------
# For each selected sample:
# 1. Shuffle read names deterministically (for reproducible subsampling)
# 2. Extract top N% of shuffled names (subsampling fractions: 50%, 25%, 10%, 5%)
# 3. Extract corresponding reads using BBMap filterbyname
# 4. Align subsampled reads with bowtie2
# 5. Blacklist filter, index, coverage
# 6. Call peaks with MACS2
# 7. Run peak processing module

subsample_job_table <- sample_table %>%
  filter(gse %in% subsample_studies) %>%
  select(gse, gsm, gsm_input, run, read_level, sample_type, probe_target, probe_type,
         target_transcript, output_directory, species, genome_assembly, blacklist,
         genome_code, refseq_file, bowtie_build, method) %>%
  rowwise() %>%
  mutate(
    job_directory = qq('@{output_directory}/jobs/'),
    peak_suffix = '_peaks.narrowPeak',
    peak_directory = 'subsample',
    subsample_output_directory = qq('@{output_directory}/peaks/@{peak_directory}'),
    sampling_fraction = list(c(50, 25, 10, 5))
  ) %>%
  separate_rows(run, sep = ' ') %>%
  rowwise %>%
  mutate(
    ### read_name_shuffling job columns
    read_name_shuffling_input = qq('@{output_directory}/reads/@{run}@{ifelse(read_level == "single", "", "_1")}.fastq.gz'),
    read_name_shuffling_output = qq('@{subsample_output_directory}/sampling/'),
    read_name_shuffling_job_name = qq('readNameShuffling_@{run}'),
    read_name_shuffling_command = qq('@{project_directory}/code/analysis/reads/shuffle_read_names.sh @{read_name_shuffling_input} @{read_name_shuffling_output}'),
    read_name_shuffling_job = NA,
    read_name_shuffling_dependency = qq('fastqDump_@{run}'),

    ### read_name_shuffling tech info
    read_name_shuffling_output_directory = qq('@{subsample_output_directory}/jobOutput/,@{output_directory}/jobs/'),
    read_name_shuffling_hours = 12,
    read_name_shuffling_memory = 8,
    read_name_shuffling_command_header = NA
  ) %>%
  ungroup %>%
  unnest(sampling_fraction) %>%
  rowwise %>%
  mutate(
    ### read_name_sampling job columns
    # Extract top N% of shuffled read names for each sampling fraction
    read_name_sampling_input = qq('@{subsample_output_directory}/sampling/@{run}.shuffled_read_names.txt'),
    read_name_sampling_output = qq('@{subsample_output_directory}/sampling/@{run}.@{sampling_fraction}.shuffled_read_names.txt'),
    read_name_sampling_job_name = qq('readNameSampling_@{run}.@{sampling_fraction}'),
    read_name_sampling_command = qq('head -n $(wc -l @{read_name_sampling_input} | grep -oP "\\d+" | head -n 1 | xargs -I {} echo "{} * @{sampling_fraction} / 100" | bc) @{read_name_sampling_input} > @{read_name_sampling_output}'),
    read_name_sampling_job = NA,
    read_name_sampling_dependency = read_name_shuffling_job_name,

    ### read_name_sampling tech info
    read_name_sampling_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    read_name_sampling_hours = 12,
    read_name_sampling_memory = 3,
    read_name_sampling_command_header = NA,

    ### read_extraction job columns (BBMap filterbyname)
    read_extraction_reads_in1 = qq('@{output_directory}/reads/@{run}@{ifelse(read_level == "single", "", "_1")}@{ifelse(str_detect(gsm, "GSM3941429|GSM3941430"), ".repair", "")}.fastq.gz'),
    read_extraction_reads_in2 = ifelse(read_level == "paired", qq('@{output_directory}/reads/@{run}_2@{ifelse(str_detect(gsm, "GSM3941429|GSM3941430"), ".repair", "")}.fastq.gz'), NA),
    read_extraction_out1 = qq('@{subsample_output_directory}/reads/@{run}.@{sampling_fraction}@{ifelse(read_level == "single", "", "_1")}.fastq.gz'),
    read_extraction_out2 = ifelse(read_level == "paired", qq('@{subsample_output_directory}/reads/@{run}.@{sampling_fraction}_2.fastq.gz'), NA),
    read_extraction_job_name = qq('readExtraction_@{run}.@{sampling_fraction}'),
    read_extraction_command = ifelse(
      read_level == "single",
      qq('filterbyname.sh in=@{read_extraction_reads_in1} out=@{read_extraction_out1} names=@{read_name_sampling_output} include=t ow=t tossbrokenreads'),
      qq('filterbyname.sh in=@{read_extraction_reads_in1} in2=@{read_extraction_reads_in2} out=@{read_extraction_out1} out2=@{read_extraction_out2} names=@{read_name_sampling_output} include=t ow=t tossbrokenreads')
    ),
    read_extraction_job = NA,
    read_extraction_dependency = read_name_sampling_job_name,

    ### read_extraction tech info
    read_extraction_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    read_extraction_hours = 12,
    read_extraction_memory = 20,
    read_extraction_command_header = 'module load BBMap/39.01-GCC-12.2.0'
  ) %>%
  ungroup %>%
  group_by(gsm, sampling_fraction) %>%
  mutate(
    run = str_c(run, collapse = ' ')
  ) %>%
  ungroup %>%
  rowwise %>%
  mutate(
    ### bowtie job columns - alignment of subsampled reads
    bowtie_input = switch(
      read_level,
      'single' = str_c('-U ', str_c(qq('@{subsample_output_directory}/reads/'), unlist(str_split(run, ' ')), qq('.@{sampling_fraction}.fastq.gz'), collapse = ',')),
      'paired' = str_c(c('-1 ', '-2 '),
                       c(str_c(qq('@{subsample_output_directory}/reads/'), unlist(str_split(run, ' ')), qq('.@{sampling_fraction}_1.fastq.gz'), collapse = ','),
                         str_c(qq('@{subsample_output_directory}/reads/'), unlist(str_split(run, ' ')), qq('.@{sampling_fraction}_2.fastq.gz'), collapse = ',')),
                       collapse = ' ')
    ),
    bowtie_output = qq('@{subsample_output_directory}/alignment/@{gsm}.@{sampling_fraction}.bam'),
    bowtie_job_name = qq('bowtie_@{gsm}.@{sampling_fraction}'),
    bowtie_command = qq("bowtie2 -p 4 -X 2000 -x @{bowtie_build} --no-unal @{bowtie_input} | samtools view -b | samtools sort - -o @{bowtie_output}"),
    bowtie_job = NA,
    bowtie_dependency = str_c('readExtraction_', unlist(str_split(run, ' ')), '.', sampling_fraction, collapse = ' '),

    ### blacklist_filter job columns
    blacklist_filter_input = bowtie_output,
    blacklist_filter_output = qq('@{subsample_output_directory}/alignment/@{gsm}.@{sampling_fraction}_blFilter.bam'),
    blacklist_filter_job_name = qq('blFilter_@{gsm}.@{sampling_fraction}'),
    blacklist_filter_command = qq('bedtools intersect -abam @{blacklist_filter_input} -b @{blacklist} -v > @{blacklist_filter_output}'),
    blacklist_filter_job = NA,
    blacklist_filter_dependency = bowtie_job_name,

    ### bam_read_count job columns
    bam_read_count_input = qq('@{subsample_output_directory} @{gsm}.@{sampling_fraction}'),
    bam_read_count_job_name = qq('bamReadCount_@{gsm}.@{sampling_fraction}'),
    bam_read_count_command = qq('@{project_directory}/code/analysis/reads/count_bam_reads.sh @{bam_read_count_input}'),
    bam_read_count_job = NA,
    bam_read_count_dependency = blacklist_filter_job_name,

    ### bam_index job columns
    bam_index_command = qq('samtools index @{blacklist_filter_output}'),
    bam_index_job = NA,
    bam_index_job_name = qq('bamIndex_@{gsm}.@{sampling_fraction}'),
    bam_index_dependency = blacklist_filter_job_name,

    ### bam_coverage job columns
    bam_coverage_output = qq('@{subsample_output_directory}/coverage/@{gsm}.@{sampling_fraction}.bw'),
    bam_coverage_command = qq("bamCoverage -b @{blacklist_filter_output} -o @{bam_coverage_output}"),
    bam_coverage_job = NA,
    bam_coverage_job_name = qq('bamCoverage_@{gsm}.@{sampling_fraction}'),
    bam_coverage_dependency = bam_index_job_name,

    ### macs job columns
    macs_command_1 = qq("macs2 callpeak -B -t @{blacklist_filter_output}"),
    macs_command_2 = ifelse(
      test = gsm_input == '' | is.na(gsm_input),
      yes = '',
      no = str_c("-c ", str_c(subsample_output_directory, '/alignment/', unlist(str_split(gsm_input, ' ')), '.', sampling_fraction, '_blFilter.bam', collapse = ' '))
    ),
    macs_command_3 = qq("-n @{subsample_output_directory}/peaks/@{gsm}.@{sampling_fraction} --format BAM -g @{genome_code} --SPMR"),
    macs_command = ifelse(test = sample_type == 'input', yes = NA, no = str_c(macs_command_1, " ", macs_command_2, " ", macs_command_3)),
    macs_job = NA,
    macs_job_name = ifelse(test = !is.na(macs_command), yes = qq('macs_@{gsm}.@{sampling_fraction}'), NA),
    macs_dependency = str_c('blFilter_', c(gsm, unlist(str_split(na.omit(gsm_input), pattern = ' '))), '.', sampling_fraction, collapse = ' '),

    ### chr_count job columns
    chr_count_output = qq('@{subsample_output_directory}/chr_count/@{gsm}.@{sampling_fraction}_chrCount.txt'),
    chr_count_input = blacklist_filter_output,
    chr_count_command = qq("samtools view @{chr_count_input} | cut -f 3 | uniq -c > @{chr_count_output}"),
    chr_count_job = NA,
    chr_count_job_name = qq('chrCount_@{gsm}.@{sampling_fraction}'),
    chr_count_dependency = blacklist_filter_job_name,

    ### peak_module job columns
    peak_module_input = qq('@{project_directory}/@{species} @{peak_directory} @{gsm}.@{sampling_fraction} @{peak_suffix} @{genome_assembly} @{gse} @{target_transcript} @{LSF_QUEUE} FALSE'),
    peak_module_command = qq('@{project_directory}/code/modules/peak_processing_unified.sh @{peak_module_input}'),
    peak_module_command = ifelse(test = sample_type == 'input', yes = NA, no = peak_module_command),
    peak_module_job = NA,
    peak_module_job_name = ifelse(test = !is.na(peak_module_command), yes = qq('peakModule_@{gsm}.@{sampling_fraction}'), NA),
    peak_module_dependency = macs_job_name,

    ## ------- job technical information ---------

    ### bowtie tech info
    bowtie_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    bowtie_hours = 48,
    bowtie_memory = 12,
    bowtie_command_header = 'module load Bowtie2/2.5.1-GCC-12.3.0 SAMtools/1.21-GCC-13.2.0',

    ### blacklist_filter tech info
    blacklist_filter_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    blacklist_filter_hours = 48,
    blacklist_filter_memory = 0.3,
    blacklist_filter_command_header = 'module load BEDTools/2.30.0-GCC-10.2.0',

    ### bam_read_count tech info
    bam_read_count_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    bam_read_count_hours = 48,
    bam_read_count_memory = 0.5,
    bam_read_count_command_header = NA,

    ### bam_index tech info
    bam_index_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    bam_index_hours = 48,
    bam_index_memory = 0.2,
    bam_index_command_header = 'module load SAMtools/1.21-GCC-13.2.0',

    ### bam_coverage tech info
    bam_coverage_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    bam_coverage_hours = 48,
    bam_coverage_memory = 2,
    bam_coverage_command_header = 'module load deepTools/3.5.2-foss-2022a',

    ### macs tech info
    macs_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    macs_hours = 48,
    macs_memory = 12,
    macs_command_header = 'module load Python/3.11.3-GCCcore-12.3.0 MACS2/2.2.9.1-foss-2023a',

    ### chr_count tech info
    chr_count_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    chr_count_hours = 48,
    chr_count_memory = 0.5,
    chr_count_command_header = 'module load SAMtools/1.21-GCC-13.2.0',

    ### peak_module tech info
    peak_module_output_directory = qq('@{subsample_output_directory}/jobOutput/'),
    peak_module_hours = 48,
    peak_module_memory = 1,
    peak_module_command_header = NA
  )

# -----------------------------------------------------------------------------
# EXPORT SUBSAMPLE JOB TABLE
# -----------------------------------------------------------------------------

subsample_job_table %>%
  select(-output_directory) %>% {
  bind_rows(
    extract_step(., "read_name_shuffling", base_cols = gse:species),
    extract_step(., "read_name_sampling", base_cols = gse:species),
    extract_step(., "read_extraction", base_cols = gse:species),
    extract_step(., "bowtie", base_cols = gse:species),
    extract_step(., "blacklist_filter", base_cols = gse:species),
    extract_step(., "bam_read_count", base_cols = gse:species),
    extract_step(., "bam_index", base_cols = gse:species),
    extract_step(., "bam_coverage", base_cols = gse:species),
    extract_step(., "macs", pattern = "macs(?!_command_[123])", base_cols = gse:species),
    extract_step(., "chr_count", base_cols = gse:species),
    extract_step(., "peak_module", base_cols = gse:species)
  )
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{unlist(str_split(output_directory,","))[1]}@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  distinct() %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/subsample_job_table.tsv'), col_names = F, na = 'NA', escape = "none")

# Command for submitting subsample_job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/subsample_job_table.tsv')

# -----------------------------------------------------------------------------
# NOTES
# -----------------------------------------------------------------------------
# Two samples from study GSE134287 had different numbers of reads in read 1 vs.
# read 2. For these samples repair.sh from BBMap was run to recover only reads
# which are paired:
#
# SRR9685055 (GSM3941429): Read 1: 46352468, Read 2: 45646616
#   -> After repair: 2650450 reads (98.48%)
#
# SRR9685056 (GSM3941430): Read 1: 48067480, Read 2: 46983984
#   -> After repair: 23365922 reads (98.33%)
#
# Commands used:
#   repair.sh in={species}/reads/SRR9685055_1.fastq.gz in2=...SRR9685055_2.fastq.gz
#     out=...SRR9685055_1.repair.fastq.gz out2=...SRR9685055_2.repair.fastq.gz
#     outs=...SRR9685055.singleton.repair.fastq.gz
#
# For these samples readNameShuffling was performed on the repaired files which
# contain only the paired reads. The read extraction step detects these samples
# by GSM ID and uses the .repair files automatically.
