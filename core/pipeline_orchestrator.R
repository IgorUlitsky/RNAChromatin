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
SCRIPT_NAME <- "pipeline_orchestrator.R"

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
# Functions loaded: validate_*, stop_error(), etc.
source(qq('@{project_directory}/code/utils/functions.R'))

# =============================================================================
# INPUT VALIDATION
# =============================================================================
info_message("Starting pipeline orchestrator", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

# Validate configuration files and load tables
# This checks that config.xlsx and sample_table.xlsx exist and have required columns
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

# sample_table_skim - skimmed down table for easy reference
sample_table_skim <- sample_table %>%
  select(gse, gsm, read_level, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method, species, genome_assembly)

# Validate genome files exist for each species in the sample table
for (sp in unique(sample_table$species)) {
  sp_config <- config_table %>% filter(species == sp)
  validate_genome_files(sp_config, SCRIPT_NAME)
}

info_message(sprintf("Loaded %d samples from %d studies", nrow(sample_table), length(unique(sample_table$gse))), SCRIPT_NAME)

# Load probe table (used for filtering published peaks against valid probe sequences)
probe_table <- readxl::read_xlsx(qq('@{project_directory}/input/probes.xlsx'), sheet = 'probes')

# =============================================================================
# HELPER FUNCTIONS
# =============================================================================

# extract_step() is defined in utils/functions.R

# functions to repair and restore sample names, converting special characters to text and back
sample_name_repair <- function(name){
  name %>%
    str_replace_all(pattern = '_', replacement = '_underline_') %>%
    str_replace_all(pattern =  '\\+/-', replacement = '_plusANDminus_') %>%
    str_replace_all(., pattern = '/', replacement = '_backslash_') %>% # replacing / in pair name,
    str_replace_all(pattern =  '%', replacement = '_percent_') %>%
    str_replace_all(pattern =  '\\(', replacement = '_paranOpen_') %>%
    str_replace_all(pattern =  '\\)', replacement = '_paranClose_') %>%
    str_replace_all(pattern =  ',', replacement = '_comma_') %>%
    str_replace_all(pattern = ' ', replacement = '_')
}

## ---- main job submission table ---------------------
#  creating job_table - alignment to peak calling
job_table <- sample_table %>%
  select(gse, gsm, gsm_input, run, read_level, sample_type, probe_target, probe_type, target_transcript, output_directory, species, genome_assembly, blacklist, genome_code, refseq_file, bowtie_build, method) %>%
  rowwise() %>%
  mutate(
    # defining job directory and peak suffix
    job_directory = qq('@{output_directory}/jobs'),
    peak_suffix = '_peaks.narrowPeak',
    peak_directory = 'current',
    ## ----- job commands ---------
    ### bowtie job columns
    bowtie_input = switch(
      read_level,
      'single' = str_c('-U ', c(str_c(qq('@{output_directory}/reads/'), unlist(str_split(run, ' ')), '.fastq.gz', collapse = ','))),
      'paired' = str_c(c('-1 ', '-2 '),
                       c(str_c(qq('@{output_directory}/reads/'), unlist(str_split(run, ' ')), '_1.fastq.gz', collapse = ','),
                         str_c(qq('@{output_directory}/reads/'), unlist(str_split(run, ' ')), '_2.fastq.gz', collapse = ',')),
                       collapse = ' ')
    ),
    bowtie_output = qq('@{output_directory}/alignment/@{gsm}.bam'),
    bowtie_job_name = qq('bowtie_@{gsm}'),# job name of bowtie alignment job
    bowtie_command = qq("bowtie2 -p 4 -X 2000 -x @{bowtie_build} --no-unal @{bowtie_input} | samtools view -b | samtools sort - -o @{bowtie_output}"),
    bowtie_job = NA,
    ### blacklist_filter job columns - filtering of genome blacklist reads from .bam file
    blacklist_filter_input = bowtie_output,
    blacklist_filter_output = qq('@{output_directory}/alignment/@{gsm}_blFilter.bam'),
    blacklist_filter_job_name = qq('blFilter_@{gsm}'),
    blacklist_filter_command = qq('bedtools intersect -abam @{blacklist_filter_input} -b @{blacklist} -v > @{blacklist_filter_output}'),
    blacklist_filter_job = NA,
    blacklist_filter_dependency = bowtie_job_name,
    ### bam_read_count job columns - quantifying the reads which have been blacklist filtered and the total reads from the original bam file
    bam_read_count_input = qq('@{str_replace(output_directory, "/$", "")} @{gsm}'),
    bam_read_count_job_name = qq('bamReadCount_@{gsm}'),
    bam_read_count_command = qq('@{project_directory}/code/analysis/reads/count_bam_reads.sh @{bam_read_count_input}'),
    bam_read_count_job = NA,
    bam_read_count_dependency = blacklist_filter_job_name,
    ### bam_index job columns
    bam_index_command = qq('samtools index @{blacklist_filter_output}'),
    bam_index_job = NA,
    bam_index_job_name = qq('bamIndex_@{gsm}'),# job name of bam indexing job
    bam_index_dependency = blacklist_filter_job_name,
    ### bam_coverage job columns
    bam_coverage_output = qq('@{output_directory}/coverage/@{gsm}.bw'),
    bam_coverage_command = qq("bamCoverage -b @{blacklist_filter_output} -o @{bam_coverage_output}"),
    bam_coverage_job = NA,
    bam_coverage_job_name = qq('bamCoverage_@{gsm}'),# job name of counting aligned reads per chromosome job
    bam_coverage_dependency = bam_index_job_name,
    ### macs job columns on bam files filtered for blacklist
    macs_command_1 = qq("macs2 callpeak -B -t @{blacklist_filter_output}"),
    macs_command_2 = ifelse(
      test = gsm_input == '' | is.na(gsm_input),
      yes = '',
      no = qq("-c @{str_c(output_directory, '/alignment/' ,unlist(str_split(gsm_input, ' ')), '_blFilter.bam', collapse = ' ')}")),
    macs_command_3 = qq("-n @{output_directory}/peaks/current/peaks/@{gsm} --format BAM -g @{genome_code} --SPMR"),
    macs_command = ifelse(test = sample_type == 'input', yes = NA, no = qq("@{macs_command_1} @{macs_command_2} @{macs_command_3}")),
    macs_job = NA,
    macs_job_name = ifelse(test = !is.na(macs_command), yes = qq('macs_@{gsm}'), NA),# job name of macs peak calling job
    macs_dependency = str_c('blFilter_', c(gsm, unlist(str_split(na.omit(gsm_input), pattern = ' '))), collapse =  ' '),
    ### chr_count job columns
    chr_count_output = qq('@{output_directory}/chr_count/@{gsm}_chrCount.txt'),
    chr_count_input = blacklist_filter_output,
    chr_count_command = qq("samtools view @{chr_count_input} | cut -f 3 | uniq -c  > @{chr_count_output}"),
    chr_count_job = NA,
    chr_count_job_name = qq('chrCount_@{gsm}'),# job name of counting aligned reads per chromosome job
    chr_count_dependency = blacklist_filter_job_name,
    # peak module script: narrowPeak sorting, narrowPeak to fasta, narrowPeak nucleotide content, homer motif, streme, kmer identification
    peak_module_input = qq('@{project_directory}/@{species} @{peak_directory} @{gsm} @{peak_suffix} @{genome_assembly} @{gse} @{target_transcript} @{LSF_QUEUE} @{ifelse(method == "RAP", TRUE, FALSE)}'),
    peak_module_command = qq('@{project_directory}/code/modules/peak_processing_unified.sh @{peak_module_input}'),
    peak_module_command = ifelse(test = sample_type == 'input', yes = NA, no = peak_module_command),
    peak_module_job = NA,
    peak_module_job_name = ifelse(test = !is.na(peak_module_command), yes = qq('peakModule_@{gsm}'), NA),# job name of bedtools nuc job
    peak_module_dependency = macs_job_name,

    ## ------- job technical information ---------

    ### bowtie job columns
    bowtie_output_directory = job_directory,
    bowtie_hours = 48,
    bowtie_memory = 8,
    bowtie_cores = 4,
    bowtie_command_header = 'module load Bowtie2/2.5.1-GCC-12.3.0 SAMtools/1.21-GCC-13.2.0',
    ### blacklist_filter job columns
    blacklist_filter_output_directory = job_directory,
    blacklist_filter_hours = 48,
    blacklist_filter_memory = 0.3,
    blacklist_filter_command_header = 'module load BEDTools/2.30.0-GCC-10.2.0',
    ### bam_read_count job columns
    bam_read_count_output_directory = job_directory,
    bam_read_count_hours = 48,
    bam_read_count_memory = 0.5,
    bam_read_count_command_header = NA,
    ### bam_index job columns
    bam_index_output_directory = job_directory,
    bam_index_hours = 48,
    bam_index_memory = 0.2,
    bam_index_command_header = 'module load SAMtools/1.21-GCC-13.2.0',
    ### bam_coverage job columns
    bam_coverage_output_directory = job_directory,
    bam_coverage_hours = 48,
    bam_coverage_memory = 2,
    bam_coverage_command_header = 'module load deepTools/3.5.2-foss-2022a',
    ### macs job columns
    macs_output_directory = job_directory,
    macs_hours = 48,
    macs_memory = 6,
    macs_command_header = 'module load Python/3.11.3-GCCcore-12.3.0 MACS2/2.2.9.1-foss-2023a',
    ### chr_count job columns
    chr_count_output_directory = job_directory,
    chr_count_hours = 48,
    chr_count_memory = 0.5,
    chr_count_command_header = 'module load SAMtools/1.21-GCC-13.2.0',
    ### peak_module job columns
    peak_module_output_directory = job_directory,
    peak_module_hours = 48,
    peak_module_memory = 1,
    peak_module_command_header = NA) %>%
  ungroup


# converting job_table into a format digestible for shell script to submit

job_table %>%
  select(-output_directory) %>% {
  bind_rows(
    extract_step(., "bowtie",          base_cols = gse:species),
    extract_step(., "blacklist_filter", base_cols = gse:species),
    extract_step(., "bam_read_count",  base_cols = gse:species),
    extract_step(., "bam_index",       base_cols = gse:species),
    extract_step(., "bam_coverage",    base_cols = gse:species),
    extract_step(., "chr_count",       base_cols = gse:species),
    extract_step(., "macs",            pattern = "macs(?!unfiltered)", base_cols = gse:species),
    extract_step(., "peak_module",     base_cols = gse:species),
  )
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/current_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/current_job_table.tsv')

# current peaks module ----------------------------------------------------
# in this module peaks from current peak calling are processed
# a table of MACS jobs which failed to complete due to technical issues as well as MACS jobs which failed to identify any peaks (0 peaks) is created
# the samples from this table are then removed from downstream processing with peak_module

# retrieving GSM accessions for which there are no peaks
# GSM accessions with 0 peaks called
empty_peaks_table <- tibble(
  gsm = system(qq('wc -l @{project_directory}/*/peaks/current/peaks/*narrowPeak'), intern = T) %>% str_trim(side = 'left'),
  no_peaks = T,
  reason = 'no peaks called'
  ) %>%
  filter(str_detect(gsm, '^0')) %>%
  mutate(gsm = str_extract(gsm, 'GSM\\d+'))

# GSM accessions with failed MACS jobs due to "inability to call peaks"
incomplete_peaks_table <- tibble(
  gsm = system(qq('@{project_directory}/code/diagnostic/incomplete_jobs.sh @{project_directory}/*/jobs/macs_'), intern = T) %>% str_extract(., 'GSM\\d+'),
  no_peaks = T,
  reason = 'inability to call peaks'
)
# merging both tables
no_peaks_table <- bind_rows(empty_peaks_table, incomplete_peaks_table)

## common peaks ------------------------------------------------------------
# dependent on the completion of all macs commands, apart from those for which it was unable to call peaks
# listing all GSM accession IDs for MACS commands that completed
# MACS can not complete due too few peaks to analyze, in which case we do not consider these samples
finished_macs <- tibble(gsm = system(qq('ls @{project_directory}/*/jobs/macs_GSM*.done'), intern = T) %>% str_extract(pattern = 'GSM\\d+'))

common_peaks_input_table <- sample_table %>%
  filter(sample_type != 'input') %>%
  rowwise %>%
  mutate(
    peak_file = qq('@{project_directory}/@{species}/peaks/current/peaks/@{gsm}_peaks.narrowPeak'),
    peak_file_exists = file.exists(peak_file)
  ) %>%
  filter(peak_file_exists) %>% # removing files for which no peaks were called as peak called failed.
  ungroup %>%
  anti_join(., no_peaks_table) # removing samples for which peak calling completed with no peaks detected


common_peaks_input_table %>%
  distinct(gse, gsm, probe_target, target_transcript, rna_type, species, genome_assembly, method, peak_file) %>%
  group_by(gse, target_transcript) %>%
  mutate(excluded_peaks = any(str_detect(rna_type, 'multi-copy|exogenous'))) %>% # is the target_transcript a multi-copy targeted regions (i.e. repetitive elements) or a LacZ sample (as identical probe sets are used across many studies)
  ungroup %>%
  group_by(target_transcript, species) %>% # counting the number of studies which target the same transcript (in the same species)
  mutate(n_study_target = length(unique(gse))) %>%
  ungroup %>%
  group_by(species) %>%
  group_walk(
    ~({
      # writing file listing all files to be used for calling common peaks
      .x %>%
        filter(!excluded_peaks, n_study_target < 3) %>%
        select(gse, gsm, peak_file) %>%
        write_tsv(file = qq('@{project_directory}/@{unique(.y$species)}/peaks/common/input_peaks.tsv'), col_names = F)

      # writing file listing all peaks files to count for common peaks among them
      .x %>%
        select(gse, gsm, peak_file) %>%
        write_tsv(file = qq('@{project_directory}/@{unique(.y$species)}/peaks/common/all_peaks.tsv'), col_names = F)
    })
  )

# creating common peaks job table
# thresholds for determining common and very common peaks (number of independent studies)
# common: peaks found in >= common_threshold studies (but <= very_common_threshold)
# very common: peaks found in > very_common_threshold studies
common_threshold <- 2
very_common_threshold <- 4

common_peaks_job_table <- config_table %>%
  select(species, genome_assembly) %>%
  distinct() %>%
  rowwise() %>%
  mutate(
    output_directory = qq('@{project_directory}/@{species}', collapse = F),
    job_directory = qq('@{output_directory}/jobs'),
    ### common_peaks job columns
    common_peaks_input = qq('@{str_replace(project_directory, "/$", "")} @{species} common GSM @{genome_assembly} @{common_threshold} @{very_common_threshold}'),
    common_peaks_command = qq('@{project_directory}/code/modules/common_peaks.sh @{common_peaks_input}'),
    common_peaks_job = NA,
    common_peaks_job_name = qq('commonPeaks_@{species}'),
    common_peaks_dependency = NA, # proper running of this job is dependent on completion of all MACS peak calling jobs properly

    ######### job technical information #########
    ### common_peaks job columns
    common_peaks_output_directory = job_directory,
    common_peaks_hours = 48,
    common_peaks_memory = 12,
    common_peaks_command_header = NA
  ) %>%
  ungroup()

# converting to format digestible for shell script
common_peaks_job_table %>%
  select(-output_directory) %>% {
  extract_step(., "common_peaks", base_cols = species:genome_assembly)
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/common_peaks_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/common_peaks_job_table.tsv')

# published peaks module --------------------------------------------------
# published peaks are the peaks called in the original publications for the respective GSM samples
# in this module published peaks are processed through a peak_module pipeline similar to the current peaks module
# published peaks files of different formats have been standardized to bed format and placed in the published peaks folder
published_table <- readxl::read_xlsx(path = qq('@{project_directory}/input/published_peaks_input.xlsx'), sheet = 'published_peaks') %>%
  rowwise %>%
  mutate(
    output_directory = qq('@{project_directory}/@{species}', collapse = F),
    job_directory = qq('@{output_directory}/jobs'),
    peak_suffix = '.bed',
    peak_directory = 'published',
    # peak module script: narrowPeak sorting, narrowPeak to fasta, narrowPeak nucleotide content, homer motif, streme, kmer identification
    peak_module_input = qq('@{project_directory}/@{species} @{peak_directory} @{sample} @{peak_suffix} @{genome_assembly} @{gse} @{target_transcript} @{LSF_QUEUE} TRUE'),
    peak_module_command = qq('@{project_directory}/code/modules/peak_processing_unified.sh @{peak_module_input}'),
    peak_module_job = NA,
    peak_module_job_name = qq('peakModule_@{sample}'),

    ######### job technical information #########
    ### peak_module job columns
    peak_module_output_directory = job_directory,
    peak_module_hours = 48,
    peak_module_memory = 1,
    peak_module_command_header = NA,
    peak_module_dependency = NA
  ) %>%
  ungroup

# converting job_table into a format digestible for shell script to submit
published_table %>%
  select(-output_directory) %>% {
  bind_rows(
    extract_step(., "peak_module", pattern = "peak_module(?!unfiltered)", base_cols = gse:species),
  )
  } %>%
  filter(!is.na(command)) %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done', collapse = F)) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/job_table_published_peak_module.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/job_table_published_peak_module.tsv')


# even, odd sample pair processing ----------------------------------------

## ---- pairs overlap ---------------------
#  in this module even and odd paired samples are analyzed, including:
# 1. creating intersect and union files
# 2. running the AnalyzePeakOverlaps script
# 3. running homer and streme on overlapping peaks
# 4. Recording kmer counts, and positions

# External tool path from config/paths.R
analyze_overlaps <- ANALYZE_OVERLAPS_TOOL

# defining pairs output folder
pairs_output <- qq('@{output_directory}/peaks/pairs/')

# submitting pairs of peaks - even and odd samples matched by all other categories (probe_target, cell_line, treatment etc.) - to pair_module
pair_table_full <- filter(sample_table, sample_type != 'input', probe_type != 'single') %>% # remove input samples, samples with a single probe set (i.e. samples without an EVEN and ODD sample)
  group_by(species, gse, cell_line, probe_target, rep_num, treatment1, treatment2, genotype) %>%
  add_tally() %>% # counting table according to the listed grouping
  filter(n == 2) %>% # keep only files that have at a matching pair (i.e. n of count equals 2)
  mutate(pair_num = cur_group_id()) %>% # add a unique numeric identifier to each group
  ungroup %>%
  rowwise %>%
  mutate(
    pair_name = str_c(unlist(sapply(c(gse, cell_line, probe_target, treatment1, treatment2, genotype, rep_num), FUN = na.omit)), collapse = '.') %>% # creating unique name identifier for pair
      sample_name_repair(),
    names_from = qq('pair_@{ifelse(probe_type == "even", yes = 1, no = 2)}')
  ) %>%
  select(gse, gsm, pair_name, pair_num, names_from, species, genome_assembly, target_transcript, cell_line, probe_target, rep_num, treatment1, treatment2, genotype) %>%
  pivot_wider(names_from = names_from, values_from = gsm) # pivot wider to have each sample gsm in either pair_1 or pair_2 column

pair_table <- pair_table_full %>%
  select(gse, pair_name, pair_num, species, genome_assembly, target_transcript, pair_1, pair_2)

# converting the pair_table to a job_table to process the pairs
pair_table %>%
  rowwise %>%
  mutate(
    species = species,
    output_directory = qq('@{project_directory}/@{species}/peaks/pairs', collapse = F),
    job_directory = qq('@{output_directory}/jobOutput', collapse = F),
    pair_input_suffix = '_peaks.narrowPeak',
    pair_input_directory = 'current',
    pair_output_directory = 'pairs',
    # peak module script: narrowPeak sorting, narrowPeak to fasta, narrowPeak nucleotide content, homer motif, streme, kmer identification
    pair_module_input = qq('@{project_directory}/@{species} @{pair_output_directory} @{pair_name} @{pair_input_directory} @{pair_1} @{pair_2} @{pair_input_suffix} @{genome_assembly} @{gse} @{target_transcript} @{LSF_QUEUE}'),
    pair_module_command = qq('@{project_directory}/code/modules/paired_peaks_processing.sh @{pair_module_input}'),
    pair_module_job = NA,
    pair_module_job_name = qq('pairModule_@{pair_name}'),

    ######### job technical information #########
    ### pair_module job columns
    pair_module_output_directory = job_directory,
    pair_module_hours = 48,
    pair_module_memory = 1,
    pair_module_command_header = NA,
    pair_module_dependency = NA
  ) %>%
  select(-output_directory) %>% {
    extract_step(., 'pair_module', base_cols = gse:species)
  } %>%
  filter(!is.na(command)) %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done', collapse = F)) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/job_table_pair_peak_module.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/job_table_pair_peak_module.tsv')

# singles table -----------------------------------------------------------

singles_table_full <- filter(sample_table, sample_type != 'input', probe_type == 'single') %>% # remove input samples, samples with a single probe set (i.e. samples without an EVEN and ODD sample)
  group_by(species, gse, cell_line, probe_target, treatment1, treatment2, genotype) %>%
  add_tally() %>% # counting table according to the listed grouping
  mutate(pair_num = cur_group_id()) %>% # add a unique numeric identifier to each group
  ungroup %>%
  rowwise %>%
  mutate(
    pair_name = str_c(unlist(sapply(c(gse, cell_line, probe_target, treatment1, treatment2, genotype), FUN = na.omit)), collapse = '.') %>% # creating unique name identifier for pair
      sample_name_repair(),
    names_from = qq('pair_@{ifelse(probe_type == "single", yes = 1, no = 2)}')
  ) %>%
  select(gse, gsm, pair_name, pair_num, names_from, species, genome_assembly, target_transcript, cell_line, probe_target, rep_num, treatment1, treatment2, genotype) %>%
  pivot_wider(names_from = names_from, values_from = gsm) %>% # pivot wider to have each sample gsm in either pair_1 or pair_2 column
  mutate(pair_2 = NA)


singles_table <- singles_table_full %>%
  select(gse, pair_name, pair_num, species, genome_assembly, target_transcript, contains('pair_'))


# processing output of these scripts --------------------------------------
# analyze kmers -----------------------------------------------------------
# here we look at the kmer representation across peaks in both both paired and single samples.
# Kmer representation is shown for "intersect" and "union"(merging of the whole segment of intersecting peaks) for "even" and "odd" peak pairs.
# Kmer representation is shown for "published" peaks wherever available.

# creating single table with paired ("even" "odd" probes) and single peaks
pairs_singles_table <- bind_rows(
  singles_table_full,
  pair_table_full
  ) %>%
  pivot_longer(cols = matches('pair_[12]'), names_to = 'value', values_to = 'gsm')

# keeping only the primary published peaks - excluding peaks which are not processed etc.

primary_published <- published_table %>%
  select(sample, gsm) %>%
  dplyr::rename(published = sample) %>%
  separate_rows(gsm, sep = ',') %>%
  filter(!is.na(gsm)) # removing secondary published peaks [unprocessed but were left in the curated table]

#  input table which is used by the analyze kmer script
analyze_kmer_input_table <- left_join(pairs_singles_table, primary_published) %>%
  left_join(., sample_table_skim %>% select(gsm, probe_type)) %>%
  filter(!is.na(gsm)) %>%
  mutate(
    intersect = ifelse(probe_type != 'single', qq('@{pair_name}.intersect', collapse = F), NA),
    union = ifelse(probe_type != 'single', qq('@{pair_name}.union', collapse = F), NA)
  ) %>%
  pivot_wider(values_from = gsm, names_from = probe_type) %>%
  select(pair_name, species, even, odd, single, published, intersect, union) %>%
  pivot_longer(-c(species, pair_name), names_to = 'sample_type', values_to = 'sample') %>%
  distinct() %>%
  group_by(pair_name) %>%
  mutate(
    peak_directory = case_when(
      str_detect(sample_type, 'even|odd|single') ~ 'current',
      str_detect(sample_type, 'intersect|union') ~ 'pairs',
      sample_type == 'published' ~ 'published'
    )
  ) %>%
  ungroup %>%
  relocate(pair_name, sample, peak_directory, sample_type, species) %>%
  filter(!is.na(sample)) %>%
  group_by(pair_name) %>%
  mutate(
    group_type = ifelse(any(str_detect(sample_type, 'even|odd')), 'paired', 'single')
  ) %>%
  ungroup

# creating job table for kmer analysis
analyze_kmer_job_table <- analyze_kmer_input_table %>%
  mutate(probe_target = unlist(lapply(str_split(pair_name, '\\.'), '[', 3)) %>% sample_name_restore) %>%
  filter(!(sample_type == 'published' & str_detect(sample, probe_target, negate = T))) %>%
  rowwise %>%
  mutate(
    job_directory = qq('@{project_directory}/@{species}/peaks/@{peak_directory}/jobOutput')
  ) %>%
  ungroup %>%
  rowwise %>%
  mutate(
    ### kmer_analysis job columns
    kmer_analysis_script = ifelse(group_type == 'single',
                                 qq('@{project_directory}/code/analysis/kmer/kmer_analysis_single.R'),
                                 qq('@{project_directory}/code/analysis/kmer/kmer_analysis_paired.R')),
    kmer_analysis_args = qq('@{project_directory}/@{species}/plots/kmer/input/@{pair_name}.txt @{project_directory} @{project_directory}/@{species}/plots/kmer @{pair_name} 7 20 0,1'),
    kmer_analysis_job_name = qq('kmerAnalysis_@{pair_name}', collapse = F),
    kmer_analysis_command = qq('Rscript @{kmer_analysis_script} @{kmer_analysis_args}'),
    kmer_analysis_job = NA,
    kmer_analysis_output_directory = qq('@{project_directory}/@{species}/plots/kmer/jobs'),
    kmer_analysis_hours = 48,
    kmer_analysis_memory = ifelse(group_type == 'single', 100, 50),
    kmer_analysis_command_header = 'module load R/4.3.1-foss-2022b',
    kmer_analysis_dependency = NA
  ) %>%
  ungroup

analyze_kmer_job_table %>% 
  group_by(pair_name) %>%
  group_walk(~({
    .x %>%
      select(sample, peak_directory, sample_type, species) %>%
      write_tsv(qq('@{project_directory}/@{unique(.x$species)}/plots/kmer/input/@{.y$pair_name}.txt'))
  })) %>%
  ungroup %>% {
    bind_rows(
      extract_step(., "kmer_analysis", base_cols = pair_name:species)
    )
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  distinct() %>% # removing duplicated commands (in this case - longest kmer for published peak sets)
  mutate(
    span = ifelse(str_detect(job_name, 'bowtie'), TRUE, FALSE)
  ) %>%
  write_tsv(qq('@{project_directory}/commands/analyze_kmer_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/analyze_kmer_job_table.tsv')

# kmer GOI hits analysis --------------------------------------------------
# Analyzes kmer representation relative to the gene of interest (GOI) genomic region
# Uses the same input files as kmer_analysis but outputs to goi_hits_ratio/

kmer_goi_hits_job_table <- analyze_kmer_job_table %>%
  distinct(pair_name, species, group_type) %>%
  left_join(
    pairs_singles_table %>% distinct(pair_name, target_transcript),
    by = 'pair_name'
  ) %>%
  rowwise %>%
  mutate(
    goi_bed_exists = file.exists(qq('@{project_directory}/@{species}/transcripts/@{target_transcript}.bed'))
  ) %>%
  filter(goi_bed_exists) %>%
  select(-goi_bed_exists) %>%
  mutate(
    job_directory = qq('@{project_directory}/@{species}/plots/goi_hits_ratio/jobs'),
    ### kmer_goi_hits job columns
    kmer_goi_hits_script = qq('@{project_directory}/code/analysis/kmer/kmer_goi_hits_analysis.R'),
    kmer_goi_hits_args = qq('@{project_directory}/@{species}/plots/kmer/input/@{pair_name}.txt @{project_directory} @{project_directory}/@{species}/plots/goi_hits_ratio/ @{target_transcript} @{pair_name} 7 20 0,1'),
    kmer_goi_hits_job_name = qq('kmerGoiHits_@{pair_name}'),
    kmer_goi_hits_command = qq('Rscript @{kmer_goi_hits_script} @{kmer_goi_hits_args}'),
    kmer_goi_hits_job = NA,
    kmer_goi_hits_output_directory = job_directory,
    kmer_goi_hits_hours = 48,
    kmer_goi_hits_memory = ifelse(group_type == 'single', 100, 50),
    kmer_goi_hits_command_header = 'module load R/4.3.1-foss-2022b',
    kmer_goi_hits_dependency = NA
  ) %>%
  ungroup

kmer_goi_hits_job_table %>% {
  bind_rows(
    extract_step(., "kmer_goi_hits", base_cols = pair_name:species)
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
  write_tsv(qq('@{project_directory}/commands/kmer_goi_hits_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting kmer_goi_hits_job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/kmer_goi_hits_job_table.tsv')

# splitting kmer read intersection to chrX and the rest of the chromosomes
sample_table %>%
  filter(method != 'RAP', sample_type != 'input') %>%
  select(gse, gsm, gsm_input, run, read_level, sample_type, probe_target, probe_type, target_transcript, method, output_directory, species, genome_assembly, blacklist, genome_code, refseq_file, bowtie_build) %>%
  rowwise() %>%
  mutate(
    peak_directory = 'current',
    job_directory = qq('@{output_directory}/peaks/@{peak_directory}/jobOutput/'),
    chr_pattern = 'chrX'
  ) %>%
  rowwise %>%
  mutate(
    ### lk_read_intersection job columns - removing duplicated reads from .bam file
    lk_read_intersection_script = qq('@{project_directory}/code/analysis/reads/extract_kmer_intersecting_reads.sh '),
    lk_read_intersection_args = qq('@{project_directory}/@{species} @{peak_directory} @{gsm}'),
    lk_read_intersection_job_name = qq('lkReadIntersection_@{gsm}'),
    lk_read_intersection_command = qq('@{lk_read_intersection_script} @{lk_read_intersection_args}'),
    lk_read_intersection_job = NA,
    lk_read_intersection_dependency = qq('longestKmer_@{gsm}'),
    ### lk_read_intersection job columns
    lk_read_intersection_output_directory = job_directory,
    lk_read_intersection_hours = 48,
    lk_read_intersection_memory = 0.5,
    lk_read_intersection_command_header = NA,
    ### lk_read_intersection_by_chr job columns - removing duplicated reads from .bam file
    lk_read_intersection_by_chr_script = qq('@{project_directory}/code/analysis/reads/extract_kmer_intersecting_reads_by_chr.sh '),
    lk_read_intersection_by_chr_args = qq('@{project_directory}/@{species} @{peak_directory} @{gsm} @{chr_pattern}'),
    lk_read_intersection_by_chr_job_name = qq('lkReadIntersection_@{gsm}_@{chr_pattern}'),
    lk_read_intersection_by_chr_command = qq('@{lk_read_intersection_by_chr_script} @{lk_read_intersection_by_chr_args}'),
    lk_read_intersection_by_chr_job = NA,
    lk_read_intersection_by_chr_dependency = lk_read_intersection_job_name,
    ### lk_read_intersection_by_chr job columns
    lk_read_intersection_by_chr_output_directory = job_directory,
    lk_read_intersection_by_chr_hours = 48,
    lk_read_intersection_by_chr_memory = 0.5,
    lk_read_intersection_by_chr_command_header = NA,
    ### lk_read_flanking job columns - removing duplicated reads from .bam file
    lk_read_flanking_script = qq('@{project_directory}/code/analysis/reads/extract_kmer_flanking_reads.sh '),
    lk_read_flanking_args = qq('@{project_directory}/@{species} @{peak_directory} @{gsm} @{gse} @{genome_assembly}'),
    lk_read_flanking_job_name = qq('lkReadFlanking_@{gsm}'),
    lk_read_flanking_command = qq('@{lk_read_flanking_script} @{lk_read_flanking_args}'),
    lk_read_flanking_job = NA,
    lk_read_flanking_dependency = lk_read_intersection_job_name,
    ### lk_read_flanking job columns
    lk_read_flanking_output_directory = job_directory,
    lk_read_flanking_hours = 48,
    lk_read_flanking_memory = 0.5,
    lk_read_flanking_command_header = NA,
  ) %>%
  ungroup -> longest_kmer_job_table


longest_kmer_job_table %>% 
  select(-output_directory) %>% {
  bind_rows(
    extract_step(., "lk_read_intersection", pattern = "lk_read_intersection(?!_by_chr)", base_cols = gse:species),
    extract_step(filter(., method != 'ChIRP'), "lk_read_intersection_by_chr", base_cols = gse:species),
    extract_step(., "lk_read_flanking", base_cols = gse:species)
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
  write_tsv(qq('@{project_directory}/commands/longest_kmer_reads_job_table.tsv'), col_names = F, na = 'NA', escape = 'none')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/longest_kmer_reads_job_table.tsv')

# published peaks reads intersecting longest kmer -------------------------


published_table %>%
  filter(!is.na(gsm)) %>%
  # merging to keep only published peaks for which the probe sequences exist
  inner_join(., probe_table %>% distinct(gse, probe_target, species), by = c('gse', 'probe_target', 'species'), multiple = 'all') %>%
  select(sample, species, gsm) %>%
  mutate(peak_file_exists = file.exists(qq('@{project_directory}/@{species}/peaks/published/peaks/@{sample}.bed', collapse = F))) %>%
  # keeping only samples with published peak which has been curated as a consensus (Jpx for example, has ones per treatment)
  filter(peak_file_exists) %>%
  # removing peak_file_exists column
  select(-peak_file_exists) %>%
  # splitting GSM accessions which make up the published peak so that each can be processed relative to the published LK
  separate_rows(gsm, sep = ',') %>%
  rowwise() %>%
  mutate(
    peak_directory = 'published',
    output_directory = qq('@{project_directory}/@{species}'),
    job_directory = qq('@{output_directory}/peaks/@{peak_directory}/jobOutput'),
    ### lk_read_intersection job columns - removing duplicated reads from .bam file
    lk_read_intersection_script = qq('@{project_directory}/code/analysis/reads/extract_kmer_intersecting_reads.sh '),
    lk_read_intersection_args = qq('@{project_directory}/@{species} @{peak_directory} @{gsm} @{sample}'),
    lk_read_intersection_job_name = qq('lkReadIntersection_@{sample}__@{gsm}'),
    lk_read_intersection_command = qq('@{lk_read_intersection_script} @{lk_read_intersection_args}'),
    lk_read_intersection_job = NA,
    lk_read_intersection_dependency = qq('longestKmer_@{sample}'),
    ### lk_read_intersection job columns
    lk_read_intersection_output_directory = job_directory,
    lk_read_intersection_hours = 48,
    lk_read_intersection_memory = 0.5,
    lk_read_intersection_command_header = NA
  ) -> longest_kmer_published_job_table


longest_kmer_published_job_table %>% {
  bind_rows(
    extract_step(., "lk_read_intersection", pattern = "lk_read_intersection(?!_by_chr)"),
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
  write_tsv(qq('@{project_directory}/commands/longest_kmer_reads_published_job_table.tsv'), col_names = F, na = 'NA', escape = 'none')

qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/longest_kmer_reads_published_job_table.tsv')


# motif across transcript plots -------------------------------------------

# Build table combining current non-input samples and published samples
# This table lists all sample-transcript combinations that should be plotted
motif_transcript_table <- bind_rows(
  published_table %>%
    select(gse, sample, species, target_transcript, probe_target, peak_directory) %>%
    mutate(probe_type = 'all'),
  job_table %>%
    filter(sample_type != 'input') %>%
    select(gse, gsm, species, target_transcript, probe_target, probe_type) %>%
    dplyr::rename(sample = gsm) %>%
    mutate(peak_directory = 'current')
)

# Find transcripts that have associated FASTA files
target_transcript_table <- tibble(
  transcript_file = list.files(
    path = list.dirs(qq('@{project_directory}'), recursive = FALSE) %>% file.path('transcripts'),
    pattern = '\\.fa$', full.names = TRUE
  )
) %>%
  mutate(
    species = str_extract(transcript_file, '(?<=/)[^/]+(?=/transcripts/)'),
    target_transcript = str_extract(transcript_file, '(?<=/)[^/]+(?=\\.fa$)')
  ) %>%
  select(-transcript_file)

# Keep only samples with a matching transcript FASTA, then write input tables and build job table
motif_transcript_job_table <- inner_join(motif_transcript_table, target_transcript_table, by = c('species', 'target_transcript')) %>%
  group_by(gse, target_transcript, species) %>%
  group_modify(~{
    # Write input table for this gse/target_transcript group
    input_file <- qq('@{project_directory}/@{.y$species}/plots/motif_across_transcripts/input/@{.y$gse}.@{.y$target_transcript}.txt')
    dir.create(dirname(input_file), recursive = TRUE, showWarnings = FALSE)
    .x %>%
      mutate(gse = .y$gse, target_transcript = .y$target_transcript, species = .y$species) %>%
      write_tsv(file = input_file, col_names = TRUE)
    # Return one row per motif program for this group
    tibble(motif_program = c('streme', 'homer'))
  }) %>%
  ungroup %>%
  rowwise %>%
  mutate(
    input_file = qq('@{project_directory}/@{species}/plots/motif_across_transcripts/input/@{gse}.@{target_transcript}.txt'),
    output_directory = qq('@{project_directory}/'),
    job_directory = qq('@{project_directory}/@{species}/jobs/'),
    cutoff = '-Inf',
    motif_transcript_plot_job_name = qq('motiftranscriptPlot_@{motif_program}_@{gse}.@{target_transcript}'),
    motif_transcript_plot_command = qq('Rscript @{project_directory}/code/plots/plot_motif_across_transcript.R @{input_file} @{output_directory} @{motif_program} @{cutoff}'),
    motif_transcript_plot_job = NA,
    motif_transcript_plot_dependency = NA,
    motif_transcript_plot_output_directory = job_directory,
    motif_transcript_plot_hours = 4,
    motif_transcript_plot_memory = 4,
    motif_transcript_plot_command_header = 'module load R/4.3.1-foss-2022b'
  ) %>%
  ungroup

motif_transcript_job_table %>% {
  bind_rows(
    extract_step(., "motif_transcript_plot", base_cols = gse:motif_program)
  )
  } %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  write_tsv(qq('@{project_directory}/commands/motif_transcript_plot_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting motif_transcript_plot_job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/motif_transcript_plot_job_table.tsv')

# antisense/sense probe overlap analysis -----------------------------------
# Analyzes overlap between peaks called with sense probes (targeting the RNA)
# and antisense probes (control probes that cannot bind the RNA but should bind the same DNA)
# This identifies samples with AS-control rna_type and pairs them with their sense counterparts

antisense_sense_input_table <- sample_table %>%
  select(gse, gsm, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method, rna_type) %>%
  group_by(gse, target_transcript, treatment1, treatment2, genotype) %>%
  filter(any(rna_type == 'AS-control')) %>%
  mutate(
    antisense_gsm = str_c(gsm[rna_type == 'AS-control'], collapse = ','),
    sense_gsm = str_c(gsm[rna_type != 'AS-control' & sample_type != 'input'], collapse = ','),
    peak_directory = 'current'
  ) %>%
  ungroup %>%
  filter(rna_type == 'AS-control') %>%
  separate_rows(sense_gsm, sep = ',') %>%
  filter(sense_gsm != '') %>%
  select(species, gse, antisense_gsm, sense_gsm, target_transcript, peak_directory)

# Write input and run shell script per species
for (sp in unique(antisense_sense_input_table$species)) {
  sp_input <- antisense_sense_input_table %>% filter(species == sp)

  input_path <- qq('@{project_directory}/@{sp}/plots/antisense_probes/antisense_sense_input.tsv')
  output_path <- qq('@{project_directory}/@{sp}/plots/antisense_probes/antisense_sense_output.tsv')

  dir.create(dirname(input_path), recursive = TRUE, showWarnings = FALSE)
  write_tsv(sp_input, input_path)

  antisense_command <- qq('@{project_directory}/code/analysis/other/antisense_sense_overlap.sh @{input_path} @{output_path} @{project_directory}')
  info_message(sprintf("Running antisense/sense overlap for %s", sp), SCRIPT_NAME)
  print(antisense_command)
  system(antisense_command)
}
