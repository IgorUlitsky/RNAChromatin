#!/usr/bin/env Rscript
# =============================================================================
# Script: data_preparation.R
# Description: Data preparation script for the RNAChromatin analysis pipeline. This
#              script should be run before the main pipeline to:
#              1. Download and parse SRA metadata for samples
#              2. Generate sample information tables
#              3. Create probe FASTA files for target transcript of each study
#              4. Generate dinucleotide-shuffled probe controls
#              5. Link and verify reference genome files
#              6. Create auxiliary files (chromosome names, sizes)
#              7. Generate target transcript coordinate files
#
# Author: Micah Goldrich
# Date: 2026-02-10
#
# Usage: Run interactively in R/RStudio or source the script
#        Requires manual curation of input files beforehand
#
# Required Input Files:
#   - input/srr_list.txt: List of SRR accessions to process
#   - input/config.xlsx: Species configuration (genome paths, assemblies)
#   - input/sample_runs_curated.tsv: Same as sample_runs.tsv with curated data. Used for 
#     generating the sample level (GSM) table.
#   - input/probes.xlsx: Probe sequences for each study
#   - {species}/transcripts/txCoords12.bed: Target transcript coordinates (manually curated)
#
# Output Files:
#   - input/sample_*.xml: Downloaded SRA metadata
#   - input/sample_runs.tsv: Raw sample table (sequencing run level; needs manual curation)
#   - input/sample_table_full.tsv: Raw sample table (GSM sample level; needs manual curation)
#     After sorting and curating the sample metadata, and validating input samples. This file
#     is copied to a sample_table.xlsx for processing in pipeline_orchestrator.R 
#     (repeats, input samples validated etc.)
#   - {species}/probes/*.fa: Probe FASTA files (generated from manually curated probe table)
#   - {species}/probes/*.shuffle.{1-10}.fa: Dinucleotide-shuffled controls
#   - {species}/auxiliary/{assembly}_chr.txt: Chromosome names
#   - {species}/auxiliary/{assembly}.chrom.sizes: Chromosome sizes
#   - transcript fasta files generated from
#
# Workflow:
#   1. Fetch SRA metadata using NCBI E-utilities (efetch)
#   2. Parse XML to extract sample attributes
#   3. Save uncurated table -> User must manually curate
#   4. After curation, generate probe FASTA files
#   5. Create shuffled probe controls (for statistical comparison)
#   6. Set up reference file links and generate auxiliary files
#
# Dependencies: stringr, tidyr, dplyr, magrittr, XML, reutils, readr,
#               GetoptLong, readxl, Biostrings
# =============================================================================

# -----------------------------------------------------------------------------
# 1. LIBRARY LOADING
# -----------------------------------------------------------------------------

library(stringr)
library(tidyr)
library(dplyr)
library(magrittr)
library(XML)
library(reutils)
library(readr)
library(GetoptLong)
library(ssh)

# =============================================================================
# SCRIPT CONTEXT
# =============================================================================
SCRIPT_NAME <- "data_preparation.R"

# -----------------------------------------------------------------------------
# 2. DIRECTORY SETUP
# -----------------------------------------------------------------------------

# Source configuration file for external tool paths
# Determine script directory: works when sourced, run via Rscript, or run interactively
script_dir <- tryCatch(
  dirname(sys.frame(1)$ofile),
  error = function(e) dirname(rstudioapi::getSourceEditorContext()$path)
)
source(file.path(script_dir, "../config/paths.R"))

# Set the base project directory from config
project_directory <- CHIRP_PROJECT_DIR

# Load utility functions first (includes validation helpers)
source(qq('@{project_directory}/code/utils/functions.R'))

# Validate and create base directory
info_message("Starting data preparation", SCRIPT_NAME)
info_message(sprintf("Project directory: %s", project_directory), SCRIPT_NAME)

if (!dir.exists(project_directory)) {
  info_message(sprintf("Creating project directory: %s", project_directory), SCRIPT_NAME)
  dir.create(project_directory, recursive = TRUE)
}
setwd(project_directory)

# Create required subdirectories
required_dirs <- c("input", "commands")
for (d in required_dirs) {
  validate_dir_exists(file.path(project_directory, d), d, SCRIPT_NAME, create = TRUE)
}

# Check if config file exists - if not, provide helpful message
config_path <- qq('@{project_directory}/input/config.xlsx')
if (!file.exists(config_path)) {
  stop_error(
    paste0("Configuration file not found: ", config_path, "\n",
           "  Please create this file using the template at:\n",
           "  code/data/templates/config_template.tsv\n",
           "  See code/data/templates/README.md for instructions."),
    SCRIPT_NAME
  )
}

# Read and validate configuration table
config_table <- readxl::read_xlsx(path = config_path, sheet = 'species_config')
required_config_cols <- c("species", "genome_assembly", "genome_fasta", "bowtie_build", "blacklist", "genome_code")
validate_required_columns(config_table, required_config_cols, "config.xlsx", SCRIPT_NAME)
validate_not_empty(config_table, "config.xlsx", SCRIPT_NAME)

info_message(sprintf("Loaded configuration for %d species: %s",
                     nrow(config_table), paste(config_table$species, collapse = ", ")), SCRIPT_NAME)

## ---- preparation of data frame for SRR information ---------------------
# reading a file with the SRR accessions of interest
srr <- read_table(qq('@{project_directory}/input/srr_list.txt'), col_names = 'srr') %>%
  pull()

# initiating empty table
sample_table <- tibble()
# looping across SRR accession and extracting information regarding samples
for(i in 1:ceiling(length(srr)/100)){
  # looping across 100 SRR accession in a go due to limitations on number of requests per efetch query
  last_round <- ceiling(length(srr)/100) == i
  start <- (i-1)*100+1
  end <- ifelse(last_round, yes = length(srr), no = i*100)
  # fetching data regarding the SRR accessions
  print(qq('preparing samples: @{start} to @{end}'))
  srr_url <- reutils::getUrl(efetch(uid = srr[start:end], db = 'sra', retmode = 'xml'))
  download.file(srr_url, qq('@{project_directory}/input/sample_@{i}.xml'))
  srr_info <- xmlParse(file = qq('@{project_directory}/input/sample_@{i}.xml'))
  # creating temporary table with desired information from the fetched SRR accession data
  sample_table_temp <- tibble(
    tag = xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE/TAG'),
    value = xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/SAMPLE/SAMPLE_ATTRIBUTES/SAMPLE_ATTRIBUTE/VALUE')
  )
  # different samples have different data categories, this a count of how many rows of data per each sample
  rep_num <- rev(diff(c(0,str_which(rev(sample_table_temp$tag), pattern = 'source_name')))) # number of rows for each SRR (run) in sample_table_temp
  # converting previous table into a wider and organized table
  sample_table_temp <- sample_table_temp %>%
    mutate(
      study = rep(xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/STUDY/IDENTIFIERS/PRIMARY_ID'), rep_num),
      species = rep(xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/SAMPLE/SAMPLE_NAME/SCIENTIFIC_NAME'), rep_num),
      sample = rep(xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/EXPERIMENT/DESIGN/SAMPLE_DESCRIPTOR/IDENTIFIERS/PRIMARY_ID'), rep_num),
      experiment = rep(xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/EXPERIMENT/IDENTIFIERS/PRIMARY_ID'), rep_num),
      gse = rep(xvalue(srr_info,path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/STUDY/IDENTIFIERS/EXTERNAL_ID') %>% grep(pattern = '^GSE', value = T), rep_num),
      gsm = rep(xvalue(srr_info,'//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/SAMPLE/IDENTIFIERS/EXTERNAL_ID') %>% grep(pattern = '^GSM', value = T), rep_num),
      run = rep(
        xpathSApply(srr_info, "//EXPERIMENT_PACKAGE", function(node) {
          # Search specifically inside this node to keep runs grouped with their sample
          # multiple SRR accessions can belong to the same sample
          runs <- xpathSApply(node, ".//RUN/IDENTIFIERS/PRIMARY_ID", xmlValue)
          paste(runs, collapse = ' ')
        }),
        rep_num
      ),
      sample_title = rep(xvalue(srr_info, path = '//EXPERIMENT_PACKAGE_SET/EXPERIMENT_PACKAGE/SAMPLE/TITLE'), rep_num),
      read_level = rep(xpathSApply(srr_info, '//LIBRARY_LAYOUT', function(x) xmlName(xmlChildren(x)[[1]])), rep_num),
    )
  # binding current loops table to the cumulative table of previous loops
  sample_table <- bind_rows(sample_table, sample_table_temp)
}

# converting the tag and value of the previous sample_table into a wider table

sample_table_wide <- sample_table %>%
  # separate_rows(run, sep = ';', convert = T) %>%
  distinct() %>%
  tidyr::pivot_wider(names_from = tag, values_from = value, names_repair = 'unique') %>%
  arrange(gse, gsm) %>%
  mutate(
    species = case_when( # converting species scientific names into the common names
      species == 'Homo sapiens' ~ 'human',
      species == 'Mus musculus' ~ 'mouse'
    ),
    read_level = str_to_lower(read_level) # making read level lower case: single | paired
  )

# writing wide sample_table to a tsv file
# from this point on, this table is manually curated to a uniform format
# this includes renaming, adding treatment information, and pruning of unnecessary data among other things
# see chirp_analysis_tutorial.docx for more information

write_tsv(sample_table_wide, file = qq('@{project_directory}/input/sample_runs.tsv'))

## reading curated sample (GSM) table --------------------------------------

## ---- curated data frame of samples ---------------------

# curated data frame for GSM information curated and edited based on sample_table_wide
# assigning gsm input can be done semi-automatically with this code below though
# still requires some manual curation
# see chirp_analysis_tutorial.docx for a detailed explanation

# code for adding input samples programatically
# reading excel file based on sample_table_wide, to which info has been manually curated
sample_table <- read_tsv(file = qq('@{project_directory}/input/sample_runs_curated.tsv')) %>%
  # grouping samples to count the number of repeats of a given experimental setup
  group_by(study, cell_line, probe_target, probe_type, sample_type, treatment1, treatment2, genotype) %>%
  mutate(
    gsm_reps = str_c(gsm, collapse = ' '),
    rep_num = 1:n()
    ) %>%
  ungroup %>%
  # grouping samples to add the gsm input samples for each sample. requires curation
  # see chirp_analysis_tutorial.docx for a detailed explanation
  group_by(gse, cell_line, treatment1, genotype) %>%
  mutate(
    gsm_input = str_c(gsm[str_which(sample_type, pattern = 'input')], collapse = ' ')
  ) %>%
  dplyr::relocate(gsm_input ,.after = gse) %>%
  ungroup %>%
  mutate(
    # adding the link for the gse accession for easy access
    gse_accession = qq('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=@{gse}', collapse = F),
    gsm_accession = qq('https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=@{gsm}', collapse = F),
  ) %>%
  # merging sample_table with the config file, and assigning output directory according to species
  left_join(., config_table, by = 'species') %>%
  mutate(output_directory = qq('@{project_directory}/@{species}/', collapse = F))

write_tsv(sample_table, file = qq('@{project_directory}/input/sample_table_full.tsv'))

# this file requires further curation (specifically of input samples)
# after curation the new file - sample_table.xlsx - is used in the pipeline_orchestrator.R script

# sample_table_skim - skimmed down table for easy reference
sample_table_skim <- sample_table %>%
  select(gse, gsm, read_level, cell_line, probe_target, probe_type, target_transcript, sample_type, treatment1, treatment2, genotype, species, method)

## ---- SRR accession downloading -----------------------------------------------
# creating job table to download the SRR reads
job_table <- sample_table_wide %>%
  separate_rows(run, sep = ' ', convert = T) %>%
  select(gse, run, read_level, species) %>%
  rowwise() %>%
  mutate(
    output_directory = qq('@{project_directory}/@{species}', collapse = F),
    # defining job directory and peak suffix
    job_directory = qq('@{output_directory}/jobs'),
    ## ----- job commands ---------
    ### fastq_dump job columns - job to download the SRR read files
    # For single-end: rename <SRR>_1.fastq.gz to <SRR>.fastq.gz after download,
    # since --split-files always appends _1. This distinguishes single-end from
    # paired-end files on disk and matches the bowtie input expected by pipeline_orchestrator.R
    fastq_dump_job_name = qq('fastqDump_@{run}'),
    fastq_dump_command = case_when(
      read_level == 'single' ~ qq("fastq-dump --split-files --split-spot --gzip --outdir @{output_directory}/reads/ -A @{run} && mv @{output_directory}/reads/@{run}_1.fastq.gz @{output_directory}/reads/@{run}.fastq.gz"),
      read_level == 'paired' ~ qq("fastq-dump --split-files --split-spot --gzip --outdir @{output_directory}/reads/ -A @{run}")
    ),
    fastq_dump_job = NA,
    fastq_dump_dependency = NA,
    ## ------- job technical information ---------

    ### fastq_dump job columns
    fastq_dump_output_directory = job_directory,
    fastq_dump_hours = 48,
    fastq_dump_memory = 8,
    fastq_dump_cores = 4,
    fastq_dump_command_header = 'module load SRA-Toolkit/3.0.10-gompi-2023a'
  ) %>%
  ungroup

job_table %>%
  select(-output_directory) %>%
  bind_rows(
    extract_step(., "fastq_dump", base_cols = gse:fastq_dump_command_header)
  ) %>%
  filter(!is.na(command)) %>%
  rowwise %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  write_tsv(qq('@{project_directory}/commands/download_srr_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/download_srr_job_table.tsv')


## ---- probe preparation ---------------------

probe_table <- readxl::read_xlsx(qq('@{project_directory}/input/probes.xlsx'), sheet = 'probes') %>%
  select(-probe_name_original) %>%
  mutate(probe_length = nchar(probe_sequence)) %>%
  relocate(probe_length, .after = probe_sequence) %>%
  arrange(gse, probe_target, probe_types, probe_name_rep, desc(level)) %>%
  rowwise %>%
  mutate(
    probe_name = str_c(probe_target, '.', probe_name_rep),
    target_type = ifelse(probe_target == 'LacZ', 'control', 'treatment'),
    probe_file = qq("@{gse}.@{str_replace_all(probe_target, pattern = ' ', '_')}.@{level}.probes.fa")
  ) %>%
  ungroup

# writing fasta files for the different probes
probe_table %>%
  group_by(probe_file) %>%
  group_walk(
    ~({
      probe_directory <- qq('@{project_directory}/@{unique(.x$species)}/probes/')
      probe_sequence <- .x$probe_sequence
      names(probe_sequence) <- .x$probe_name
      probe_fasta <- Biostrings::DNAStringSet(probe_sequence)
      if (!file.exists(qq('@{probe_directory}/@{pull(.y)}'))) {
        print(qq('creating fasta for @{pull(.y)}'))
        Biostrings::writeXStringSet(x = probe_fasta, filepath = qq('@{probe_directory}/@{pull(.y)}'))
      } else {
        print(qq('fasta file for @{pull(.y)} exists'))
      }
    })
  )

# creating dinucleotide shuffles of probe fastas via job table submission
# RAP probes are excluded - they require a different shuffling approach.
# RAP probes overlap extensively; shuffling them individually would artificially 
# inflate unique k-mer counts. To maintain realistic sequence complexity:
# 1. Shuffle the entire Xist transcript (dinucleotide-preserving).
# 2. Map original probe coordinates onto the shuffled transcript to extract 
#    "shuffled" probe sequences
shuffle_job_table <- probe_table %>%
  left_join(., sample_table_skim %>% select(gse, method) %>% distinct()) %>%
  filter(method != 'RAP') %>%
  distinct(probe_file, species) %>%
  rowwise() %>%
  mutate(
    probe_directory = qq('@{project_directory}/@{species}/probes'),
    probe_prefix = str_replace(probe_file, '\\.fa$', ''),
    output_directory = qq('@{project_directory}/@{species}/jobs'),
    shuffle_job_name = qq('shuffleProbes_@{probe_prefix}'),
    shuffle_command = qq('for i in {1..10}; do @{SHUFFLE_SEQUENCES_TOOL} @{probe_directory}/@{probe_file} @{probe_directory}/@{probe_prefix}.shuffle.\\$i.fa DINUC_SHUFFLE; done'),
    shuffle_dependency = NA,
    shuffle_output_directory = output_directory,
    shuffle_hours = 1,
    shuffle_memory = 0.5,
    shuffle_command_header = 'module load Java/11.0.20'
  ) %>%
  ungroup

shuffle_job_table %>%
  bind_rows(
    extract_step(., "shuffle", base_cols = probe_file:species)
  ) %>%
  filter(!is.na(command)) %>%
  rowwise() %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  write_tsv(qq('@{project_directory}/commands/shuffle_probes_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/shuffle_probes_job_table.tsv')

## ---- linking, verifying, and generating auxiliary files to the auxiliary directory ---------------------

for(i in config_table$species){
  print(i)
  # converting the columns in the table to vectors
  config_table %>%
    filter(species == i) %>%
    list2env(as.list(.), envir = .GlobalEnv)
  # linking genome fasta file to species auxiliary directory
  if(qq('@{project_directory}/@{species}/auxiliary/@{basename(genome_fasta)}') == genome_fasta){
    print('genome fasta file listed in proper directory... not linking the file')
  } else {
    print(qq('linking genome fasta file to @{project_directory}/@{species}/auxiliary/'))
    system(qq('ln -rs @{genome_fasta} @{project_directory}/@{species}/auxiliary/@{basename(genome_fasta)}'))
  }

  # creating file of chromosome names
  if(file.exists(qq('@{project_directory}/@{species}/auxiliary/@{genome_assembly}_chr.txt'))){
    print('chromosome names file exists')
  } else {
    print(qq('creating chromosome names file'))
    system(qq('grep \'>\' @{genome_fasta} | awk -F \'>\' \'{print $2}\' > @{project_directory}/@{species}/auxiliary/@{genome_assembly}_chr.txt'))
  }
  
  # creating file listing chromosome length (number of letters that appear in the fasta file)
  if(file.exists(qq('@{project_directory}/@{species}/auxiliary/@{genome_assembly}.chrom.sizes'))){
    print('chromosome length file exists')
  } else {
    print(qq('creating chromosome length file'))
    system(qq("cat @{genome_fasta} | awk '$0 ~ \">\" {if (NR > 1) {print c;} c=0;printf substr($0,2,100) \"\\t\"; } $0 !~ \">\" {c+=length($0);} END { print c; }' | sort -V > @{project_directory}/@{species}/auxiliary/@{genome_assembly}.chrom.sizes"))
  }
}



# transcript preparation ------------------------------------------------------

# transcripts are produced from a bed12 file called txCoords12.bed which is found in each of
# the species auxiliary directory.
# This information had been gathered by extracting information regarding the targeted transcript
# from any available information (paper, probe BLAT alignment to the genome, primers etc.)
# See chirp_analysis_tutorial.docx for more information

# To assist with identifying the target transcript, we BLAT all probe sequences of a given study's transcript to the genomes
# certain studies have even, odd and single (a single set containing all probes used in even and odd samples).
# to simplify this next step, even and odd probes will not be written for studies and probe target combinations with such a setup

# blat command options identical to the default ones used by UCSC genome browser
blat_command <- 'blat -stepSize=5 -repMatch=2253 -minScore=20 -minIdentity=0'
# BLATing probes to the genome
probe_table %>%
  distinct(gse, probe_sequence, probe_target, target_transcript, species) %>%
  group_by(gse, probe_target, target_transcript, species) %>%
  mutate(
    probe_name_rep = 1:n()
  ) %>%
  ungroup %>%
  mutate(
    probe_name = str_c(probe_target, '.', probe_name_rep), # creating name for each probe sequence
    gse_target_probe = qq("@{gse}.@{str_replace_all(probe_target, pattern = ' ', '_')}", collapse = F),
    probe_file = qq("@{gse_target_probe}.probes.fa", collapse = F) # removing empty spaces from transcripts name to eliminate problematic filenames
  ) %>%
  left_join(., config_table %>% select(species, genome_assembly)) %>%
  group_by(gse, probe_target, species, genome_assembly, probe_file, gse_target_probe) %>%
  mutate(
    group_id = cur_group_id()
  ) %>%
  group_walk(
    ~({
      # writing probe sequences to a single fasta file
      probe_blat_directory <- qq('@{project_directory}/@{unique(.y$species)}/probes/blat/') # output folder
      blat_output_file <- qq('@{probe_blat_directory}/blat_genome/@{unique(.y$gse)}.@{unique(.y$probe_target)}.@{unique(.y$genome_assembly)}.psl')
      #
      probe_sequence <- .x$probe_sequence
      names(probe_sequence) <- .x$probe_name
      probe_fasta <- Biostrings::DNAStringSet(probe_sequence)
      # creating fasta of probes
      if(!file.exists(qq('@{probe_blat_directory}/@{.y$probe_file}'))){ # only create fasta if it does not already exist
        print(qq('creating @{probe_blat_directory}/@{.y$probe_file}'))
        Biostrings::writeXStringSet(x = probe_fasta, filepath = qq('@{probe_blat_directory}/@{.y$probe_file}'))
      }

      # job table for BLATing probe sequences to the genome
      # BLATing probes for study-probe_target combinations across the appropriate genome
      # using default BLAT parameters used in the UCSC browser BLAT
      job_table <- tibble(
        output_directory = qq('@{project_directory}/@{.y$species}/', collapse = F),
        # defining job directory and peak suffix
        job_directory = qq('@{output_directory}/jobs'),
        ## ----- job commands ---------
        ### probe_blat_genome job columns - job to download the SRR read files
        probe_blat_genome_command_input = qq('@{output_directory}/auxiliary/@{unique(.y$genome_assembly)}.fa @{probe_blat_directory}/@{.y$probe_file}'),
        probe_blat_genome_command_output = blat_output_file,
        probe_blat_genome_command = qq('@{blat_command} @{probe_blat_genome_command_input} @{probe_blat_genome_command_output}'),
        probe_blat_genome_job_name = qq("probeBlatGenome_@{.y$gse_target_probe}"),# job name of probe_blat_genome job
        probe_blat_genome_job = NA,
        probe_blat_genome_dependency = NA,
        ## ------- job technical information ---------

        ### probe_blat_genome job columns
        probe_blat_genome_output_directory = job_directory,
        probe_blat_genome_hours = 48,
        probe_blat_genome_memory = 8,
        probe_blat_genome_command_header = 'module load BLAT/3.7-GCC-11.3.0'
        ) %>%
        ungroup

      is_new <- unique(.x$group_id) != 1

      job_table %>%
        bind_rows(
          extract_step(., "probe_blat_genome")
        ) %>%
        filter(!is.na(command)) %>%
        rowwise %>%
        mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
        ungroup %>%
        select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
        write_tsv(qq('@{project_directory}/commands/probe_blat_genome_job_table.tsv'), col_names = F, na = 'NA', append = is_new)
    })
  )

# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/probe_blat_genome_job_table.tsv')

## reading BLAT results ---------------------------------------------------
# this is helpful for locating the target transcript of the probes

probe_table %>%
  distinct(gse, probe_sequence, probe_target, target_transcript, species) %>%
  group_by(gse, probe_target, target_transcript, species) %>%
  mutate(
    probe_name_rep = 1:n()
  ) %>%
  ungroup %>%
  mutate(
    probe_name = str_c(probe_target, '.', probe_name_rep), # creating name for each probe sequence
    gse_target_probe = qq("@{gse}.@{str_replace_all(probe_target, pattern = ' ', '_')}", collapse = F),
    probe_file = qq("@{gse_target_probe}.probes.fa", collapse = F) # removing empty spaces from transcripts name to eliminate problematic filenames
  ) %>%
  left_join(., config_table %>% select(species, genome_assembly)) %>%
  group_by(gse, probe_target, species, genome_assembly, probe_file, gse_target_probe) %>%
  group_walk(
    ~({
    probe_blat_directory <- qq('@{project_directory}/@{unique(.y$species)}/probes/blat/') # output folder
    blat_cols <- c('match', 'mismatch', 'rep_match', 'ns', 'q_gap_count', 'q_gap_bases', 't_gap_count', 't_gap_bases', 'strand', 'q_name', 'q_size', 'q_start', 'q_end', 't_name', 't_size', 't_start', 't_end', 'block_count', 'block_sizes', 'q_starts', 't_starts')
    blat_output_file <- qq('@{probe_blat_directory}/blat_genome/@{unique(.y$gse)}.@{unique(.y$probe_target)}.@{unique(.y$genome_assembly)}.psl')
    # opening processed BLAT psl file if it exists
    if(file.exists(blat_output_file)){
      read_tsv(blat_output_file, skip = 5, col_names = blat_cols) %>%
        arrange(t_name, strand, t_start) %>%
        group_by(t_name, strand) %>%
        mutate(
          lagger = t_start-lag(t_start),
          leader = lead(t_start)-t_start
        ) %>%
        ungroup %>%
        rowwise %>%
        mutate(
          close = any(between(lagger, 0, 50000), between(leader, 0, 50000), na.rm = T)
        ) %>%
        ungroup %>%
        mutate(first_sequence = ifelse(is.na(lagger) | lagger > 50000, row_number(), NA)) %>%
        fill(first_sequence, .direction = 'down') %>%
        group_by(t_name, strand, first_sequence) %>%
        mutate(
          consecutive_close = rep(rle(close)[['lengths']], rle(close)[['lengths']]),
          probes_detected = length(unique(q_name))
        ) %>%
        ungroup %>%
        filter(probes_detected == max(probes_detected)) %>%
        View(title = qq('top blat_@{unique(.y$gse)}.@{unique(.y$probe_target)}.@{unique(.y$genome_assembly)}'))
    } else {
      print('probe BLAT file to the genome does not exist for @{unique(.y$gse)}.@{unique(.y$probe_target)}.@{unique(.y$genome_assembly)}')
    }
  }))

# generating fasta files from txCoords12.bed ------------------------------

config_table %>%
  group_by(species, genome_assembly) %>%
  group_walk(
    ~({
    # run the following code if it can be run within this script
    print(qq('@{project_directory}/code/preparation/transcript_preparation.sh @{project_directory}/@{.y$species} @{.y$genome_assembly}'))
    system(qq('@{project_directory}/code/preparation/transcript_preparation.sh @{project_directory}/@{.y$species} @{.y$genome_assembly}'))
  })
  )

# RAP probe positional shuffling ------------------------------------------
# RAP probes require a different shuffling approach than dinucleotide shuffling:
# the transcript is shuffled, and probes are extracted from the shuffled transcript
# at the same positions where they originally mapped. This preserves probe layout
# while randomizing the underlying sequence.
rap_shuffle_job_table <- probe_table %>%
  left_join(., sample_table_skim %>% select(gse, method) %>% distinct()) %>%
  filter(method == 'RAP', target_transcript == 'Xist', gse == 'GSE137305') %>%
  distinct(probe_file, species, target_transcript) %>%
  rowwise() %>%
  filter(file.exists(qq('@{project_directory}/@{species}/transcripts/@{target_transcript}.fa'))) %>%
  mutate(
    probe_directory = qq('@{project_directory}/@{species}/probes'),
    transcript_fasta = qq('@{project_directory}/@{species}/transcripts/@{target_transcript}.fa'),
    probe_fasta = qq('@{probe_directory}/@{probe_file}'),
    probe_prefix = str_replace(probe_file, '\\.fa$', ''),
    output_directory = qq('@{project_directory}/@{species}/jobs'),
    rap_shuffle_job_name = qq('rapShuffle_@{probe_prefix}'),
    rap_shuffle_command = qq('@{project_directory}/code/preparation/shuffle_probes_positional.sh @{transcript_fasta} @{probe_fasta}'),
    rap_shuffle_dependency = NA,
    rap_shuffle_output_directory = output_directory,
    rap_shuffle_hours = 4,
    rap_shuffle_memory = 2,
    rap_shuffle_command_header = 'module load Java/21.0.2 BEDTools/2.30.0-GCC-10.2.0 bedops/2.4.41 BLAT/3.7-GCC-11.3.0'
  ) %>%
  ungroup

rap_shuffle_job_table %>%
  bind_rows(
    extract_step(., "rap_shuffle", base_cols = probe_file:target_transcript)
  ) %>%
  filter(!is.na(command)) %>%
  rowwise() %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done')) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  write_tsv(qq('@{project_directory}/commands/rap_shuffle_probes_job_table.tsv'), col_names = F, na = 'NA')

# Command for submitting rap_shuffle_job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/rap_shuffle_probes_job_table.tsv')

# BLATing probes to transcript --------------------------------------------
probe_table %>%
  distinct(gse, probe_target, target_transcript, level, species, probe_file) %>%
  mutate(
    transcript_file_exists = file.exists(qq('@{project_directory}/@{species}/transcripts/@{target_transcript}.fa', collapse = F))
  ) %>%
  # keeping only probes for which a transcript exists ("random" probes do not have a transcript)
  filter(transcript_file_exists) %>%
  mutate(
    probe_directory = qq('@{project_directory}/@{species}/probes/', collapse = F), # species level probe directory
    probe_blat_directory = qq('@{probe_directory}/blat/', collapse = F), # species level probe BLAT directory
    gse_target_level_probe = qq("@{gse}.@{str_replace_all(probe_target, pattern = ' ', '_')}.@{level}", collapse = F),
    probe_file = qq("@{gse_target_level_probe}.probes.fa", collapse = F), # removing empty spaces from transcripts name to eliminate problematic filenames
    output_directory = qq('@{project_directory}/@{species}/', collapse = F),
    # defining job directory and peak suffix
    job_directory = qq('@{output_directory}/jobs', collapse = F),
    ## ----- job commands ---------
    ### probe_blat_transcript job columns - job to download the SRR read files
    probe_blat_transcript_command_input = qq('@{output_directory}/transcripts/@{target_transcript}.fa @{probe_directory}/@{probe_file}', collapse = F),
    probe_blat_transcript_command_output = qq('@{probe_blat_directory}/blat_transcript/@{gse_target_level_probe}.@{target_transcript}.psl', collapse = F),
    probe_blat_transcript_command = qq('@{blat_command} @{probe_blat_transcript_command_input} @{probe_blat_transcript_command_output}', collapse = F),
    probe_blat_transcript_job_name = qq("probeBlatTx_@{gse_target_level_probe}", collapse = F),# job name of probe_blat_transcript job
    probe_blat_transcript_job = NA,
    probe_blat_transcript_dependency = NA,
    ## ------- job technical information ---------

    ### probe_blat_transcript job columns
    probe_blat_transcript_output_directory = job_directory,
    probe_blat_transcript_hours = 48,
    probe_blat_transcript_memory = 2,
    probe_blat_transcript_command_header = 'module load BLAT/3.7-GCC-11.3.0'
  ) %>%
  select(-output_directory) %>%
  extract_step(., "probe_blat_transcript", base_cols = gse:job_directory) %>%
  filter(!is.na(command)) %>%
  mutate(command = qq('@{command} && touch @{output_directory}/@{job_name}.done', collapse = F)) %>%
  select(job_name, command, command_header, output_directory, memory, hours, dependency) %>%
  write_tsv(qq('@{project_directory}/commands/probe_blat_transcript_job_table.tsv'), col_names = F, na = 'NA')


# Command for submitting job_table to the LSF
qq('@{project_directory}/code/core/job_submission.sh @{project_directory}/commands/probe_blat_transcript_job_table.tsv')