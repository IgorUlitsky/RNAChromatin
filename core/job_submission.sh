#!/bin/bash
# =============================================================================
# Script: job_submission.sh
# Description: Submit jobs from a TSV table to the LSF cluster scheduler
# Author: Micah Goldrich
# Date: 2026-02-10
#
# This script reads a TSV file containing job specifications and submits
# each job to the LSF cluster scheduler with proper dependency handling.
# It tracks job completion via .done marker files and supports resubmission.
#
# Usage:
#   ./job_submission.sh <job_table_tsv> [ERROR_FILE] [FORCE_SUBMIT]
#
# Arguments:
#   job_table_tsv - Path to TSV file with job specifications (required)
#   ERROR_FILE    - TRUE/FALSE - create separate .err files (default: FALSE)
#   FORCE_SUBMIT  - TRUE/FALSE - resubmit even if .done exists (default: FALSE)
#
# TSV File Format (tab-separated, no header):
#   Column 1: job_name      - Unique job identifier
#   Column 2: cmd           - Command to execute
#   Column 3: module_cmd    - Module load commands (NA if none)
#   Column 4: output_dir    - Output directory for job files
#                            Can be single path or "job_dir,dep_dir" for split lookup
#   Column 5: memory        - Memory in GB (numeric only, e.g., 8)
#   Column 6: hours         - Wall time limit in hours
#   Column 7: dependencies  - Space-separated job names to wait for (NA if none)
#   Column 8: span_hosts    - TRUE to require single host, FALSE/NA otherwise
#
# Examples:
#   # Basic submission
#   ./job_submission.sh ~/chirp/commands/jobs.tsv
#
#   # With error files
#   ./job_submission.sh ~/chirp/commands/jobs.tsv TRUE
#
#   # Force resubmission of completed jobs
#   ./job_submission.sh ~/chirp/commands/jobs.tsv TRUE TRUE
#
# Output:
#   - Job output files: {output_dir}/{job_name}.out
#   - Error files (optional): {output_dir}/{job_name}.err
#   - Completion markers: {output_dir}/{job_name}.done (created by job command)
#
# Dependency Handling:
#   - If dependency job is running/pending: wait for it using bsub -w
#   - If dependency .done file exists: proceed without waiting
#   - If dependency not found and no .done: skip this job with warning
#
# Dependencies:
#   - LSF scheduler (bsub, bjobs commands)
# =============================================================================

# -----------------------------------------------------------------------------
# ARGUMENT VALIDATION
# -----------------------------------------------------------------------------

if [ "$#" -lt 1 ]; then
    echo "Usage: $0 <job_table_tsv> [ERROR_FILE] [FORCE_SUBMIT]"
    echo ""
    echo "Arguments:"
    echo "  job_table_tsv - TSV file with job specifications"
    echo "  ERROR_FILE    - TRUE/FALSE to create .err files (default: FALSE)"
    echo "  FORCE_SUBMIT  - TRUE/FALSE to resubmit completed jobs (default: FALSE)"
    exit 1
fi

# -----------------------------------------------------------------------------
# VARIABLE ASSIGNMENT
# -----------------------------------------------------------------------------

# Input file path (required)
inputFile="${1}"

# Boolean for creating separate error files (default FALSE)
ERROR_FILE="${2:-FALSE}"

# Boolean for forcing submission even if .done exists (default FALSE)
FORCE_SUBMIT="${3:-FALSE}"

echo "=============================================="
echo "Job Table Submission"
echo "=============================================="
echo "Input file: $inputFile"
echo "Error files: $ERROR_FILE"
echo "Force submit: $FORCE_SUBMIT"
echo "=============================================="

# -----------------------------------------------------------------------------
# MAIN PROCESSING LOOP
# -----------------------------------------------------------------------------

# Read the input file line by line
# IFS=$'\t' ensures proper tab-separated parsing
while IFS=$'\t' read -r job_name cmd module_cmd output_dir memory hours dependencies span_hosts; do

    # -------------------------------------------------------------------------
    # PARSE OUTPUT DIRECTORY
    # -------------------------------------------------------------------------
    # Support two formats:
    # 1. Single path: /path/to/output/
    # 2. Split paths: /path/to/job/output/,/path/to/dependency/done/
    #    (first = job output, second = where to look for dependency .done files)

    if [[ "$output_dir" == *","* ]]; then
        # Split by comma for separate job output and dependency directories
        job_output_dir="${output_dir%%,*}"
        dep_done_dir="${output_dir##*,}"
    else
        # Single directory - use for both purposes
        job_output_dir="$output_dir"
        dep_done_dir="$output_dir"
    fi

    # Ensure directories end with /
    job_output_dir="${job_output_dir%/}/"
    dep_done_dir="${dep_done_dir%/}/"

    # Define file paths
    jobName="${job_name}"
    outFile="${job_output_dir}${job_name}.out"
    errFile="${job_output_dir}${job_name}.err"
    doneFile="${job_output_dir}${job_name}.done"

    # Debug output
    printf 'DEBUG jobName="%s"\n' "$jobName"
    printf 'DEBUG job_output_dir="%s"\n' "$job_output_dir"
    printf 'DEBUG dep_done_dir="%s"\n' "$dep_done_dir"
    printf 'DEBUG doneFile="%s"\n' "$doneFile"
    printf 'DEBUG dependencies="%s"\n' "$dependencies"

    # -------------------------------------------------------------------------
    # RESET STATE FOR CURRENT JOB
    # -------------------------------------------------------------------------

    # Clear dependency arrays
    declare -a dep_job_IDs=()
    dep_job_IDs_str=""

    # -------------------------------------------------------------------------
    # CHECK IF JOB ALREADY EXISTS
    # -------------------------------------------------------------------------

    # Check if job is currently running or pending in LSF
    jobExists=$(bjobs -J "$jobName" -o "STAT" -noheader 2>/dev/null | grep -E 'RUN|PEND')

    # -------------------------------------------------------------------------
    # HANDLE NA VALUES
    # -------------------------------------------------------------------------

    # Convert 'NA' strings to empty strings for optional fields
    [[ "$module_cmd" == "NA" ]] && module_cmd=""
    [[ "$dependencies" == "NA" ]] && dependencies=""
    [[ "$span_hosts" == "NA" ]] && span_hosts=""

    # -------------------------------------------------------------------------
    # SKIP CONDITIONS
    # -------------------------------------------------------------------------

    # Skip if job is already running
    if [[ -n "$jobExists" ]]; then
        echo "Skipping $jobName: Already running"
        continue
    fi

    # Skip if .done file exists (unless forcing)
    if [[ -f "$doneFile" && "${FORCE_SUBMIT^^}" != "TRUE" ]]; then
        echo "Skipping $jobName: .done file exists (use FORCE_SUBMIT=TRUE to override)"
        continue
    fi

    echo "Preparing to submit job: $jobName"

    # -------------------------------------------------------------------------
    # PROCESS DEPENDENCIES
    # -------------------------------------------------------------------------

    # Reset for this job
    declare -a dep_job_IDs=()
    skip_job=false

    if [[ -n "$dependencies" ]]; then
        # Process each dependency (space-separated list)
        for dep in $dependencies; do
            # Check for dependency .done file
            dep_done_file="${dep_done_dir}${dep}.done"

            # Check if dependency job is running
            dep_job_id=$(bjobs -J "$dep" 2>/dev/null | awk 'NR>1 {print $1}')

            echo "  Checking dependency: $dep"
            echo "    - Looking for job ID via bjobs -J \"$dep\""
            echo "    - Looking for done file: $dep_done_file"

            if [[ -n "$dep_job_id" ]]; then
                # Dependency job is currently running/pending
                # Add to wait condition
                echo "    - Found running/pending job with ID: $dep_job_id"
                dep_job_IDs+=("done(${dep_job_id})")

            elif [[ -f "$dep_done_file" ]]; then
                # Dependency already completed (has .done file)
                # No need to wait
                echo "    - Dependency '$dep' already completed (.done exists) - skipping dependency condition."

            else
                # Dependency not running AND no .done file
                # Cannot proceed - skip this job
                echo "WARNING: dependency '$dep' not running and no .done file found. Skipping submission of $jobName."
                skip_job=true
            fi
        done
    fi

    # Skip submission if any dependency is unmet
    [[ "$skip_job" == "true" ]] && continue

    # -------------------------------------------------------------------------
    # BUILD DEPENDENCY STRING
    # -------------------------------------------------------------------------

    # Construct bsub dependency condition string
    # Format: "done(id1) && done(id2) && ..."
    if [[ ${#dep_job_IDs[@]} -gt 0 ]]; then
        dep_job_IDs_str=$(printf ' && %s' "${dep_job_IDs[@]}")
        dep_job_IDs_str=${dep_job_IDs_str:4}  # Remove leading " && "
    fi

    # -------------------------------------------------------------------------
    # BUILD FULL COMMAND
    # -------------------------------------------------------------------------

    # Prepend module load commands if specified
    if [[ -n "$module_cmd" ]]; then
        full_cmd="$module_cmd; $cmd"
    else
        full_cmd="$cmd"
    fi

    # -------------------------------------------------------------------------
    # BUILD RESOURCE STRING
    # -------------------------------------------------------------------------

    # Construct LSF resource specification
    # span[hosts=1] ensures all cores are on the same node (useful for multi-threaded jobs)
    if [[ "${span_hosts^^}" == "TRUE" ]]; then
        resource_str="rusage[mem=${memory}GB] span[hosts=1]"
    else
        resource_str="rusage[mem=${memory}GB]"
    fi

    # -------------------------------------------------------------------------
    # BUILD AND SUBMIT BSUB COMMAND
    # -------------------------------------------------------------------------

    # Base bsub command with standard options
    bsub_cmd=(bsub
        -J "$jobName"           # Job name
        -W "${hours}:00"        # Wall time limit (hours:minutes)
        -n 1                    # Number of cores
        -R "$resource_str"      # Resource requirements
        -oo "$outFile"          # Combined stdout/stderr output
    )

    # Add dependency condition if any
    [[ -n "$dep_job_IDs_str" ]] && bsub_cmd+=(-w "$dep_job_IDs_str")

    # Add separate error file if requested
    if [[ "${ERROR_FILE^^}" == "TRUE" ]]; then
        bsub_cmd+=(-eo "$errFile")
    fi

    # Add the actual command to execute
    bsub_cmd+=("$full_cmd")

    # -------------------------------------------------------------------------
    # SUBMIT JOB
    # -------------------------------------------------------------------------

    echo "Submitting job: $jobName"
    echo "Command: ${bsub_cmd[*]}"
    "${bsub_cmd[@]}"

done < "$inputFile"

echo "=============================================="
echo "Job Table Submission Complete"
echo "=============================================="
