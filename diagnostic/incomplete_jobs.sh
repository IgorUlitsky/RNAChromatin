#!/bin/bash
# This script identifies incomplete jobs by comparing .out and .done files
# Usage: ./incomplete_jobs.sh <directory_and_prefix>
if [ $# -ne 1 ]; then
    echo "Usage: $0 <directory_and_prefix>"
    exit 1
fi

directory_and_prefix="$1"

comm -23 <(ls ${directory_and_prefix}*.out 2>/dev/null | sed 's/.out$//' | sort) \
         <(ls ${directory_and_prefix}*.done 2>/dev/null | sed 's/.done$//' | sort)
