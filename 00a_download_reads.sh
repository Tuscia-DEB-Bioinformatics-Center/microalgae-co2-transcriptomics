#!/bin/bash
# Download of the raw reads from the NCBI Sequence Read Archive (SRA Toolkit: prefetch, fasterq-dump).
# usage: 00a_download_reads.sh <project directory> <file with one SRA run accession per line>
set -e

PROJECT_DIR=$1
RUNS=$2
THREADS=48

FASTQ_DIR="$PROJECT_DIR/fastq"
mkdir --parents "$FASTQ_DIR"

while read run; do
    prefetch --output-directory "$PROJECT_DIR/sra" "$run"
    fasterq-dump --threads "$THREADS" --outdir "$FASTQ_DIR" "$PROJECT_DIR/sra/$run"
    gzip "$FASTQ_DIR/$run"*.fastq
done < "$RUNS"
