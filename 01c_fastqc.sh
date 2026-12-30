#!/bin/bash
# Read quality control with FastQC v0.11.5, run on the raw reads (fastq/) and on the trimmed reads (fastq-trimmed/).
# usage: 01c_fastqc.sh <folder with FASTQ files>
set -e

FASTQ_FOLDER=$1

fastqc --svg "$FASTQ_FOLDER"/*.fastq*
