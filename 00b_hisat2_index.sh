#!/bin/bash
# HISAT2 index of the reference genome (hisat2/2.2.1).
# usage: 00b_hisat2_index.sh <genome.fasta> <HISAT2 index prefix: output path + file-name prefix>
set -e

GENOME_FASTA=$1
HISAT2_INDEX=$2
THREADS=48

hisat2-build \
-f \
-p "$THREADS" \
"$GENOME_FASTA" \
"$HISAT2_INDEX"
