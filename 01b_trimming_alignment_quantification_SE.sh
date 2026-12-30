#!/bin/bash
# Single-end reads: trimming, alignment to the reference genome and reference-guided quantification, one BioProject at a time.
# Modules: openjdk/11.0.20.1_1, trimmomatic/0.39, hisat2/2.2.1, samtools/1.13, stringtie/2.1.7b
# usage: 01b_trimming_alignment_quantification_SE.sh <project directory> <HISAT2 index prefix> <genomic.gff>
set -e

PROJECT_DIR=$1
HISAT2_INDEX=$2
GFF=$3
THREADS=48

FASTQ_DIR="$PROJECT_DIR/fastq"
TRIM_DIR="$PROJECT_DIR/fastq-trimmed"
BAM_DIR="$PROJECT_DIR/bam"
GTF_BASE_DIR="$PROJECT_DIR/gtf"
mkdir --parents "$TRIM_DIR" "$BAM_DIR" "$GTF_BASE_DIR"

for fastq_file in "$FASTQ_DIR"/*.fastq.gz; do
    sample=$(basename "$fastq_file")
    sample="${sample%.fastq.gz}"

    java -jar "$TRIMMOMATIC_HOME/bin/trimmomatic-0.39.jar" \
    SE \
    -threads "$THREADS" \
    -phred33 \
    "$FASTQ_DIR/$sample".fastq.gz \
    "$TRIM_DIR/$sample".trimmed.fastq \
    ILLUMINACLIP:"$TRIMMOMATIC_HOME/adapters/TruSeq3-SE.fa":2:30:10 \
    SLIDINGWINDOW:4:15 \
    MINLEN:36 \
    HEADCROP:13

    hisat2 \
    --downstream-transcriptome-assembly \
    --very-sensitive \
    --time \
    --summary-file "$BAM_DIR/$sample.summary.txt" \
    --threads "$THREADS" \
    --mm \
    -x "$HISAT2_INDEX" \
    -U "$TRIM_DIR/$sample".trimmed.fastq \
    | samtools sort \
    -l 9 \
    -m 10G \
    -o "$BAM_DIR/$sample.bam" \
    -O BAM \
    --threads 8 \
    --write-index

    GTF_DIR="$GTF_BASE_DIR/$sample"
    mkdir --parents "$GTF_DIR"

    stringtie \
    -e \
    -B \
    -p "$THREADS" \
    -G "$GFF" \
    -o "$GTF_DIR/$sample.gtf" \
    "$BAM_DIR/$sample.bam"
done
