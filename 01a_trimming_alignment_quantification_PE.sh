#!/bin/bash
# Paired-end reads: trimming, alignment to the reference genome and reference-guided quantification, one BioProject at a time.
# Modules: openjdk/11.0.20.1_1, trimmomatic/0.39, hisat2/2.2.1, samtools/1.13, stringtie/2.1.7b
# usage: 01a_trimming_alignment_quantification_PE.sh <project directory> <HISAT2 index prefix> <genomic.gff>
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

for fastq_file in "$FASTQ_DIR"/*_1.fastq.gz; do
    sample=$(basename "$fastq_file")
    sample="${sample%_1.fastq.gz}"

    java -jar "$TRIMMOMATIC_HOME/bin/trimmomatic-0.39.jar" \
    PE \
    -threads "$THREADS" \
    -phred33 \
    "$FASTQ_DIR/$sample"_1.fastq.gz \
    "$FASTQ_DIR/$sample"_2.fastq.gz \
    "$TRIM_DIR/$sample"_1.trimmed.paired.fastq \
    "$TRIM_DIR/$sample"_1.trimmed.unpaired.fastq \
    "$TRIM_DIR/$sample"_2.trimmed.paired.fastq \
    "$TRIM_DIR/$sample"_2.trimmed.unpaired.fastq \
    ILLUMINACLIP:"$TRIMMOMATIC_HOME/adapters/TruSeq3-PE.fa":2:30:10 \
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
    -1 "$TRIM_DIR/$sample"_1.trimmed.paired.fastq \
    -2 "$TRIM_DIR/$sample"_2.trimmed.paired.fastq \
    -U "$TRIM_DIR/${sample}_1.trimmed.unpaired.fastq,$TRIM_DIR/${sample}_2.trimmed.unpaired.fastq" \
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
