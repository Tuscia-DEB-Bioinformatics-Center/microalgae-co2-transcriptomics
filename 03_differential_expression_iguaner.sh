#!/usr/bin/env bash
# Differential expression with IGUANER (DESeq2), one BioProject at a time.
# DEGs: |log2FC| > 1 and Benjamini-Hochberg adjusted p < 0.05.
# usage: 03_differential_expression_iguaner.sh <BioProject> <phenodata.txt> <IGUANER directory>
set -euo pipefail
PROJECT=$1
PHENODATA=$2
IGUANER=$3

python ${IGUANER}/code/src/runDGEAnalysis.py \
  --codeFolder "${IGUANER}/code" \
  -p python \
  -r Rscript \
  --analysisFolder "${PROJECT}/analysis_results" \
  --phenodata "${PHENODATA}" \
  --prepMatrix "${PROJECT}/gtf/gene_count_matrix.csv"
