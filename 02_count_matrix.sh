#!/bin/bash
# Gene-level raw count matrix from the StringTie output (prepDE_fixed.py, modified from StringTie's prepDE.py).
# Run from the folder that holds one sub-directory per sample; writes gene_count_matrix.csv and transcript_count_matrix.csv.
# usage: 02_count_matrix.sh <project directory>
set -e

PROJECT_DIR=$1
SCRIPT_DIR=$(cd "$(dirname "$0")" && pwd)

cd "$PROJECT_DIR/gtf"
python3 "$SCRIPT_DIR/prepDE_fixed.py"
