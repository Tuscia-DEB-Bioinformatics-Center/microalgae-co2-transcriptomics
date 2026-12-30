#!/bin/bash
# Differential alternative splicing: MAJIQ (build, deltapsi) and VOILA (tsv), one comparison at a time.
# Module: python/3.11.7--gcc--10.2.0 (MAJIQ virtual environment). Configuration file: see majiq_config_example.ini
# usage: 06_splicing_majiq.sh <genomic.gff> <config.ini> <MAJIQ output directory> <group1> "<group1 runs>" <group2> "<group2 runs>"
set -e

GFF=$1
CONFIG=$2
MAJIQ_DIR=$3
GRP1=$4
GRP1_RUNS=$5
GRP2=$6
GRP2_RUNS=$7
THREADS=48

majiq --license "$MAJIQ_LICENSE" \
build "$GFF" \
--output "$MAJIQ_DIR/build" \
--conf "$CONFIG" \
--nproc "$THREADS"

majiq --license "$MAJIQ_LICENSE" \
deltapsi --output "$MAJIQ_DIR/build/deltapsi" \
--nproc "$THREADS" \
-grp1 \
$(printf "$MAJIQ_DIR/build/%s.majiq " $GRP1_RUNS) \
-grp2 \
$(printf "$MAJIQ_DIR/build/%s.majiq " $GRP2_RUNS) \
--name "$GRP1" "$GRP2"

mkdir --parents "$MAJIQ_DIR/VOILA"

voila --license "$MAJIQ_LICENSE" \
tsv --nproc "$THREADS" \
--file-name "$MAJIQ_DIR/VOILA/voila-${GRP1}____${GRP2}.tsv" \
--threshold 0.2 \
--probability-threshold 0.9 \
"$MAJIQ_DIR/build/splicegraph.sql" \
"$MAJIQ_DIR/build/deltapsi/${GRP1}-${GRP2}.deltapsi.voila"
