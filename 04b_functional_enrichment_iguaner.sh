#!/usr/bin/env bash
# Functional annotation and GO/KEGG enrichment (clusterProfiler) with IGUANER, one BioProject at a time.
# usage: 04b_functional_enrichment_iguaner.sh <BioProject> <genomic.gff> <uniprot.tsv> <KEGG annotation> "<organism name>" <IGUANER directory>
set -euo pipefail
PROJECT=$1
GFF=$2
UNIPROT=$3
KEGG=$4
ORGANISM=$5
IGUANER=$6

# KEGG annotation from the KEGG API (--pathwaydb) or from BlastKOALA + KEGG Mapper-Reconstruct (--keggmapper)
case "${KEGG}" in
  *.html) KEGG_OPT="--keggmapper" ;;
  *)      KEGG_OPT="--pathwaydb" ;;
esac
python ${IGUANER}/code/src/getFunctionalAnnotation.py \
  --codeFolder "${IGUANER}/code" \
  -p python \
  --annotationsFolder "${PROJECT}/annotations" \
  --gff "${GFF}" \
  --uniprot "${UNIPROT}" \
  ${KEGG_OPT} "${KEGG}"

python ${IGUANER}/code/src/runFunctionalAnalysis.py \
  --codeFolder "${IGUANER}/code" \
  -p python \
  -r Rscript \
  --analysisFolder "${PROJECT}/analysis_results" \
  --annotationsFolder "${PROJECT}/annotations" \
  --organism "${ORGANISM}"
