#!/usr/bin/env bash
# Store the GO (go.json) and KEGG PATHWAY (https://rest.kegg.jp/list/pathway) databases in MongoDB for IGUANER. Run once.
# usage: 04a_store_go_kegg_mongodb.sh <go.json> <keggPathway.txt> <IGUANER directory>
set -euo pipefail
GO_JSON=$1
KEGG_PATHWAY=$2
IGUANER=$3

python ${IGUANER}/code/src/MongoDB_store.py --codeFolder "${IGUANER}/code" -p python --database "${GO_JSON}" --go
python ${IGUANER}/code/src/MongoDB_store.py --codeFolder "${IGUANER}/code" -p python --database "${KEGG_PATHWAY}" --kegg
