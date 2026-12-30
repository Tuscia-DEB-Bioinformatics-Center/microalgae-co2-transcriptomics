#!/usr/bin/env python3
# GO and KEGG enrichment of the Thalassiosira pseudonana DEG lists written by 03b.
# Same test and settings as clusterProfiler::enricher in IGUANER (04b): universe = annotated genes,
# gene sets of 10-500 genes, hypergeometric test, BH adjustment, q-value (lambda = 0.05);
# rows kept: p <= 0.05 and q <= 0.05.
# usage: python3 04c_functional_enrichment_tpseudonana.py <DEG dir> <GO_annotations.txt> <KEGG_annotations.txt> <KEGG_table.txt> <metadata/GO_term_names.tsv> <output dir>
# GO_annotations.txt, KEGG_annotations.txt and KEGG_table.txt are the IGUANER annotation files (04b);
# GO_term_names.tsv gives the description of the GO terms.
import os
import sys

import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

SPECIES = "Thalassiosira_pseudonana"
CONTRASTS = {"Midday_midnight": "midday_midnight", "Air_CO2": "air_CO2"}


def read_term2gene(path):
    a = pd.read_csv(path, sep="$", header=None, names=["gene", "terms"], dtype=str)
    return a.assign(term=a.terms.str.split("|")).explode("term")[["term", "gene"]].drop_duplicates()


def enricher(genes, term2gene, min_size=10, max_size=500):
    universe = set(term2gene.gene)
    query = [g for g in dict.fromkeys(genes) if g in universe]
    n_universe, n_query = len(universe), len(query)
    sets = term2gene.groupby("term").gene.apply(set)
    sets = sets[(sets.map(len) >= min_size) & (sets.map(len) <= max_size)]
    rows = []
    for term, members in sets.items():
        hits = [g for g in query if g in members]
        if hits:
            p = hypergeom.sf(len(hits) - 1, n_universe, len(members), n_query)
            rows.append((term, f"{len(hits)}/{n_query}", f"{len(members)}/{n_universe}", p, "/".join(hits), len(hits)))
    res = pd.DataFrame(rows, columns=["ID", "GeneRatio", "BgRatio", "pvalue", "geneID", "Count"])
    if res.empty:
        return res
    res["p.adjust"] = multipletests(res.pvalue, method="fdr_bh")[1]
    pi0 = min(1.0, float((res.pvalue >= 0.05).mean()) / 0.95)
    res["qvalue"] = pi0 * res["p.adjust"]
    return res.sort_values("pvalue").reset_index(drop=True)


def main(deg_dir, go_file, kegg_file, kegg_names_file, go_names_file, out_dir):
    os.makedirs(out_dir, exist_ok=True)
    tables = {"GO": read_term2gene(go_file), "KEGG": read_term2gene(kegg_file)}
    names = {"GO": pd.read_csv(go_names_file, sep="\t", dtype=str).set_index("ID").Description.to_dict(),
             "KEGG": pd.read_csv(kegg_names_file, sep="$", dtype=str).set_index("KEGG_identifier").KEGG_pathway.to_dict()}
    for contrast, tag in CONTRASTS.items():
        for direction in ("UP", "DOWN"):
            genes = pd.read_csv(os.path.join(deg_dir, f"{direction}_{SPECIES}_{tag}_significant_degs.tsv"), sep="\t").Gene
            for kind, term2gene in tables.items():
                res = enricher(genes, term2gene)
                if res.empty:
                    continue
                res = res[(res.pvalue <= 0.05) & (res.qvalue <= 0.05)].copy()
                if res.empty:
                    continue
                res["Description"] = res.ID.map(names[kind]).fillna(res.ID)
                cols = ["ID", "Description", "GeneRatio", "BgRatio", "pvalue", "p.adjust", "qvalue", "geneID", "Count"]
                res[cols].to_csv(os.path.join(out_dir, f"{SPECIES}_{direction}_enrich_{kind}__{contrast}.tsv"), sep="\t", index=False)
                print(f"{direction:4s} {kind:4s} {contrast:16s} rows {len(res):3d}  significant (p.adjust < 0.05) {int((res['p.adjust'] < 0.05).sum()):3d}")


if __name__ == "__main__":
    if len(sys.argv) != 7:
        sys.exit("usage: 04c_functional_enrichment_tpseudonana.py <DEG dir> <GO_annotations.txt> <KEGG_annotations.txt> <KEGG_table.txt> <GO_term_names.tsv> <output dir>")
    main(*sys.argv[1:])
