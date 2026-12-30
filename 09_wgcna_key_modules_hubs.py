#!/usr/bin/env python3
# Key modules and tier-specific hub genes from the WGCNA output tables.
# Key module: phenotype-associated (module-trait correlation or permutation ANOVA, BH-adjusted p < 0.05) and
# either enriched in tier-assigned DEGs (hypergeometric test, BH-adjusted p < 0.05) or carrying at least three of them.
# Hub gene: within each key module and tier, the CO2-related DEG with the highest signed module membership (kME).
# usage: python 09_wgcna_key_modules_hubs.py <wgcna_out dir> <CO2_DEGs_master_table.tsv> <DEG dir> <output dir> <species> [<species> ...]
import glob, os, re, sys
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

wgcna_dir, master_path, deg_dir, out_dir = sys.argv[1:5]
species_list = sys.argv[5:]
here = os.path.dirname(os.path.abspath(__file__))
fam_kw = pd.read_csv(os.path.join(here, "keywords", "wgcna_hub_family_keywords.tsv"), sep="\t")
MST = pd.read_csv(master_path, sep="\t")
os.makedirs(out_dir, exist_ok=True)


def norm(g):
    return re.sub(r"\|.*$", "", str(g))


def family(annotation):
    a = str(annotation).lower()
    for name, pattern in zip(fam_kw.family, fam_kw.pattern):
        if re.search(pattern, a):
            return name
    return "other"


modules, hubs, traits = [], [], []
for sp in species_list:
    GM = pd.read_csv(f"{wgcna_dir}/{sp}_gene_modules.tsv", sep="\t")
    MT = pd.read_csv(f"{wgcna_dir}/{sp}_module_trait.tsv", sep="\t")
    PA = pd.read_csv(f"{wgcna_dir}/{sp}_perm_anova.tsv", sep="\t")
    GM["gene"] = GM.gene.astype(str)
    sub = MST[MST.species == sp]
    TIER = dict(zip(sub.Gene.astype(str), sub.tier))
    ANN = dict(zip(sub.Gene.astype(str), sub.annotation))
    CAT = dict(zip(sub.Gene.astype(str), sub.functional_categories))
    degall = set()
    for path in glob.glob(os.path.join(deg_dir, f"*_{sp}_*_significant_degs.tsv")):
        degall |= set(pd.read_csv(path, sep="\t").iloc[:, 0].map(norm))
    GM["tier"] = GM.gene.map(TIER)
    GM["DEG"] = GM.gene.isin(degall)

    # enrichment of each module in DEGs and, among its DEGs, in tier-assigned genes
    N, Kd = len(GM), int(GM.DEG.sum())
    subD = GM[GM.DEG]
    Nd, Kt = len(subD), int(subD.tier.notna().sum())
    rows = []
    for m, g in GM.groupby("color"):
        if m == "grey":
            continue
        n, d = len(g), int(g.DEG.sum())
        gd = g[g.DEG]
        nd, t = len(gd), int(gd.tier.notna().sum())
        rows.append(dict(module=m, n_genes=n, DEG=d, DEG_expected=round(n * Kd / N, 1),
                         p_DEG=hypergeom.sf(d - 1, N, Kd, n),
                         DEG_in_mod=nd, tier=t, tier_expected=round(nd * Kt / Nd, 2) if Nd else np.nan,
                         p_tier=hypergeom.sf(t - 1, Nd, Kt, nd) if Nd and nd else np.nan,
                         T1=int((gd.tier == "T1").sum()), T2=int((gd.tier == "T2").sum()), T3=int((gd.tier == "T3").sum())))
    EN = pd.DataFrame(rows)
    for c, p in [("padj_DEG", "p_DEG"), ("padj_tier", "p_tier")]:
        ok = EN[p].notna()
        EN[c] = np.nan
        if ok.sum():
            EN.loc[ok, c] = multipletests(EN.loc[ok, p], method="fdr_bh")[1]

    # phenotype association
    PA["module"] = PA.module.str.replace("^ME", "", regex=True)
    pak = PA.sort_values("p_perm").drop_duplicates("module")
    EN = EN.merge(pak[["module", "factor", "F", "p_perm", "padj_perm"]], on="module", how="left")
    MT["module"] = MT.module.str.replace("^ME", "", regex=True)
    sig = MT[MT.padj < 0.05].groupby("module").size().rename("n_significant_contrasts")
    EN = EN.merge(sig, on="module", how="left").fillna({"n_significant_contrasts": 0})

    # key modules
    mtsig = set(MT.loc[MT.padj < 0.05, "module"])
    EN["assoc"] = (EN.padj_perm < 0.05) | (EN.module.isin(mtsig))
    EN["co2rel"] = (EN.padj_tier < 0.05) | ((EN.T1 + EN.T2 + EN.T3) >= 3)
    EN["key"] = EN.assoc & EN.co2rel

    # tier-specific hub genes of the key modules
    key = set(EN.loc[EN.key, "module"])
    g = GM[GM.tier.notna() & GM.color.isin(key) & GM.DEG].sort_values("kME", ascending=False)
    top = g.groupby(["color", "tier"]).head(1).copy()
    top["annotation"] = top.gene.map(ANN)
    top["functional_categories"] = top.gene.map(CAT)
    top["family"] = top.annotation.map(family)
    top["species"] = sp
    hubs.append(top[["species", "color", "tier", "gene", "kME", "annotation", "functional_categories", "family"]].rename(columns={"color": "module"}))
    EN.insert(0, "species", sp)
    MT.insert(0, "species", sp)
    modules.append(EN)
    traits.append(MT)

pd.concat(modules, ignore_index=True).to_csv(f"{out_dir}/WGCNA_modules.tsv", sep="\t", index=False)
pd.concat(traits, ignore_index=True).to_csv(f"{out_dir}/WGCNA_module_trait.tsv", sep="\t", index=False)
H = pd.concat(hubs, ignore_index=True)
in_analysis = dict(zip(fam_kw.family, fam_kw.in_family_recurrence_analysis))
H["in_family_recurrence_analysis"] = H.family.map(in_analysis).fillna(False)
H.to_csv(f"{out_dir}/WGCNA_hub_genes_per_tier.tsv", sep="\t", index=False)
rec = H[H.in_family_recurrence_analysis].pivot_table(index="family", columns="species", values="gene", aggfunc="count").fillna(0).astype(int)
rec["n_species"] = (rec > 0).sum(axis=1)
rec.sort_values("n_species", ascending=False).to_csv(f"{out_dir}/WGCNA_hub_family_recurrence.tsv", sep="\t")
