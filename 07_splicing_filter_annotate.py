#!/usr/bin/env python3
# Filter the VOILA deltapsi tables (|dPSI| >= 0.25, P(changing) >= 0.90), assign T1-T3 tiers by keyword
# matching, classify the event type from the MAJIQ LSV type and intersect the spliced genes with the DEG
# lists of the same comparison.
# usage: python 07_splicing_filter_annotate.py <dir with VOILA .tsv and _annotated.csv> <DEG dir> <output.tsv>
import os, re, sys
from urllib.parse import unquote
import pandas as pd

spl_dir, deg_dir, out = sys.argv[1:4]
here = os.path.dirname(os.path.abspath(__file__))
kw = pd.read_csv(os.path.join(here, "keywords", "co2_category_keywords.tsv"), sep="\t")
ONTO = [(t, c, re.compile(p)) for t, c, p in zip(kw.tier, kw.category, kw.pattern)]
EXCL = pd.read_csv(os.path.join(here, "keywords", "splicing_manual_exclusions.tsv"), sep="\t")
EXCL = dict(zip(EXCL.gene, EXCL.reason))

# VOILA contrast -> (species label, contrast label, DEG contrast)
CONTRASTS = {
    "Chlorella_ohadii|low_15min": ("C. ohadii", "high light 15 min vs low light", "15min_lowlight"),
    "Chlorella_ohadii|low_120min": ("C. ohadii", "high light 120 min vs low light", "120min_lowlight"),
    "Chlorella_ohadii|low_EIL": ("C. ohadii", "extreme irradiance vs low light", "EIL_lowlight"),
    "Skeletonema_marinoi|CO2normal_CO2high": ("S. marinoi", "elevated vs normal CO2", "CO2high_CO2normal"),
    "Tetradesmus_obliquus|Air_CO2": ("T. obliquus", "air vs CO2-enriched", "air_CO2"),
    "Tetradesmus_obliquus|Short_long": ("T. obliquus", "short vs long exposure", "short_long_treatment"),
}


def classify(desc):
    d = unquote(str(desc)).lower()
    hits = [(t, c) for t, c, p in ONTO if p.search(d)]
    if not hits:
        return None, None
    tier = min(t for t, _ in hits)
    return tier, "; ".join(c for t, c in hits if t == tier)


def event_type(lsv_type):
    # LSV type: s|1e1.1o1|1e2.1o1|i = side of the reference exon | one field per junction
    # (<splice site in the reference exon>e<connected exon>.<splice site>o<sites in that exon>) | i = intron retention
    fields = lsv_type.split("|")[1:]
    retained_intron = "i" in fields
    junctions = [re.match(r"(\d+)e(\d+)\.(\d+)o\d+", f).groups() for f in fields if f not in ("i", "na")]
    exons = {j[1] for j in junctions}
    alt_site = len({j[0] for j in junctions}) > 1 or any(len({j[2] for j in junctions if j[1] == e}) > 1 for e in exons)
    found = [name for name, present in (("Exon skipping", len(exons) > 1),
                                        ("Alternative 5'/3' splice site", alt_site),
                                        ("Intron retention", retained_intron)) if present]
    return found[0] if len(found) == 1 else "Complex"


tables = []
for key, (sp_lab, con_lab, deg_con) in CONTRASTS.items():
    sp_key, voila_contrast = key.split("|")
    stem = os.path.join(spl_dir, f"{sp_key}_Voila___{voila_contrast}")
    ann = pd.read_csv(stem + "_annotated.csv")
    lsv = pd.read_csv(stem + ".tsv", sep="\t", comment="#")
    assert (ann.Gene == lsv.gene_name).all()
    m = pd.concat([ann, lsv], axis=1)
    m["dPSI_max_abs"] = m.mean_dpsi_per_lsv_junction.astype(str).map(lambda s: max(abs(float(x)) for x in s.split(";")))
    m["P_changing_max"] = m.probability_changing.astype(str).map(lambda s: max(float(x) for x in s.split(";")))
    m = m[(m.dPSI_max_abs >= 0.25) & (m.P_changing_max >= 0.90)].copy()
    m[["tier", "category"]] = [classify(x) for x in m.Description]
    m["splicing_event_type"] = m.lsv_type.map(event_type)
    deg = {}
    for direction in ("UP", "DOWN"):
        d = pd.read_csv(os.path.join(deg_dir, f"{direction}_{sp_key}_{deg_con}_significant_degs.tsv"), sep="\t")
        deg.update({g: (direction, l, p) for g, l, p in zip(d.Gene, d.log2FoldChange, d.padj)})
    hit = ["gene-" + g for g in m.Gene]
    m["DEG_direction"] = [deg.get(g, (None,))[0] for g in hit]
    m["log2FC"] = [deg.get(g, (None, None))[1] for g in hit]
    m["padj_deg"] = [deg.get(g, (None, None, None))[2] for g in hit]
    m["is_DEG"] = m.DEG_direction.notna()
    m["species"], m["contrast"] = sp_lab, con_lab
    m["manual_exclusion"] = m.Gene.map(EXCL)
    tables.append(m)

res = pd.concat(tables, ignore_index=True).rename(columns={
    "Gene": "gene", "Description": "annotation", "DEGs": "DEG_column_input"})
res = res[["species", "contrast", "gene", "gene_id", "lsv_id", "annotation", "splicing_event_type", "lsv_type",
           "dPSI_max_abs", "P_changing_max", "num_junctions", "num_exons", "seqid", "strand", "tier", "category",
           "is_DEG", "DEG_direction", "log2FC", "padj_deg", "DEG_column_input", "manual_exclusion"]]
res.to_csv(out, sep="\t", index=False)
