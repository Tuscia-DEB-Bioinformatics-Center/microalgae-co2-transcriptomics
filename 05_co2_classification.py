#!/usr/bin/env python3
# Assign significant DEGs to the 16 CO2-related functional categories and three tiers (T1-T3)
# by keyword matching on the gene-product descriptions.
# usage: python 05_co2_classification.py <dir with the 22 *_significant_degs.tsv> <output.tsv>
import glob, os, re, sys
from urllib.parse import unquote
import pandas as pd

deg_dir, out = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
kw = pd.read_csv(os.path.join(here, "keywords", "co2_category_keywords.tsv"), sep="\t")
ONTO = [(t, c, re.compile(p)) for t, c, p in zip(kw.tier, kw.category, kw.pattern)]

SPECIES = {"Chlorella_ohadii": ("Chlorophyta (Trebouxiophyceae)", "PRJNA576790"),
           "Coccomyxa_subellipsoidea": ("Chlorophyta (Trebouxiophyceae)", "PRJNA308212"),
           "Tetradesmus_obliquus": ("Chlorophyta (Chlorophyceae)", "PRJNA750395"),
           "Seminavis_robusta": ("Ochrophyta (Bacillariophyceae)", "PRJEB40442"),
           "Skeletonema_marinoi": ("Ochrophyta (Bacillariophyceae)", "PRJNA661548"),
           "Thalassiosira_pseudonana": ("Ochrophyta (Bacillariophyceae)", "PRJNA542375")}
# DEG file suffix -> contrast key (first vs second condition)
CONTRAST = {"CO2high_CO2normal": "CO2high_CO2normal", "Co2high_Co2low": "CO2high_CO2low",
            "air_CO2": "Air_CO2", "midday_midnight": "Midday_midnight",
            "day_night": "Day_night", "short_long_treatment": "Short_long",
            "EIL_lowlight": "EIL_lowlight", "15min_lowlight": "15min_lowlight",
            "120min_lowlight": "120min_lowlight"}


def stress_type(contrast):
    if re.search("co2", contrast, re.I):
        return "CO2"
    if "light" in contrast:
        return "Light"
    if re.search("day|midd", contrast):
        return "Diel cycle"
    return "Exposure duration"


frames = []
for path in sorted(glob.glob(os.path.join(deg_dir, "*_significant_degs.tsv"))):
    name = os.path.basename(path).replace("_significant_degs.tsv", "")
    direction, rest = name.split("_", 1)
    species = next(s for s in SPECIES if rest.startswith(s))
    contrast = rest[len(species) + 1:]
    d = pd.read_csv(path, sep="\t")
    d["direction"], d["species"], d["contrast_key"] = direction, species, contrast
    frames.append(d)
deg = pd.concat(frames, ignore_index=True)
deg["annotation"] = deg["Description"].fillna("").map(lambda s: unquote(str(s)))

hits = [[(t, c) for t, c, p in ONTO if p.search(desc.lower())] for desc in deg["annotation"]]
deg["tier"] = [min((t for t, _ in h), default="") for h in hits]
deg["functional_categories"] = ["; ".join(c for _, c in h) for h in hits]
deg["phylum"] = deg.species.map(lambda s: SPECIES[s][0])
deg["bioproject"] = deg.species.map(lambda s: SPECIES[s][1])
deg["contrast"] = deg.contrast_key.map(CONTRAST)
deg["stress_type"] = deg.contrast_key.map(stress_type)

master = deg[deg.tier != ""]
master = master[["species", "phylum", "bioproject", "contrast", "stress_type", "direction", "tier",
                 "functional_categories", "Gene", "annotation", "log2FoldChange", "padj"]]
master = master.sort_values(["tier", "functional_categories", "species", "log2FoldChange"],
                            ascending=[True, True, True, False])
master.to_csv(out, sep="\t", index=False)
