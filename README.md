# Analysis code: comparative transcriptomics of six microalgae

Each BioProject is processed separately. Scripts are run in numerical order.

PRJNA542375 (*T. pseudonana*) has several sequencing runs per sample and a third factor (iron), which IGUANER does not handle.
For this dataset steps 03 and 04b are replaced by `03b` (run counts summed per sample, iron in the DESeq2 model) and `04c`
(same enrichment test as in IGUANER); all other steps are the same.

| Step | Script | Software |
|---|---|---|
| Read download | `00a_download_reads.sh` | SRA Toolkit (prefetch, fasterq-dump) |
| Genome index | `00b_hisat2_index.sh` | HISAT2 v2.2.1 |
| Trimming, alignment, quantification (paired-end) | `01a_trimming_alignment_quantification_PE.sh` | Trimmomatic v0.39, HISAT2 v2.2.1, SAMtools v1.13, StringTie v2.1.7b |
| Trimming, alignment, quantification (single-end) | `01b_trimming_alignment_quantification_SE.sh` | as above |
| Read quality control (before and after trimming) | `01c_fastqc.sh` | FastQC v0.11.5 |
| Gene count matrix | `02_count_matrix.sh`, `prepDE_fixed.py` | modified StringTie prepDE.py |
| Differential expression | `03_differential_expression_iguaner.sh` | IGUANER (DESeq2) |
| Differential expression, *T. pseudonana* | `03b_differential_expression_tpseudonana.R` | R, DESeq2 |
| GO / KEGG databases | `04a_store_go_kegg_mongodb.sh` | IGUANER, MongoDB |
| Functional annotation and enrichment | `04b_functional_enrichment_iguaner.sh` | IGUANER (clusterProfiler) |
| Enrichment, *T. pseudonana* | `04c_functional_enrichment_tpseudonana.py` | Python 3, pandas, scipy, statsmodels |
| CO2-related DEG classification (T1–T3) | `05_co2_classification.py` | Python 3, pandas |
| Differential splicing | `06_splicing_majiq.sh`, `majiq_config_example.ini` | MAJIQ v2.5.6, VOILA v2.5.6 |
| Splicing filtering and annotation | `07_splicing_filter_annotate.py` | Python 3, pandas |
| Co-expression networks, module–trait tests, kME | `08_wgcna_networks.R` | R, WGCNA, DESeq2 |
| Key modules and tier-specific hub genes | `09_wgcna_key_modules_hubs.py` | Python 3, pandas, scipy, statsmodels |

## Keyword lists

`keywords/co2_category_keywords.tsv`: the 16 functional categories and their tier, each with the regular
expression matched (case-insensitive, on the lower-cased gene-product description). A gene is CO2-related when
at least one pattern matches; its tier is the lowest-numbered tier among the matched categories.

`keywords/wgcna_hub_family_keywords.tsv`: gene families used to group WGCNA hub genes; patterns are tested in the
listed order and the first match is taken. The last column marks the families used for the cross-species
recurrence analysis.

`keywords/splicing_manual_exclusions.tsv`: the four spliced genes whose keyword match was rejected on manual review.

## Inputs

* `01a` / `01b`: paired-end / single-end FASTQ files under `<project directory>/fastq/`, HISAT2 index of the reference genome, annotation GFF.
* `03`: IGUANER phenodata file of the BioProject.
* `03b`: run-level `gene_count_matrix.csv` and `metadata/PRJNA542375_run_sample_map.csv` (run, sample, iron, CO2, light/dark phase).
* `04c`: DEG lists from `03b`, the IGUANER annotation files and `metadata/GO_term_names.tsv`.
* `05`, `07`, `09`: the `*_significant_degs.tsv` tables written by IGUANER.
* `08`: `wgcna_in/<species>_counts.tsv` and `wgcna_in/<species>_design.tsv` (for *T. pseudonana*, the 24-sample matrix written by `03b`).

IGUANER: Pinna et al., 2024.
