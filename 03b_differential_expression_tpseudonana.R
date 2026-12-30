# Differential expression for Thalassiosira pseudonana (PRJNA542375), DESeq2.
# Each of the 24 samples was sequenced in several runs: run counts are summed per sample before testing,
# and iron level is added to the model (~ iron + Air_CO2 + Midday_Midnight).
# DEGs: |log2FC| >= 1 and Benjamini-Hochberg adjusted p <= 0.05, as for the other datasets.
# usage: Rscript 03b_differential_expression_tpseudonana.R <gene_count_matrix.csv> <metadata/PRJNA542375_run_sample_map.csv> <output dir>
# output: counts_24_samples.csv, coldata_24_samples.csv, DESeq2_<contrast>_all_genes.tsv,
#         UP_/DOWN_Thalassiosira_pseudonana_<contrast>_significant_degs.tsv
suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
cts <- as.matrix(read.csv(args[1], row.names = 1, check.names = FALSE))
map <- read.csv(args[2]); rownames(map) <- map$run
out <- args[3]; dir.create(out, showWarnings = FALSE, recursive = TRUE)

map <- map[colnames(cts), ]                                   # runs present in the count matrix
col <- t(rowsum(t(cts), map$sample))                          # sum technical runs per biological sample
cd <- unique(map[, c("sample", "iron", "co2", "phase")]); rownames(cd) <- cd$sample; cd <- cd[colnames(col), ]
cd$Midday_Midnight <- factor(ifelse(cd$phase == "Light", "Midday", "Midnight"))
cd$Air_CO2 <- factor(ifelse(cd$co2 == "Low", "Air", "CO2"))
cd$iron <- factor(cd$iron)
write.csv(col, file.path(out, "counts_24_samples.csv")); write.csv(cd, file.path(out, "coldata_24_samples.csv"))

dds <- DESeq(DESeqDataSetFromMatrix(col, cd, ~ iron + Air_CO2 + Midday_Midnight))
contrasts <- list(midday_midnight = c("Midday_Midnight", "Midday", "Midnight"),   # positive log2FC: higher at midday
                  air_CO2 = c("Air_CO2", "Air", "CO2"))                           # positive log2FC: higher in air
for (k in names(contrasts)) {
  r <- as.data.frame(results(dds, contrast = contrasts[[k]]))
  r <- cbind(Gene = sub("\\|.*$", "", rownames(r)), r)        # drop the "|SYMBOL" suffix of some gene IDs
  write.table(r, file.path(out, sprintf("DESeq2_%s_all_genes.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
  s <- r[!is.na(r$padj) & r$padj <= 0.05 & abs(r$log2FoldChange) >= 1, ]
  s <- s[order(s$padj), ]
  write.table(s[s$log2FoldChange > 0, ], file.path(out, sprintf("UP_Thalassiosira_pseudonana_%s_significant_degs.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(s[s$log2FoldChange < 0, ], file.path(out, sprintf("DOWN_Thalassiosira_pseudonana_%s_significant_degs.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
}
