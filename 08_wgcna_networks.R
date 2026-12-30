# Signed WGCNA networks, module-trait correlations, permutation ANOVA and module membership (kME).
# usage: Rscript 08_wgcna_networks.R <species> [<species> ...]
# input:  wgcna_in/<species>_counts.tsv (raw gene counts), wgcna_in/<species>_design.tsv (sample + one column per factor)
# output: wgcna_out/<species>_*.tsv
suppressPackageStartupMessages({library(WGCNA); library(DESeq2)})
Sys.setenv(ALLOW_WGCNA_THREADS = "8"); allowWGCNAThreads(nThreads = 8); options(stringsAsFactors = FALSE); set.seed(42)
# WGCNA::cor must mask stats::cor
cor <- WGCNA::cor; corFast <- WGCNA::corFast
dir.create("wgcna_out", showWarnings = FALSE)

run_species <- function(sp) {
  cnt <- as.matrix(read.delim(sprintf("wgcna_in/%s_counts.tsv", sp), row.names=1, check.names=FALSE))
  # gene IDs: drop the "|SYMBOL" suffix carried by some count matrices
  rownames(cnt) <- sub("\\|.*$", "", rownames(cnt))
  stopifnot(!any(duplicated(rownames(cnt))))
  des <- read.delim(sprintf("wgcna_in/%s_design.tsv", sp), check.names=FALSE)
  rownames(des) <- des$sample
  stopifnot(all(colnames(cnt) %in% des$sample))
  des <- des[colnames(cnt), , drop=FALSE]          # align samples by name
  fac <- setdiff(colnames(des), "sample")
  # reference level = control condition
  REF <- list(light="lowlight", co2=c("Air","Co2low","CO2_normal"),
              time=c("Midday","Day"), exposure="Short")
  for (f in fac) {
    lv <- sort(unique(des[[f]]))
    r0 <- intersect(REF[[f]], lv)
    if (length(r0)) lv <- c(r0[1], setdiff(lv, r0[1]))
    des[[f]] <- factor(des[[f]], levels = lv)
  }

  # ---- VST -----------------------------------------------------------
  frm <- as.formula(paste("~", paste(fac, collapse=" + ")))
  dds <- DESeqDataSetFromMatrix(cnt, des, frm)
  nmin <- max(3, floor(min(table(des[[fac[1]]]))/2))
  keep <- rowSums(counts(dds) >= 10) >= nmin
  dds <- dds[keep, ]
  vsd <- vst(dds, blind = FALSE, nsub = min(1000, sum(keep)))
  expr <- assay(vsd)
  datExpr <- as.data.frame(t(expr))
  gsg <- goodSamplesGenes(datExpr, verbose = 0)
  if (!gsg$allOK) { datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]; des <- des[gsg$goodSamples, , drop=FALSE] }

  png(sprintf("wgcna_out/%s_sample_clustering.png", sp), 1200, 700, res=130)
  lb <- if (length(fac)==1) paste(rownames(datExpr), des[[fac[1]]], sep=" / ") else
        paste(rownames(datExpr), des[[fac[1]]], des[[fac[2]]], sep="/")
  plot(hclust(dist(datExpr), method="average"), labels=lb, cex=0.6,
       main=sprintf("%s - sample clustering", sp), sub="", xlab="")
  dev.off()

  # ---- soft-thresholding power ----------------------------------------
  sft <- pickSoftThreshold(datExpr, powerVector=1:30, networkType="signed", verbose=0)
  fit <- -sign(sft$fitIndices[,3]) * sft$fitIndices[,2]
  # if no power reaches R2 = 0.85, use the WGCNA recommendation
  # for signed networks given the number of samples (WGCNA FAQ, item 6)
  nS <- nrow(datExpr)
  dflt <- if (nS < 20) 18 else if (nS < 30) 16 else if (nS < 40) 14 else 12
  if (!is.na(sft$powerEstimate)) { power <- sft$powerEstimate; how <- "R2>=0.85" }
  else { power <- dflt; how <- sprintf("default signed n=%d", nS) }
  write.table(cbind(sft$fitIndices, fit_signed=fit), sprintf("wgcna_out/%s_soft_threshold.tsv", sp),
              sep="\t", row.names=FALSE, quote=FALSE)
  png(sprintf("wgcna_out/%s_threshold.png", sp), 900, 700, res=130)
  plot(sft$fitIndices[,1], fit, type="n", xlab="power", ylab="scale-free R2",
       main=sprintf("%s - soft-threshold power", sp))
  text(sft$fitIndices[,1], fit, labels=sft$fitIndices[,1], cex=0.8, col="#c1272d")
  abline(h=0.85, lty=2, col="grey40"); dev.off()

  # ---- modules ---------------------------------------------------------
  net <- blockwiseModules(datExpr, power=power, networkType="signed", TOMType="signed",
                          deepSplit=2, minModuleSize=30, mergeCutHeight=0.25,
                          pamRespectsDendro=FALSE, numericLabels=TRUE,
                          maxBlockSize=25000, verbose=0)
  mc <- labels2colors(net$colors)
  MEs <- orderMEs(moduleEigengenes(datExpr, mc)$eigengenes)
  tb <- sort(table(mc), decreasing=TRUE)
  kME <- signedKME(datExpr, MEs)
  kme_own <- vapply(seq_along(mc), function(i) {
    if (mc[i] == "grey") NA_real_ else kME[i, paste0("kME", mc[i])]
  }, numeric(1))
  write.table(data.frame(gene=colnames(datExpr), color=mc, kME=kme_own),
              sprintf("wgcna_out/%s_gene_modules.tsv", sp), sep="\t", row.names=FALSE, quote=FALSE)
  write.table(cbind(des, MEs), sprintf("wgcna_out/%s_eigengenes.tsv", sp),
              sep="\t", row.names=FALSE, quote=FALSE)
  png(sprintf("wgcna_out/%s_dendrogram.png", sp), 1400, 800, res=130)
  plotDendroAndColors(net$dendrograms[[1]], mc[net$blockGenes[[1]]], "modules",
                      dendroLabels=FALSE, addGuide=TRUE,
                      main=sprintf("%s - gene dendrogram", sp)); dev.off()

  # ---- module-trait correlations (one contrast at a time) ---------------
  res <- do.call(rbind, lapply(fac, function(f) {
    lv <- levels(des[[f]])
    do.call(rbind, lapply(lv[-1], function(l) {
      k <- des[[f]] %in% c(lv[1], l)
      tr <- as.numeric(des[[f]][k] == l)
      r <- cor(MEs[k, ], tr, use="p")
      data.frame(factor=f, contrast=sprintf("%s vs %s", l, lv[1]), module=rownames(r),
                 r=as.vector(r), p=as.vector(corPvalueStudent(r, sum(k))), n=sum(k))
    }))
  }))
  res$padj <- p.adjust(res$p, method="BH")
  write.table(res, sprintf("wgcna_out/%s_module_trait.tsv", sp), sep="\t", row.names=FALSE, quote=FALSE)

  # ---- permutation ANOVA on module eigengenes, each factor --------------
  Fst <- function(v, g) summary(aov(v ~ g))[[1]][1, "F value"]
  np <- 10000
  pa <- do.call(rbind, lapply(fac, function(f) {
    gf <- des[[f]]
    do.call(rbind, lapply(colnames(MEs), function(m) {
      v <- MEs[[m]]; f0 <- Fst(v, gf)
      data.frame(module=m, factor=f, F=f0,
                 p_perm=mean(replicate(np, Fst(sample(v), gf)) >= f0 - 1e-12))
    }))
  }))
  pa$padj_perm <- p.adjust(pa$p_perm, method="BH")
  write.table(pa[order(pa$p_perm), ], sprintf("wgcna_out/%s_perm_anova.tsv", sp),
              sep="\t", row.names=FALSE, quote=FALSE)

  # ---- top genes per module by kME --------------------------------------
  hubs <- do.call(rbind, lapply(setdiff(unique(mc), "grey"), function(m) {
    g <- colnames(datExpr)[mc==m]; k <- kME[g, paste0("kME", m)]
    o <- order(-k)
    data.frame(module=m, module_size=length(g), gene=g[o[1]], kME=k[o[1]],
               gene2=g[o[2]], gene3=g[o[3]])
  }))
  write.table(hubs[order(-hubs$module_size), ], sprintf("wgcna_out/%s_hubs.tsv", sp),
              sep="\t", row.names=FALSE, quote=FALSE)
  invisible(NULL)
}

args <- commandArgs(trailingOnly=TRUE)
for (sp in args) run_species(sp)
