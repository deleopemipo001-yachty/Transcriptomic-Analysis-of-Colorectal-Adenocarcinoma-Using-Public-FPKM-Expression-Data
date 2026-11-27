#!/usr/bin/env Rscript
# =============================================================================
# Reproduce the preprint analysis (version 1.1)
# "Transcriptomic Analysis of Colorectal Adenocarcinoma Reveals Differentially
#  Expressed Genes and Dysregulated Biological Pathways Using Publicly Available
#  FPKM Expression Data" - A.-W. Ayandiran
#
# Standalone script (no Snakemake needed). It reproduces the published
# differential expression result exactly (12,407 genes; 927 DEGs: 440 up,
# 487 down) and regenerates the PCA figure with the corrected variance values.
#
# Input : GSE142279_FPKM.xls from GEO (plain tab-separated text despite the
#         .xls extension):
#         https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142279
# Usage : Rscript reproduce_preprint_limma.R <GSE142279_FPKM.xls> [out_dir] [original_DEGs.csv]
#         The optional third argument is the original limma output
#         (DEGs_from_GEO_FPKM.csv); if given, the script checks the
#         reproduction gene by gene.
# Needs : R >= 4.3 with limma and ggplot2.
#         Original analysis: R 4.5.1, limma 3.64.3. Verified identical with
#         limma 3.66.0.
#
# The same analysis also runs as the `preprint_comparison` target of the
# Snakemake workflow: https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de
# =============================================================================

suppressPackageStartupMessages({
  library(limma)
  library(ggplot2)
})
set.seed(1)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript reproduce_preprint_limma.R <GSE142279_FPKM.xls> [out_dir] [original_DEGs.csv]")
}
fpkm_path <- args[1]
out_dir <- if (length(args) >= 2) args[2] else "results"
orig_path <- if (length(args) >= 3) args[3] else NA
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# --- Parameters (as in the preprint) ----------------------------------------
# GSE142279 contains 40 samples (20 pairs: RC1-6, LC1-6, RE1-8). The preprint
# analysed the six RC pairs. This was verified empirically: the RC samples
# reproduce 12,407 filtered genes exactly (all 40 samples give 12,367).
samples <- c("RC1_N", "RC1_T", "RC2_N", "RC2_T", "RC3_N", "RC3_T",
             "RC4_N", "RC4_T", "RC5_N", "RC5_T", "RC6_N", "RC6_T")
gsm <- c("GSM4224323", "GSM4224324", "GSM4224325", "GSM4224326",
         "GSM4224327", "GSM4224328", "GSM4224329", "GSM4224330",
         "GSM4224331", "GSM4224332", "GSM4224333", "GSM4224334")
min_mean_log2 <- 1     # keep genes with mean log2(FPKM + 1) >= 1
padj_cut <- 0.05       # FDR (Benjamini-Hochberg) <= 0.05
lfc_cut <- 1           # |log2 fold change| >= 1

# --- 1. Read FPKM matrix ----------------------------------------------------
fpkm <- read.delim(fpkm_path, check.names = FALSE, stringsAsFactors = FALSE)
gene_ids <- fpkm[[1]]                      # first column: Ensembl gene ID
missing <- setdiff(samples, colnames(fpkm))
if (length(missing) > 0) stop("Samples not found in FPKM file: ", paste(missing, collapse = ", "))
E <- as.matrix(fpkm[, samples])
rownames(E) <- gene_ids
cat("FPKM matrix:", nrow(E), "genes; using", length(samples), "of", ncol(fpkm) - 1, "samples\n")

# --- 2. Transform, filter, collapse duplicates ------------------------------
E <- log2(E + 1)
E <- E[rowMeans(E) >= min_mean_log2, , drop = FALSE]
if (any(duplicated(rownames(E)))) E <- avereps(E, ID = rownames(E))
cat("Genes after filter:", nrow(E), "(preprint: 12,407)\n")

# --- 3. Paired limma-trend: ~ 0 + group + pair_id ---------------------------
meta <- data.frame(
  sample  = samples,
  GSM     = gsm,
  group   = factor(ifelse(grepl("_T$", samples), "Tumor", "Normal"), levels = c("Normal", "Tumor")),
  pair_id = factor(sub("_[TN]$", "", samples))
)
design <- model.matrix(~ 0 + group + pair_id, data = meta)
colnames(design)[1:2] <- c("Normal", "Tumor")
fit <- lmFit(E, design)
cont <- makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cont), trend = TRUE)
deg <- topTable(fit2, number = Inf, sort.by = "P")

sig <- deg[!is.na(deg$adj.P.Val) & deg$adj.P.Val <= padj_cut & abs(deg$logFC) >= lfc_cut, ]
n_up <- sum(sig$logFC > 0)
n_down <- sum(sig$logFC < 0)
cat("DEGs:", nrow(sig), "(up", n_up, "/ down", n_down, ") - preprint: 927 (440 / 487)\n")

write.csv(deg, file.path(out_dir, "DEGs_all_genes.csv"))           # same layout as the original output
write.csv(sig, file.path(out_dir, "DEGs_significant_FDR0.05_logFC1.csv"))
write.csv(meta, file.path(out_dir, "samples_used.csv"), row.names = FALSE)

# --- 4. Optional: gene-by-gene check against the original output ------------
if (!is.na(orig_path) && file.exists(orig_path)) {
  orig <- read.csv(orig_path, row.names = 1, check.names = FALSE)
  shared <- intersect(rownames(orig), rownames(deg))
  orig_sig <- rownames(orig)[orig$adj.P.Val <= padj_cut & abs(orig$logFC) >= lfc_cut]
  chk <- data.frame(
    check = c("original_genes", "reproduced_genes", "shared_genes",
              "identical_gene_set", "identical_DEG_calls",
              "max_abs_delta_logFC", "max_abs_delta_AveExpr", "max_abs_delta_adj.P.Val"),
    value = c(nrow(orig), nrow(deg), length(shared),
              setequal(rownames(orig), rownames(deg)),
              setequal(orig_sig, rownames(sig)),
              max(abs(orig[shared, "logFC"] - deg[shared, "logFC"])),
              max(abs(orig[shared, "AveExpr"] - deg[shared, "AveExpr"])),
              max(abs(orig[shared, "adj.P.Val"] - deg[shared, "adj.P.Val"])))
  )
  write.csv(chk, file.path(out_dir, "reproduction_check.csv"), row.names = FALSE)
  print(chk, row.names = FALSE)
}

# --- 5. PCA of the significant DEGs (Figure 1, corrected in v1.1) -----------
M <- E[rownames(sig), , drop = FALSE]
pca <- prcomp(t(M), center = TRUE, scale. = FALSE)
var_pct <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
cat("PCA on", nrow(M), "DEGs: PC1", var_pct[1], "% / PC2", var_pct[2], "% (v1.1: 71.5 / 9.0)\n")

pc <- data.frame(pca$x[, 1:2], sample = rownames(pca$x))
pc$group <- meta$group[match(pc$sample, meta$sample)]
p <- ggplot(pc, aes(PC1, PC2, colour = group, shape = group)) +
  geom_hline(yintercept = 0, colour = "grey85") +
  geom_vline(xintercept = 0, colour = "grey85") +
  geom_point(size = 3.5) +
  geom_text(aes(label = sample), vjust = -1.1, size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(Normal = "#2166AC", Tumor = "#B2182B")) +
  scale_shape_manual(values = c(Normal = 15, Tumor = 16)) +
  labs(
    x = paste0("PC1 (", var_pct[1], "% of variance)"),
    y = paste0("PC2 (", var_pct[2], "% of variance)"),
    colour = NULL, shape = NULL,
    title = "PCA of 927 DEGs, log2(FPKM + 1)",
    subtitle = "GSE142279, six tumour-normal pairs (RC1-RC6)"
  ) +
  scale_y_continuous(expand = expansion(mult = 0.15)) +
  theme_bw(base_size = 12) +
  theme(legend.position = "top")
ggsave(file.path(out_dir, "Figure1_PCA_v1.1.png"), p, width = 6.5, height = 5.5, dpi = 300)
ggsave(file.path(out_dir, "Figure1_PCA_v1.1.pdf"), p, width = 6.5, height = 5.5)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "sessionInfo.txt"))
cat("Done. Outputs written to", normalizePath(out_dir), "\n")
