# Transcriptomic Analysis of Colorectal Adenocarcinoma Using Public FPKM Expression Data

Version 1.1 correction (November 2026)

The analysis in this repository was reproduced exactly in an open, version-pinned Snakemake workflow: [snakemake-rnaseq-de](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de). The differential expression results did not change (12,407 genes tested; 927 DEGs: 440 up, 487 down), but the reproduction revealed errors in how the preprint described the analysis. Version 1.1 corrects them:

| Item | Version 1.0 (incorrect) | Version 1.1 (corrected) |
|---|---|---|
| Samples analysed | 4 samples (2 tumour, 2 normal) | **12 samples: 6 tumour–normal pairs (RC1–RC6, GSM4224323–GSM4224334)**, out of the 20 pairs in GSE142279 |
| PCA variance (927 DEGs) | PC1 96.3%, PC2 2.0% | **PC1 71.5%, PC2 9.0%** (the original values could not be reproduced) |
| PCA input | "variance-stabilised values" | **log2(FPKM + 1)** |
| Significant KEGG pathways | 15 | **14** |
| Pathway gene counts | CAMs 17, NF-κB 12, p53 11 | **CAMs 18, NF-κB 13, p53 12** |
| Volcano plot dashed line | FDR = 0.05 | **nominal p = 0.05** |
| References | 6 with wrong details or unsupported claims | corrected (see the v1.1 PDF) |

**Why only the RC pairs?** **Why only the RC pairs?** The analysis was deliberately restricted to the six RC tumour–normal pairs (RC1–RC6) to minimise anatomical heterogeneity and maintain a more consistent basis for comparison. This sample selection was also supported by empirical validation: the 12 RC samples reproduced the preprint's published total of 12,407 genes exactly, whereas including all 40 samples yielded 12,367 genes.

**Independent check.** A raw-count DESeq2 re-analysis of the same 12 samples (HISAT2 → featureCounts → DESeq2, paired design) confirmed 896 of the 899 DEGs it could test (99.7%), all with the same direction of change. 20 of the 22 enriched pathways were shared. Details are in [the comparison write-up](https://github.com/deleopemipo001-yachty/snakemake-rnaseq-de/blob/main/docs/preprint_comparison.md).

### Reproduce the analysis

1. Download `GSE142279_FPKM.xls.gz` from [GEO GSE142279](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE142279) and unzip it.
2. Run the script. It needs R with `limma` and `ggplot2`:

```bash
Rscript scripts/reproduce_preprint_limma.R GSE142279_FPKM.xls results
```

Expected console output: `Genes after filter: 12407`, `DEGs: 927 (up 440 / down 487)`, `PC1 71.5 % / PC2 9 %`.
Original environment: R 4.5.1, limma 3.64.3. Results are identical with limma 3.66.0.
