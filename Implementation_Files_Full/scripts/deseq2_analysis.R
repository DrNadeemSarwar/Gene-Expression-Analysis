
# scripts/deseq2_analysis.R
args <- commandArgs(trailingOnly = TRUE)
counts_file <- args[1]; meta_file <- args[2]; out_csv <- args[3]
suppressPackageStartupMessages({ library(DESeq2); library(data.table); library(tidyverse); library(apeglm) })
counts <- data.table::fread(counts_file); rownames(counts) <- counts$gene; counts$gene <- NULL
meta <- read.csv(meta_file, stringsAsFactors = FALSE); rownames(meta) <- meta$sample
meta$group <- factor(meta$group, levels=c("control","case")); meta$sex <- factor(meta$sex)
dds <- DESeqDataSetFromMatrix(countData=as.matrix(counts), colData=meta[colnames(counts),], design=~ sex + age + group)
dds <- DESeq(dds)
res <- lfcShrink(dds, coef="group_case_vs_control", type="apeglm"); res <- as.data.frame(res); res$gene <- rownames(res); res <- dplyr::arrange(res, padj, pvalue)
write.csv(res, out_csv, row.names = FALSE)
png("results/figures/volcano.png", width=1400, height=1000, res=150)
with(res, plot(log2FoldChange, -log10(padj), pch=20, xlab="log2 Fold Change", ylab="-log10(FDR)")); abline(h=-log10(0.05), lty=2); abline(v=c(-1,1), lty=3); title("Volcano: case vs control"); dev.off()
