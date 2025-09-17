
# scripts/gsea_and_plots.R
args <- commandArgs(trailingOnly = TRUE)
res_file <- args[1]; gsea_out <- args[2]; volcano_png <- args[3]; heatmap_png <- args[4]
suppressPackageStartupMessages({ library(fgsea); library(data.table); library(tidyverse); library(pheatmap); library(AnnotationDbi); library(org.Hs.eg.db) })
res <- read.csv(res_file, stringsAsFactors = FALSE); res <- res[!is.na(res$stat) & !is.na(res$padj), ]
ranks <- res$stat; names(ranks) <- res$gene
go2eg <- suppressMessages(AnnotationDbi::as.list(org.Hs.eg.db::GOBP2EG)); eg2symbol <- suppressMessages(AnnotationDbi::as.list(org.Hs.eg.db::SYMBOL))
paths <- lapply(go2eg, function(e) unique(eg2symbol[intersect(e, names(eg2symbol))])); paths <- lapply(paths, function(x) unname(unlist(x)))
paths <- paths[ lengths(paths) >= 10 & lengths(paths) <= 300 ]
fg <- fgsea(pathways = paths, stats = ranks, nperm = 2000); fg <- fg[order(fg$padj),]; write.csv(fg, gsea_out, row.names = FALSE)
top <- head(res[order(-abs(res$stat)), "gene"], 30); mat <- matrix(res$stat[match(top, res$gene)], nrow=length(top)); rownames(mat) <- top; colnames(mat) <- "stat"
png(heatmap_png, width=1400, height=1000, res=150); pheatmap(mat, cluster_rows=TRUE, cluster_cols=FALSE, main="Top DE genes (by Wald stat)"); dev.off()
