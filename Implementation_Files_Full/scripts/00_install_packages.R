
# scripts/00_install_packages.R
pkgs_cran <- c("data.table","ggplot2","pheatmap","tidyverse")
pkgs_bioc <- c("DESeq2","apeglm","fgsea","AnnotationDbi","org.Hs.eg.db")
install.packages("BiocManager", repos="https://cloud.r-project.org")
for (p in pkgs_cran) if (!requireNamespace(p, quietly=TRUE)) install.packages(p, repos="https://cloud.r-project.org")
BiocManager::install(pkgs_bioc, update=FALSE, ask=FALSE)
