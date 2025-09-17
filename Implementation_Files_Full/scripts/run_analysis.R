
# scripts/run_analysis.R
dir.create("results", showWarnings = FALSE); dir.create("results/figures", showWarnings = FALSE)
system2("Rscript", c("scripts/deseq2_analysis.R", "data_example/counts_matrix.csv", "config/metadata.csv", "results/deseq2_results.csv"))
system2("Rscript", c("scripts/gsea_and_plots.R", "results/deseq2_results.csv", "results/fgsea_results.csv",
                    "results/figures/volcano.png", "results/figures/heatmap.png"))
cat("Done. See results/\n")
