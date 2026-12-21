#!/usr/bin/env Rscript
# 02_optional_deseq2.R
# This branch is intentionally conservative for one-library-per-group designs.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: Rscript 02_optional_deseq2.R counts.tsv sample_groups.tsv output_dir")
map <- read.delim(args[[2]], stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("sample", "group") %in% names(map))) stop("mapping file needs sample and group columns")
if (any(table(map$group) < 2)) {
  dir.create(args[[3]], recursive = TRUE, showWarnings = FALSE)
  writeLines("DESeq2 was not run: at least one group has fewer than two biological replicates. Use edgeR fixed-BCV as the primary exploratory analysis.", file.path(args[[3]], "deseq2_not_run.txt"))
  quit(save = "no", status = 0)
}
suppressPackageStartupMessages(library(DESeq2))
message("Replicates detected. Run the project-approved DESeq2 design and keep its results separate from edgeR.")
