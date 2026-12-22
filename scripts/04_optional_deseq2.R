#!/usr/bin/env Rscript
# 04_optional_deseq2.R
# The unreplicated workflow uses edgeR fixed-BCV as its primary analysis.
# This script never substitutes a DESeq2 result; it records why the branch
# did not run so the delivery cannot be mistaken for a completed DESeq2 test.

if (Sys.getenv('RNA_REVIEW_STEP') != '04' || !nzchar(Sys.getenv('RNA_REVIEW_RUN')) ||
    !file.exists('.review-run') ||
    !identical(readLines('.review-run', warn = FALSE), Sys.getenv('RNA_REVIEW_RUN'))) {
  stop('Run the DESeq2 not-run record through workflow.py from a review project.', call. = FALSE)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript 04_optional_deseq2.R counts.tsv sample_groups.tsv output_dir")
map <- read.delim(args[[2]], stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("sample", "group") %in% names(map))) stop("mapping file needs sample and group columns")
dir.create(args[[3]], recursive = TRUE, showWarnings = FALSE)
message_text <- if (any(table(map$group) < 2)) {
  "DESeq2 was not run: at least one group has fewer than two biological replicates. Use edgeR fixed-BCV as the primary exploratory analysis."
} else {
  "DESeq2 was not run: this skill does not implement a DESeq2 sensitivity branch. Run a separately approved DESeq2 analysis and keep it separate from edgeR results."
}
writeLines(message_text, file.path(args[[3]], "deseq2_not_run.txt"))
cat(message_text, "\n")
