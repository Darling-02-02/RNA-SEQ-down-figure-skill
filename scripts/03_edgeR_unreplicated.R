#!/usr/bin/env Rscript
# 03_edgeR_unreplicated.R
# Usage: Rscript 01_edgeR_unreplicated.R counts.tsv sample_groups.tsv output_dir [BCV]

suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript 03_edgeR_unreplicated.R counts.tsv sample_groups.tsv output_dir [BCV]")
count_file <- args[[1]]
map_file <- args[[2]]
out_root <- args[[3]]
bcv <- if (length(args) >= 4) as.numeric(args[[4]]) else 0.4
if (!is.finite(bcv) || bcv <= 0) stop("BCV must be positive")

map <- read.delim(map_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("sample", "group") %in% names(map))) stop("mapping file needs sample and group columns")
counts <- read.delim(count_file, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)
if (!all(map$sample %in% colnames(counts))) stop("mapping contains samples absent from count matrix")
counts <- counts[, map$sample, drop = FALSE]
if (anyNA(counts) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-8)) stop("counts must be non-negative integers")
storage.mode(counts) <- "integer"
if (anyDuplicated(map$group)) warning("replicated groups detected; this script is intended for one library per group")

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
write.csv(map, file.path(out_root, "sample_groups_resolved.csv"), row.names = FALSE)
groups <- unique(map$group)
if (length(groups) < 2) stop("at least two groups are required")

run_one <- function(group_a, group_b) {
  name <- paste0(group_a, "_vs_", group_b)
  out <- file.path(out_root, name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  samples <- map$sample[map$group %in% c(group_a, group_b)]
  group <- factor(map$group[match(samples, map$sample)], levels = c(group_b, group_a))
  dge <- DGEList(counts = counts[, samples, drop = FALSE], group = group)
  keep <- filterByExpr(dge, group = group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  if (!nrow(dge)) stop(sprintf("no genes passed filtering for %s", name))
  et <- exactTest(dge, pair = c(2, 1), dispersion = bcv^2, prior.count = 1)
  tab <- topTags(et, n = Inf, sort.by = "PValue")$table
  eff_lib <- dge$samples$lib.size * dge$samples$norm.factors
  norm_counts <- sweep(dge$counts, 2, eff_lib, "/") * mean(eff_lib)
  p <- pmin(pmax(tab$PValue, .Machine$double.xmin), 1 - 1e-16)
  stat <- sign(tab$logFC) * qnorm(p / 2, lower.tail = FALSE)
  stat[!is.finite(stat)] <- NA_real_
  out_tab <- data.frame(gene_id = rownames(tab), baseMean = rowMeans(norm_counts[rownames(tab), , drop = FALSE]), log2FoldChange = tab$logFC, lfcSE = NA_real_, stat = stat, pvalue = tab$PValue, padj = p.adjust(tab$PValue, method = "BH"), logCPM = rowMeans(cpm(dge, log = TRUE, prior.count = 1)), stringsAsFactors = FALSE)
  out_tab$significance <- ifelse(out_tab$padj < 0.10 & abs(out_tab$log2FoldChange) >= 1, ifelse(out_tab$log2FoldChange > 0, "up", "down"), "ns")
  sig_tab <- out_tab[out_tab$significance != "ns", , drop = FALSE]
  write.csv(out_tab, file.path(out, "all_genes.csv"), row.names = FALSE)
  write.csv(sig_tab, file.path(out, "sig.csv"), row.names = FALSE)
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    openxlsx::write.xlsx(out_tab, file.path(out, "all_genes.xlsx"), overwrite = TRUE)
    openxlsx::write.xlsx(sig_tab, file.path(out, "sig.xlsx"), overwrite = TRUE)
  }
  invisible(out_tab)
}
for (i in seq_len(length(groups) - 1)) for (j in (i + 1):length(groups)) run_one(groups[[i]], groups[[j]])
writeLines(c(sprintf("BCV=%.3f", bcv), "method=edgeR exactTest", "normalization=TMM", "filter=filterByExpr", "candidate rule=padj<0.10 and abs(log2FC)>=1", "interpretation=exploratory because biological replicates are absent"), file.path(out_root, "parameters.txt"))
