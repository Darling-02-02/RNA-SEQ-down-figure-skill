#!/usr/bin/env Rscript
# 03_edgeR_unreplicated.R
# Usage: Rscript 03_edgeR_unreplicated.R counts.tsv sample_groups.tsv comparisons.tsv output_dir [BCV]
#
# comparisons.tsv must list the human-approved pairs, with columns
# group_1 and group_2 (control_group / experiment_group are also accepted).
# Output name is group_1_vs_group_2 and positive log2FC means group_1 > group_2.

if (Sys.getenv('RNA_REVIEW_STEP') != '03' || !nzchar(Sys.getenv('RNA_REVIEW_RUN')) ||
    !file.exists('.review-run') ||
    !identical(readLines('.review-run', warn = FALSE), Sys.getenv('RNA_REVIEW_RUN'))) {
  stop('Run edgeR through workflow.py from a review project.', call. = FALSE)
}

suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) {
  stop("usage: Rscript 03_edgeR_unreplicated.R counts.tsv sample_groups.tsv comparisons.tsv output_dir [BCV]")
}
count_file <- args[[1]]
map_file <- args[[2]]
comparison_file <- args[[3]]
out_root <- args[[4]]
bcv <- if (length(args) >= 5) as.numeric(args[[5]]) else 0.4
if (!is.finite(bcv) || bcv <= 0) stop("BCV must be positive")

map <- read.delim(map_file, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("sample", "group") %in% names(map))) stop("mapping file needs sample and group columns")
if (anyDuplicated(map$sample)) stop("mapping file contains duplicated sample rows")
if (anyDuplicated(map$group)) stop("this workflow requires one library per group; use 04_optional_deseq2.R for replicated groups")

comparisons <- read.delim(comparison_file, stringsAsFactors = FALSE, check.names = FALSE)
if (all(c("group_1", "group_2") %in% names(comparisons))) {
  comparisons <- comparisons[, c("group_1", "group_2")]
} else if (all(c("control_group", "experiment_group") %in% names(comparisons))) {
  comparisons <- comparisons[, c("control_group", "experiment_group")]
  names(comparisons) <- c("group_1", "group_2")
} else {
  stop("comparisons file needs group_1/group_2 columns (or control_group/experiment_group)")
}
comparisons$group_1 <- as.character(comparisons$group_1)
comparisons$group_2 <- as.character(comparisons$group_2)
if (!nrow(comparisons)) stop("comparisons file is empty")
if (any(comparisons$group_1 == comparisons$group_2)) stop("a comparison compares a group with itself")
missing_groups <- setdiff(unique(c(comparisons$group_1, comparisons$group_2)), map$group)
if (length(missing_groups)) stop("comparison groups absent from mapping: ", paste(missing_groups, collapse = ", "))
comparison_names <- paste0(comparisons$group_1, "_vs_", comparisons$group_2)
if (anyDuplicated(comparison_names)) stop("duplicated comparison in comparisons file")

counts <- read.delim(count_file, row.names = 1, check.names = FALSE)
counts <- as.matrix(counts)
if (!all(map$sample %in% colnames(counts))) stop("mapping contains samples absent from count matrix")
counts <- counts[, map$sample, drop = FALSE]
if (anyNA(counts) || any(counts < 0) || any(abs(counts - round(counts)) > 1e-8)) stop("counts must be non-negative integers")
storage.mode(counts) <- "integer"

dir.create(out_root, recursive = TRUE, showWarnings = FALSE)
write.csv(map, file.path(out_root, "sample_groups_resolved.csv"), row.names = FALSE)

manifest_rows <- vector("list", nrow(comparisons))
for (i in seq_len(nrow(comparisons))) {
  group_a <- comparisons$group_1[[i]]
  group_b <- comparisons$group_2[[i]]
  name <- comparison_names[[i]]
  out <- file.path(out_root, name)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  samples <- c(map$sample[map$group == group_a], map$sample[map$group == group_b])
  if (length(samples) != 2) stop(sprintf("comparison %s does not resolve to one library per group", name))
  # exactTest(pair = c(2, 1)) returns level 1 minus level 2 in edgeR;
  # put group_a first so positive log2FC means group_1 > group_2.
  group <- factor(map$group[match(samples, map$sample)], levels = c(group_a, group_b))
  dge <- DGEList(counts = counts[, samples, drop = FALSE], group = group)
  keep <- filterByExpr(dge, group = group)
  dge <- dge[keep, , keep.lib.sizes = FALSE]
  dge <- calcNormFactors(dge, method = "TMM")
  if (!nrow(dge)) stop(sprintf("no genes passed filtering for %s", name))
  et <- exactTest(dge, pair = c(2, 1), dispersion = bcv^2, prior.count = 1)
  tab <- topTags(et, n = Inf, sort.by = "PValue")$table
  eff_lib <- dge$samples$lib.size * dge$samples$norm.factors
  norm_counts <- sweep(dge$counts, 2, eff_lib, "/") * mean(eff_lib)
  log_cpm <- rowMeans(cpm(dge, log = TRUE, prior.count = 1))
  p_for_z <- pmin(pmax(tab$PValue, .Machine$double.xmin), 1 - 1e-16)
  stat <- sign(tab$logFC) * qnorm(p_for_z / 2, lower.tail = FALSE)
  stat[!is.finite(stat)] <- NA_real_
  lfc_se <- abs(tab$logFC / stat)
  lfc_se[!is.finite(lfc_se)] <- NA_real_
  padj <- if (!is.null(tab$FDR)) tab$FDR else p.adjust(tab$PValue, method = "BH")
  out_tab <- data.frame(
    gene_id = rownames(tab),
    baseMean = rowMeans(norm_counts[rownames(tab), , drop = FALSE]),
    log2FoldChange = tab$logFC,
    lfcSE = lfc_se,
    stat = stat,
    pvalue = tab$PValue,
    padj = padj,
    logCPM = as.numeric(log_cpm[rownames(tab)]),
    stringsAsFactors = FALSE
  )
  significant <- (out_tab$padj < 0.10) & (abs(out_tab$log2FoldChange) >= 1)
  out_tab$significance <- ifelse(significant, ifelse(out_tab$log2FoldChange > 0, "up", "down"), "normal")
  sig_tab <- out_tab[significant, , drop = FALSE]
  write.csv(out_tab, file.path(out, "all_genes.csv"), row.names = FALSE)
  write.csv(sig_tab, file.path(out, "sig.csv"), row.names = FALSE)
  manifest_rows[[i]] <- data.frame(
    comparison = name, group_1 = group_a, group_2 = group_b,
    sample_1 = samples[[1]], sample_2 = samples[[2]],
    genes_input = nrow(counts), genes_after_filter = nrow(dge),
    sig_genes = nrow(sig_tab), bcv = bcv, fdr_threshold = 0.10,
    logfc_threshold = 1, stringsAsFactors = FALSE
  )
}
manifest <- do.call(rbind, manifest_rows)
write.csv(manifest, file.path(out_root, "comparison_manifest.csv"), row.names = FALSE)
writeLines(
  c(
    sprintf("BCV=%.3f", bcv),
    "method=edgeR exactTest",
    "normalization=TMM",
    "filter=filterByExpr",
    "candidate rule=padj<0.10 and abs(log2FC)>=1",
    "direction=group_1_vs_group_2; positive log2FC means group_1 higher",
    "interpretation=exploratory because biological replicates are absent"
  ),
  file.path(out_root, "parameters.txt")
)
