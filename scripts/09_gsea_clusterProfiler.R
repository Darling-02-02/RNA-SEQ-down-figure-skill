# Stage 09: calculate GO and KEGG GSEA, without drawing figures.
if (Sys.getenv('RNA_REVIEW_STEP') != '09' || !nzchar(Sys.getenv('RNA_REVIEW_RUN')) ||
    !file.exists('.review-run') ||
    !identical(readLines('.review-run', warn = FALSE), Sys.getenv('RNA_REVIEW_RUN'))) {
  stop('Run stage 09 through workflow.py from a valid review project.', call. = FALSE)
}

# Only use Rscript's own filename to find the bundled lookups. Project paths
# (including the sentinel above) are relative to the workflow's working directory.
script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
if (length(script_file) != 1L || length(commandArgs(trailingOnly = TRUE))) {
  stop('Use workflow.py; stage 09 takes no arguments.', call. = FALSE)
}
script_dir <- dirname(normalizePath(script_file, mustWork = TRUE))
min_size <- 10L
max_size <- 500L

read_lookup <- function(filename, columns) {
  d <- read.delim(file.path(script_dir, filename), colClasses = 'character',
                  quote = '', check.names = FALSE, fileEncoding = 'UTF-8-BOM')
  if (!all(columns %in% names(d))) stop('Unexpected columns in ', filename)
  d
}

go <- read_lookup('GO_basic_Description.txt', c('GO_IDs', 'Class', 'Description'))
prefix <- c(BP = 'Biological Process:', CC = 'Cellular Component:', MF = 'Molecular Function:')
go_labels <- trimws(go$Description)
has_class <- go$Class %in% names(prefix) & !is.na(go_labels) & nzchar(go_labels)
go_labels[has_class] <- paste(prefix[go$Class[has_class]], go_labels[has_class])
go_names <- setNames(go_labels, go$GO_IDs)
kegg <- read_lookup('kegg_pathway_description.tsv', c('KEGG_Pathway', 'Description'))
kegg_names <- setNames(trimws(kegg$Description), sub('^map', 'ko', tolower(kegg$KEGG_Pathway)))

# 22-column eggNOG schema: query, GOs, KEGG_Pathway are columns 1, 10, 13.
cols <- c('query', 'seed_ortholog', 'evalue', 'score', 'eggNOG_OGs', 'max_annot_lvl',
          'farthest_donor_lineage', 'COG_category', 'Preferred_name', 'GOs', 'EC',
          'KEGG_ko', 'KEGG_Pathway', 'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass',
          'BRITE', 'KEGG_TC', 'CAZy', 'BiGG_Reaction', 'PFAMs', 'annotation_confidence')
ann <- read.delim(file.path('eggnog', 'query.emapper.annotations'), comment.char = '#',
                  header = FALSE, col.names = cols, row.names = NULL, colClasses = 'character',
                  quote = '', fill = TRUE, check.names = FALSE, na.strings = '')
if (ncol(ann) != length(cols)) stop('Expected 22 eggNOG columns.')
genes <- sub('\\.t[0-9]+$', '', trimws(ann$query))

term_map <- function(values, pattern, genes, lookup) {
  ids <- regmatches(values, gregexpr(pattern, values, perl = TRUE))
  terms <- as.character(unlist(ids, use.names = FALSE))
  terms <- sub('^([0-9]{5})$', 'ko\\1', terms)
  pairs <- data.frame(term = terms, gene = rep(genes, lengths(ids)), stringsAsFactors = FALSE)
  pairs <- unique(pairs[!is.na(pairs$gene) & nzchar(pairs$gene), , drop = FALSE])
  terms <- unique(pairs$term)
  labels <- unname(lookup[terms])
  missing <- is.na(labels) | !nzchar(labels)
  labels[missing] <- terms[missing]
  list(pairs = pairs, labels = data.frame(term = terms, name = labels, stringsAsFactors = FALSE))
}

maps <- list(go = term_map(ann$GOs, 'GO:[0-9]{7}(?![0-9])', genes, go_names),
             kegg = term_map(ann$KEGG_Pathway, '(?<![0-9])[0-9]{5}(?![0-9])', genes, kegg_names))

rank_genes <- function(path) {
  d <- read.csv(path, check.names = FALSE, colClasses = 'character', fileEncoding = 'UTF-8-BOM')
  if (!all(c('gene_id', 'stat') %in% names(d))) stop('Expected gene_id and stat in ', path)
  ids <- trimws(d$gene_id)
  stat <- as.numeric(d$stat)
  # Retain the original signed two-sided z fallback only for valid probabilities.
  if (any(!is.finite(stat)) && all(c('pvalue', 'log2FoldChange') %in% names(d))) {
    p <- as.numeric(d$pvalue)
    fc <- as.numeric(d$log2FoldChange)
    use <- !is.finite(stat) & is.finite(p) & p >= 0 & p <= 1 & is.finite(fc)
    stat[use] <- sign(fc[use]) * qnorm(pmax(p[use], .Machine$double.xmin) / 2, lower.tail = FALSE)
  }
  keep <- is.finite(stat) & !is.na(ids) & nzchar(ids)
  ranked <- setNames(stat[keep], ids[keep])
  ranked <- ranked[!duplicated(names(ranked))]
  if (length(ranked) != nrow(d)) message(path, ': retained ', length(ranked), '/', nrow(d),
                                        ' finite ranks with distinct nonempty gene IDs (first valid row per ID).')
  # Break ties reproducibly without jittering the statistic or changing ES weights.
  if (anyDuplicated(ranked)) message(path, ': ties ordered by gene ID; tied ranks are not unique evidence.')
  ranked[order(-ranked, names(ranked), method = 'radix')]
}

empty_result <- data.frame(ID = character(), Description = character(), setSize = integer(),
                           enrichmentScore = numeric(), NES = numeric(), pvalue = numeric(),
                           p.adjust = numeric(), qvalue = numeric(), rank = integer(),
                           leading_edge = character(), core_enrichment = character())

calculate_gsea <- function(ranked, mapping) {
  if (length(ranked) <= min_size || length(unique(ranked)) < 2L) return(NULL)
  pairs <- mapping$pairs
  pairs <- pairs[pairs$gene %in% names(ranked), , drop = FALSE]
  if (!nrow(pairs)) return(NULL)
  # Set sizes are the ranked overlap, not all annotated genes. Weighted ES
  # also requires at least one miss and some nonzero hit weight.
  sizes <- table(pairs$term)
  valid <- names(sizes)[sizes >= min_size & sizes <= max_size & sizes < length(ranked)]
  valid <- intersect(valid, pairs$term[ranked[pairs$gene] != 0])
  if (!length(valid)) return(NULL)
  pairs <- pairs[pairs$term %in% valid, , drop = FALSE]
  labels <- mapping$labels[mapping$labels$term %in% valid, , drop = FALSE]
  set.seed(20261221)
  clusterProfiler::GSEA(geneList = ranked, TERM2GENE = pairs, TERM2NAME = labels,
                        exponent = 1, pvalueCutoff = 1, pAdjustMethod = 'BH',
                        minGSSize = min_size, maxGSSize = max_size, verbose = FALSE, seed = TRUE)
}

comparisons <- list.dirs('02_DEG', recursive = FALSE, full.names = TRUE)
comparisons <- comparisons[file.exists(file.path(comparisons, 'all_genes.csv'))]
if (!length(comparisons)) stop('No 02_DEG/<comparison>/all_genes.csv inputs found.')
for (comp in comparisons) {
  ranked <- rank_genes(file.path(comp, 'all_genes.csv'))
  out <- file.path('07gsea', basename(comp))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  for (lab in names(maps)) {
    obj <- calculate_gsea(ranked, maps[[lab]])
    prefix <- file.path(out, paste0('gsea_', lab))
    result <- if (is.null(obj)) empty_result else obj@result
    if (!nrow(result)) {
      result <- empty_result
      message(prefix, ': no testable gene sets or no returned results; writing headers only.')
    } else {
      message(prefix, ': ', nrow(result), ' results.')
    }
    write.csv(result, paste0(prefix, '.csv'), row.names = FALSE, fileEncoding = 'UTF-8')
    saveRDS(obj, paste0(prefix, '.rds'))
  }
}
