# 16_plot_figures.R
# Reusable R plotting code for clusterProfiler GSEA figures.
# This file preserves the project figure types, Arial font, PNG/PDF output,
# wrapped labels, and legends below multi-pathway panels.
# The main analysis instructions are in SKILL.md.

# GSEA with clusterProfiler + enrichplot, using eggNOG-derived GO/KEGG gene sets.
#
# Usage:
#   Rscript 13_gsea_clusterProfiler.R <project_root> <eggnog_annotations> [comparison_name]
#
# <project_root> must contain:
#   diff/<comparison>/all_genes.csv       edgeR result table with columns gene_id, stat
#   GO_basic_Description.txt              GO id -> description/class
#   kegg_pathway_description.tsv          KEGG pathway id -> description
#   gsea/                                 (output note written here)
#
# Outputs are written into diff/<comparison>/:
#   gsea_go.csv, gsea_kegg.csv
#   GSEA_up_all_*.png/pdf, GSEA_down_all_*.png/pdf, GSEA_up_1_*.png/pdf
#   gsearank_*_top3.png/pdf, ridgeplot_*.png/pdf
#
# Figure rules:
#   - GSEA significance filter: pvalue < 0.05, p.adjust < 0.05, |NES| > 1
#   - Up/down curves: top 10 by NES in each direction
#   - No in-panel p-value table (it overlaps the running-score curve);
#     statistics stay in the CSV and in the single-pathway subtitle.
#   - Multi-pathway legends sit below the running-score panel, use short labels
#     (GO prefix replaced by (BP)/(CC)/(MF)), and wrap at 44 characters.
#   - gsearank panels show the top 3 pathways by |NES| among the significant sets.
#   - Ridge plots show the density of the edgeR ranking statistic for the
#     core-enrichment genes of the top 15 pathways (ggplot2 only, no ggridges).

suppressPackageStartupMessages({
  library(clusterProfiler)
  library(enrichplot)
  library(ggplot2)
  library(cowplot)
  library(DOSE)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop('usage: Rscript 13_gsea_clusterProfiler.R <project_root> <annotation_file> [comparison_name]')
}
root <- normalizePath(args[1], mustWork = TRUE)
anno_file <- normalizePath(args[2], mustWork = TRUE)
only_comp <- if (length(args) >= 3 && nzchar(args[3])) args[3] else NA_character_

go_desc_file <- file.path(root, 'GO_basic_Description.txt')
kegg_desc_file <- file.path(root, 'kegg_pathway_description.tsv')

# ---------------------------------------------------------------------------
# Annotation: eggNOG gene -> GO / KEGG term mappings and term descriptions
# ---------------------------------------------------------------------------
go_desc <- read.delim(go_desc_file[1], stringsAsFactors = FALSE, check.names = FALSE)
go_prefix <- c(BP = 'Biological Process:', CC = 'Cellular Component:', MF = 'Molecular Function:')
go_names <- setNames(paste(go_prefix[go_desc$Class], go_desc$Description), go_desc$GO_IDs)
kegg_desc <- read.delim(kegg_desc_file[1], stringsAsFactors = FALSE, check.names = FALSE)
kegg_names <- setNames(kegg_desc$Description, tolower(kegg_desc$KEGG_Pathway))

cols <- c('query', 'seed_ortholog', 'evalue', 'score', 'eggNOG_OGs', 'max_annot_lvl',
          'farthest_donor_lineage', 'COG_category', 'Preferred_name', 'GOs', 'EC',
          'KEGG_ko', 'KEGG_Pathway', 'KEGG_Module', 'KEGG_Reaction', 'KEGG_rclass',
          'BRITE', 'KEGG_TC', 'CAZy', 'BiGG_Reaction', 'PFAMs', 'annotation_confidence')
ann <- read.delim(anno_file, comment.char = '#', header = FALSE, col.names = cols,
                  stringsAsFactors = FALSE, quote = '', fill = TRUE, check.names = FALSE)
ann$gene_id <- sub('\\.t[0-9]+$', '', ann$query)

go_rows <- lapply(seq_len(nrow(ann)), function(i) {
  ids <- unique(unlist(regmatches(ann$GOs[i], gregexpr('GO:[0-9]{7}', ann$GOs[i]))))
  ids <- ids[ids != '']
  if (!length(ids)) return(NULL)
  data.frame(term = ids, gene = ann$gene_id[i], stringsAsFactors = FALSE)
})
go2gene <- unique(do.call(rbind, go_rows))
go2gene <- go2gene[!is.na(go2gene$gene) & go2gene$gene != '', , drop = FALSE]
go2name <- data.frame(term = unique(go2gene$term),
                      name = unname(go_names[unique(go2gene$term)]), stringsAsFactors = FALSE)
go2name$name[is.na(go2name$name)] <- go2name$term[is.na(go2name$name)]

k_rows <- lapply(seq_len(nrow(ann)), function(i) {
  ids <- unique(unlist(regmatches(ann$KEGG_Pathway[i], gregexpr('[0-9]{5}', ann$KEGG_Pathway[i]))))
  ids <- ids[ids != '']
  if (!length(ids)) return(NULL)
  data.frame(term = paste0('ko', ids), gene = ann$gene_id[i], stringsAsFactors = FALSE)
})
k2gene <- unique(do.call(rbind, k_rows))
k2gene <- k2gene[!is.na(k2gene$gene) & k2gene$gene != '', , drop = FALSE]
k2name <- data.frame(term = unique(k2gene$term),
                     name = unname(kegg_names[paste0('ko', sub('^ko', '', unique(k2gene$term)))]),
                     stringsAsFactors = FALSE)
k2name$name[is.na(k2name$name)] <- k2name$term[is.na(k2name$term)]

# ---------------------------------------------------------------------------
# Plot helpers
# ---------------------------------------------------------------------------
palette10 <- c('#D62728', '#1F77B4', '#2CA02C', '#FF7F0E', '#9467BD',
               '#8C564B', '#E377C2', '#7F7F7F', '#17BECF', '#BCBD22')
up_col <- '#D62728'
down_col <- '#1F77B4'
font_family <- 'Arial'

# Shorten GO descriptions: "Biological Process: DNA replication" -> "DNA replication (BP)".
short_lab <- function(x) {
  x <- as.character(x)
  cls <- sub(':.*$', '', x)
  base <- sub('^[^:]+:\\s*', '', x)
  abbr <- c('Biological Process' = 'BP', 'Cellular Component' = 'CC',
            'Molecular Function' = 'MF')[cls]
  ifelse(is.na(abbr), trimws(x), paste0(trimws(base), ' (', abbr, ')'))
}

wrap_lab <- function(x, width = 44) {
  vapply(x, function(s) paste(strwrap(s, width = width), collapse = '\n'), character(1))
}

save_plot <- function(plot_obj, prefix, width, height) {
  plot_obj <- plot_obj + theme(text = element_text(family = font_family))
  ggsave(paste0(prefix, '.pdf'), plot_obj, width = width, height = height,
         units = 'in', device = grDevices::cairo_pdf, bg = 'white')
  ggsave(paste0(prefix, '.png'), plot_obj, width = width, height = height,
         units = 'in', dpi = 300, bg = 'white')
}

# Multi/single pathway running-score figure (enrichplot::gseaplot2).
# Never draw a legend inside the running-score panel: some enrichplot/ggplot2
# versions retain legend.position.inside despite theme(legend.position='bottom').
# Extract a separate guide from a dummy ggplot and compose it below all GSEA panels.
plot_gsea_curves <- function(gsea, ids, descs, title, subtitle, prefix,
                             direction = c('up', 'down')) {
  direction <- match.arg(direction)
  n <- length(ids)
  colors <- if (n == 1) {
    if (direction == 'up') up_col else down_col
  } else {
    setNames(rep(palette10, length.out = n), descs)
  }
  p <- gseaplot2(gsea, geneSetID = ids, title = title, color = unname(colors),
                 base_size = 11, rel_heights = c(1.7, 0.45, 1),
                 subplots = 1:3, ES_geom = 'line', pvalue_table = FALSE)
  top <- p[[1]] +
    labs(subtitle = subtitle) +
    theme(
      plot.title = element_text(size = 12, face = 'bold', hjust = 0),
      plot.subtitle = element_text(size = 9.5, hjust = 0),
      text = element_text(family = font_family),
      plot.margin = margin(8, 16, 4, 8),
      legend.position = 'none'
    )

  panels <- list(top,
                 p[[2]] + theme(text = element_text(family = font_family)),
                 p[[3]] + theme(text = element_text(family = font_family)))
  rel_heights <- c(1.7, 0.45, 1)
  if (n > 1) {
    # A standalone guide has its own layout space. It cannot cover the ES line,
    # gene-hit ticks, or rank-metric panel, regardless of ggplot2 legend defaults.
    guide_data <- data.frame(
      x = rep(c(0, 1), n),
      y = rep(seq_len(n), each = 2),
      term = factor(rep(descs, each = 2), levels = descs)
    )
    guide_plot <- ggplot(guide_data, aes(x = x, y = y, colour = term, group = term)) +
      geom_line(linewidth = 0.8) +
      scale_colour_manual(values = colors,
                          labels = setNames(wrap_lab(short_lab(descs), 42), descs),
                          breaks = descs) +
      guides(colour = guide_legend(ncol = 2, byrow = TRUE, title = NULL,
                                   label.theme = element_text(size = 7.5),
                                   keyheight = unit(0.32, 'cm'),
                                   keywidth = unit(0.55, 'cm'))) +
      theme_void(base_size = 8, base_family = font_family) +
      theme(
        legend.position = 'bottom',
        text = element_text(family = font_family),
        legend.text = element_text(size = 7.5, lineheight = 0.95),
        legend.key = element_blank(),
        legend.margin = margin(2, 4, 2, 4),
        legend.box.margin = margin(0, 4, 0, 4),
        legend.box.spacing = unit(0, 'cm'),
        plot.margin = margin(0, 8, 3, 8)
      )
    legend <- cowplot::get_legend(guide_plot)
    if (!is.null(legend)) {
      panels[[4]] <- cowplot::ggdraw(legend)
      rel_heights <- c(rel_heights, max(0.34, 0.28 * ceiling(n / 2)))
    }
  }
  combined <- cowplot::plot_grid(plotlist = panels, ncol = 1, align = 'v',
                                 rel_heights = rel_heights)
  width <- if (n > 1) 11 else 9.5
  height <- if (n > 1) 10.5 + max(0.34, 0.28 * ceiling(n / 2)) else 8
  save_plot(combined, prefix, width, height)
}

# Running enrichment score from the edgeR ranking statistic (weighted, p = 1),
# identical in definition to the curve drawn by enrichplot::gseaplot2.
running_es <- function(geneList, genes) {
  hit <- names(geneList) %in% genes
  if (!any(hit) || all(hit)) return(NULL)
  w <- abs(geneList)
  nr <- sum(w[hit]); miss <- 1 / sum(!hit)
  es <- cumsum(ifelse(hit, w / nr, -miss))
  data.frame(rank = seq_along(es), es = es)
}

rank_panel <- function(geneList, genes, desc, nes, fdr) {
  d <- running_es(geneList, genes)
  if (is.null(d)) return(NULL)
  col <- if (nes > 0) up_col else down_col
  ggplot(d, aes(x = rank, y = es)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey55') +
    geom_line(colour = col, linewidth = 1) +
    labs(title = wrap_lab(short_lab(desc), 58),
         subtitle = sprintf('NES = %.2f | FDR = %.3g', nes, fdr),
         x = NULL, y = 'Enrichment score (ES)') +
    theme_classic(base_size = 10, base_family = font_family) +
    theme(
      plot.title = element_text(size = 10.5, face = 'bold', lineheight = 1.05),
      plot.subtitle = element_text(size = 9, colour = 'grey20'),
      text = element_text(family = font_family),
      plot.margin = margin(8, 16, 4, 8),
      panel.grid.major.y = element_line(colour = 'grey92')
    )
}

# Density ridge plot of the ranking statistic for core-enrichment genes.
# Implemented with ggplot2 only so the script does not depend on ggridges.
ridge_plot <- function(gsea, geneList, title, top_n = 15) {
  res <- as.data.frame(gsea)
  if (!nrow(res)) return(NULL)
  res <- res[!is.na(res$core_enrichment) & nzchar(res$core_enrichment), , drop = FALSE]
  res <- res[order(res$p.adjust, -abs(res$NES)), , drop = FALSE]
  res <- head(res, top_n)
  res <- res[order(res$NES), , drop = FALSE]   # highest NES ends up at the top

  core <- lapply(strsplit(res$core_enrichment, '/'), function(ids) {
    geneList[names(geneList) %in% ids]
  })
  keep <- vapply(core, function(v) length(v) >= 3 && stats::sd(v) > 0, logical(1))
  res <- res[keep, , drop = FALSE]
  core <- core[keep]
  if (!nrow(res)) return(NULL)

  xr <- range(unlist(core), na.rm = TRUE)
  if (!all(is.finite(xr)) || diff(xr) == 0) return(NULL)

  rows <- lapply(seq_len(nrow(res)), function(i) {
    d <- stats::density(core[[i]], from = xr[1], to = xr[2], n = 256)
    ymax <- max(d$y)
    data.frame(term = res$ID[i], label = short_lab(res$Description[i]),
               x = d$x, y = d$y / ymax * 0.88 + i,
               base = i, padj = res$p.adjust[i], nes = res$NES[i],
               stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)
  labs_y <- wrap_lab(df$label[match(seq_len(nrow(res)), df$base)], 38)
  df$ypos <- df$base

  ggplot(df, aes(x = x)) +
    geom_ribbon(aes(ymin = base, ymax = y, group = term, fill = padj),
                colour = 'grey30', linewidth = 0.25, alpha = 0.95) +
    geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.35,
               colour = 'grey45') +
    scale_y_continuous(breaks = seq_len(nrow(res)), labels = labs_y,
                       expand = expansion(mult = c(0.02, 0.04))) +
    scale_fill_gradientn(colours = c('#08519C', '#3182BD', '#6BAED6', '#BDD7E7'),
                         name = 'adjusted p', limits = range(res$p.adjust)) +
    labs(title = title, x = 'Rank statistic (edgeR stat)', y = NULL) +
    theme_classic(base_size = 10, base_family = font_family) +
    theme(
      plot.title = element_text(size = 12, face = 'bold', hjust = 0),
      axis.text.y = element_text(size = 8.5, lineheight = 1.0),
      axis.text.x = element_text(size = 9),
      axis.title.x = element_text(size = 10, margin = margin(6, 0, 0, 0)),
      text = element_text(family = font_family),
      legend.position = 'right',
      legend.title = element_text(size = 8.5),
      legend.text = element_text(size = 8),
      legend.key.height = unit(0.5, 'cm'),
      plot.margin = margin(10, 14, 8, 10)
    )
}

# ---------------------------------------------------------------------------
# One comparison x one ontology (GO or KEGG)
# ---------------------------------------------------------------------------
run_one <- function(comp_dir, term2gene, term2name, label) {
  all_file <- file.path(comp_dir, 'all_genes.csv')
  if (!file.exists(all_file)) return(NULL)
  d <- read.csv(all_file, stringsAsFactors = FALSE, check.names = FALSE)
  d$stat <- as.numeric(d$stat)
  missing_stat <- !is.finite(d$stat)
  if (any(missing_stat)) {
    p_for_z <- pmax(as.numeric(d$pvalue[missing_stat]), .Machine$double.xmin)
    z <- qnorm(p_for_z / 2, lower.tail = FALSE)
    d$stat[missing_stat] <- sign(as.numeric(d$log2FoldChange[missing_stat])) * z
  }
  d <- d[is.finite(d$stat) & !is.na(d$gene_id), c('gene_id', 'stat')]
  d <- d[!duplicated(d$gene_id), ]
  geneList <- d$stat; names(geneList) <- d$gene_id
  geneList <- sort(geneList, decreasing = TRUE)
  term2gene <- term2gene[term2gene$gene %in% names(geneList), ]
  if (!nrow(term2gene)) return(NULL)

  set.seed(20261221)
  gsea <- GSEA(geneList = geneList, TERM2GENE = term2gene, TERM2NAME = term2name,
               pvalueCutoff = 1, pAdjustMethod = 'BH', minGSSize = 10, maxGSSize = 500,
               verbose = FALSE, seed = TRUE)
  result <- as.data.frame(gsea)
  cat('RUN', comp_dir, label, 'rows', nrow(result), '\n')
  if (!nrow(result)) return(NULL)
  write.csv(result, file.path(comp_dir, paste0('gsea_', tolower(label), '.csv')),
            row.names = FALSE)

  cut <- result[result$pvalue < 0.05 & result$p.adjust < 0.05 & abs(result$NES) > 1, , drop = FALSE]
  cut_up <- cut[cut$NES > 0, , drop = FALSE]
  cut_down <- cut[cut$NES < 0, , drop = FALSE]
  up <- head(cut_up[order(-cut_up$NES), ], 10)
  down <- head(cut_down[order(cut_down$NES), ], 10)

  lab <- tolower(label)
  # Remove figures from an earlier run so a direction with no significant set
  # cannot leave a stale GSEA_up_* / GSEA_down_* figure behind.
  old_stems <- c(paste0('GSEA_up_all_', lab), paste0('GSEA_down_all_', lab),
                 paste0('GSEA_up_1_', lab), paste0('gsearank_', lab, '_top3'),
                 paste0('ridgeplot_', lab))
  unlink(file.path(comp_dir, as.vector(outer(old_stems, c('.png', '.pdf'), paste0))))
  if (nrow(up)) {
    plot_gsea_curves(
      gsea, up$ID, up$Description,
      title = sprintf('%s GSEA - up-regulated pathways', label),
      subtitle = sprintf('top %d significant %s (NES > 0, FDR < 0.05)', nrow(up),
                         if (nrow(up) == 1) 'set' else 'sets'),
      prefix = file.path(comp_dir, paste0('GSEA_up_all_', lab)), direction = 'up'
    )
    top1 <- up[1, ]
    plot_gsea_curves(
      gsea, top1$ID, top1$Description,
      title = wrap_lab(short_lab(top1$Description), 58),
      subtitle = sprintf('NES = %.2f | p = %.3g | FDR = %.3g',
                         top1$NES, top1$pvalue, top1$p.adjust),
      prefix = file.path(comp_dir, paste0('GSEA_up_1_', lab)), direction = 'up'
    )
  }
  if (nrow(down)) {
    plot_gsea_curves(
      gsea, down$ID, down$Description,
      title = sprintf('%s GSEA - down-regulated pathways', label),
      subtitle = sprintf('top %d significant %s (NES < 0, FDR < 0.05)', nrow(down),
                         if (nrow(down) == 1) 'set' else 'sets'),
      prefix = file.path(comp_dir, paste0('GSEA_down_all_', lab)), direction = 'down'
    )
  }

  # gsearank: top 3 significant pathways by |NES|
  if (nrow(cut)) {
    top3 <- head(cut[order(-abs(cut$NES)), ], 3)
    pp <- lapply(seq_len(nrow(top3)), function(i) {
      genes <- term2gene$gene[term2gene$term == top3$ID[i]]
      rank_panel(geneList, unique(genes), top3$Description[i], top3$NES[i], top3$p.adjust[i])
    })
    pp <- Filter(Negate(is.null), pp)
    if (length(pp)) {
      grid <- plot_grid(plotlist = pp, ncol = 1, align = 'v')
      head <- ggdraw() + draw_label(sprintf('%s GSEA rank plot - top %d by |NES|', label, length(pp)),
                                    fontface = 'bold', fontfamily = font_family, size = 13)
      combined <- plot_grid(head, grid, ncol = 1, rel_heights = c(0.05, 0.95))
      save_plot(combined, file.path(comp_dir, paste0('gsearank_', lab, '_top3')),
                9, 3.1 * length(pp) + 0.8)
    }
  }

  ridge <- tryCatch(
    ridge_plot(gsea, geneList, sprintf('%s GSEA ridge plot (core-enrichment genes)', label)),
    error = function(e) { message('ridgeplot failed: ', conditionMessage(e)); NULL }
  )
  if (!is.null(ridge)) {
    n_terms <- length(unique(ridge$data$term))
    save_plot(ridge, file.path(comp_dir, paste0('ridgeplot_', lab)),
              10.5, max(6, 0.42 * n_terms + 2))
  }
  invisible(result)
}

comp_dirs <- list.dirs(file.path(root, 'diff'), recursive = FALSE, full.names = TRUE)
for (comp in comp_dirs) {
  if (!grepl('_vs_', basename(comp))) next
  if (!is.na(only_comp) && basename(comp) != only_comp) next
  run_one(comp, go2gene, go2name, 'GO')
  run_one(comp, k2gene, k2name, 'KEGG')
}
note_dir <- file.path(root, 'gsea')
dir.create(note_dir, showWarnings = FALSE, recursive = TRUE)
writeLines(c(
  'clusterProfiler GSEA with custom eggNOG TERM2GENE/TERM2NAME',
  'displayed pathways: pvalue < 0.05, p.adjust < 0.05, |NES| > 1',
  'seed = 20261221, minGSSize = 10, maxGSSize = 500, ranking metric = edgeR stat',
  'figures: enrichplot::gseaplot2 (no in-panel table, legend below), custom running-ES rank plot, ggplot2 ridge plot'
), file.path(note_dir, 'README_R_clusterProfiler.txt'))
