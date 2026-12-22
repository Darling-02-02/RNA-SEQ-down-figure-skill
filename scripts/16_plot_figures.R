# Stage 16gsea: draw the reviewed GSEA figures from stage-09 RDS objects only.
if (Sys.getenv('RNA_REVIEW_STEP') != '16gsea' || !nzchar(Sys.getenv('RNA_REVIEW_RUN')) ||
    !file.exists('.review-run') ||
    !identical(readLines('.review-run', warn = FALSE), Sys.getenv('RNA_REVIEW_RUN'))) {
  stop('Run stage 16gsea through workflow.py from a valid review project.', call. = FALSE)
}

script_file <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))
if (length(script_file) != 1L || length(commandArgs(trailingOnly = TRUE))) {
  stop('Use workflow.py; stage 16gsea takes no arguments.', call. = FALSE)
}

# No clusterProfiler::GSEA, ranking, p-value calculation, or DEG input here.
# enrichplot reads the saved geneList, geneSets and result slots just to trace
# the reviewed enrichment curves and rank panels.
suppressPackageStartupMessages({
  library(enrichplot)
  library(ggplot2)
  library(cowplot)
})

# Keep Arial when installed; use a named sans-serif available on Linux otherwise.
font_families <- if (requireNamespace('systemfonts', quietly = TRUE)) {
  unique(systemfonts::system_fonts()$family)
} else {
  character()
}
font_choice <- c('Arial', 'Liberation Sans', 'Helvetica', 'DejaVu Sans')
matched_font <- match(tolower(font_choice), tolower(font_families), nomatch = 0L)
font_family <- if (any(matched_font > 0L)) font_choice[which(matched_font > 0L)[1]] else 'sans'
has_cairo <- isTRUE(capabilities('cairo'))
pdf_device <- if (has_cairo) grDevices::cairo_pdf else 'pdf'
if (has_cairo) {
  # cowplot measures and aligns plots on a null device. Use Cairo there too,
  # so Arial is resolved by fontconfig rather than the PostScript font list.
  cowplot::set_null_device(function(width, height) {
    grDevices::cairo_pdf(filename = tempfile(pattern = 'gsea-plot-null-', fileext = '.pdf'),
                          width = width, height = height, family = font_family)
    grDevices::dev.control('enable')
  })
}

palette10 <- c('#D62728', '#1F77B4', '#2CA02C', '#FF7F0E', '#9467BD',
               '#8C564B', '#E377C2', '#7F7F7F', '#17BECF', '#BCBD22')
up_col <- '#D62728'
down_col <- '#1F77B4'

# Keep all characters and hard-wrap unbroken tokens; truncate only for display.
wrap_lab <- function(x, width = 44, max_lines = Inf) {
  vapply(as.character(x), function(s) {
    if (length(s) == 0L || is.na(s)) return('NA')
    s <- gsub('[[:space:]]+', ' ', trimws(s))
    if (!nzchar(s)) return('')
    words <- strsplit(s, ' ', fixed = TRUE)[[1]]
    pieces <- unlist(lapply(words, function(word) {
      len <- nchar(word, type = 'chars')
      if (len <= width) return(word)
      starts <- seq.int(1L, len, by = width)
      substring(word, starts, pmin(starts + width - 1L, len))
    }), use.names = FALSE)
    lines <- character()
    current <- ''
    for (piece in pieces) {
      candidate <- if (nzchar(current)) paste(current, piece) else piece
      if (nzchar(current) && nchar(candidate, type = 'chars') > width) {
        lines <- c(lines, current)
        current <- piece
      } else {
        current <- candidate
      }
    }
    if (nzchar(current)) lines <- c(lines, current)
    if (length(lines) > max_lines) {
      lines <- lines[seq_len(max_lines)]
      lines[max_lines] <- paste0(substr(lines[max_lines], 1L, max(1L, width - 3L)), '...')
    }
    paste(lines, collapse = '\n')
  }, character(1), USE.NAMES = FALSE)
}

# Shorten GO descriptions: "Biological Process: DNA replication" -> "DNA replication (BP)".
short_lab <- function(x) {
  x <- as.character(x)
  x[is.na(x)] <- ''
  cls <- sub(':.*$', '', x)
  base <- sub('^[^:]+:\\s*', '', x)
  abbr <- c('Biological Process' = 'BP', 'Cellular Component' = 'CC',
            'Molecular Function' = 'MF')[cls]
  ifelse(is.na(abbr), trimws(x), paste0(trimws(base), ' (', abbr, ')'))
}

save_plot <- function(plot_obj, prefix, width, height) {
  plot_obj <- plot_obj + theme(text = element_text(family = font_family))
  ggsave(paste0(prefix, '.pdf'), plot_obj, width = width, height = height,
         units = 'in', device = pdf_device, bg = 'white')
  if (has_cairo) {
    ggsave(paste0(prefix, '.png'), plot_obj, width = width, height = height,
           units = 'in', dpi = 300, device = grDevices::png, type = 'cairo', bg = 'white')
  } else {
    ggsave(paste0(prefix, '.png'), plot_obj, width = width, height = height,
           units = 'in', dpi = 300, device = grDevices::png, bg = 'white')
  }
}

# Validate the saved object before deriving plot data; never rerun GSEA.
load_gsea <- function(path) {
  if (!file.exists(path)) stop('Missing GSEA RDS input: ', path, call. = FALSE)
  gsea <- readRDS(path)
  if (is.null(gsea)) return(NULL)
  if (!inherits(gsea, 'gseaResult')) stop('Not a gseaResult RDS: ', path, call. = FALSE)
  result <- gsea@result
  needed <- c('ID', 'Description', 'setSize', 'enrichmentScore', 'NES',
              'pvalue', 'p.adjust', 'rank', 'core_enrichment')
  if (!is.data.frame(result) || !all(needed %in% names(result))) {
    stop('Saved GSEA object has an unexpected result table: ', path, call. = FALSE)
  }
  if (!nrow(result)) return(NULL)
  gene_list <- gsea@geneList
  if (!is.numeric(gene_list) || is.null(names(gene_list)) || length(gene_list) < 2L ||
      any(!nzchar(names(gene_list))) || anyDuplicated(names(gene_list)) ||
      any(!is.finite(gene_list))) {
    stop('Saved GSEA object has an invalid ranking: ', path, call. = FALSE)
  }
  if (anyNA(result$ID) || any(!nzchar(result$ID)) || anyDuplicated(result$ID) ||
      !all(result$ID %in% names(gsea@geneSets))) {
    stop('Saved GSEA object has missing or duplicate gene sets: ', path, call. = FALSE)
  }
  if (!is.list(gsea@geneSets) || !length(gsea@geneSets)) {
    stop('Saved GSEA object has no gene sets: ', path, call. = FALSE)
  }
  gsea
}

# Multi/single pathway running-score figure (enrichplot::gseaplot2).
# Colors are keyed by gene-set ID, not position or potentially repeated names.
# The legend is a separate guide below all panels, never inside the ES panel.
plot_gsea_curves <- function(gsea, ids, descs, title, subtitle, prefix,
                             direction = c('up', 'down')) {
  direction <- match.arg(direction)
  n <- length(ids)
  keys <- paste0('__gsea_set_', seq_len(n))
  colors <- if (n == 1L) {
    setNames(if (direction == 'up') up_col else down_col, keys)
  } else {
    setNames(rep(palette10, length.out = n), keys)
  }

  # enrichplot groups/colors curves by Description and expects unique values.
  # Give the plotting copy unique internal keys, then restore the reviewed
  # labels in this plot's guides. The input RDS is untouched.
  view <- gsea
  view_result <- view@result
  view_result$Description[match(ids, view_result$ID)] <- keys
  view@result <- view_result

  p <- gseaplot2(view, geneSetID = ids, title = title, color = colors,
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
  legend_height <- 0
  if (n > 1L) {
    wrapped <- wrap_lab(short_lab(descs), 42, max_lines = 3)
    guide_data <- data.frame(
      x = rep(c(0, 1), n),
      y = rep(seq_len(n), each = 2),
      term = factor(rep(keys, each = 2), levels = keys)
    )
    guide_plot <- ggplot(guide_data, aes(x = x, y = y, colour = term, group = term)) +
      geom_line(linewidth = 0.8) +
      scale_colour_manual(values = colors, labels = setNames(wrapped, keys), breaks = keys) +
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
      line_counts <- lengths(strsplit(wrapped, '\n', fixed = TRUE))
      # byrow = TRUE puts two entries per row; size each row by its tallest label.
      row_lines <- vapply(split(line_counts, ceiling(seq_len(n) / 2)), max, numeric(1))
      legend_height <- max(0.34, 0.28 * sum(row_lines) + 0.08)
      rel_heights <- c(rel_heights, legend_height)
    }
  }
  combined <- cowplot::plot_grid(plotlist = panels, ncol = 1, align = 'v',
                                 rel_heights = rel_heights)
  width <- if (n > 1L) 11 else 9.5
  height <- if (n > 1L) 10.5 + legend_height else 8
  save_plot(combined, prefix, width, height)
}

# Rank panel traced from the saved GSEA object through gseaplot2's public
# interface. No enrichment test or p-value is recalculated.
rank_panel <- function(gsea, id, desc, nes, fdr) {
  d <- tryCatch(enrichplot::gseaplot2(gsea, geneSetID = id, subplots = 1,
                                      ES_geom = 'line', pvalue_table = FALSE)$data,
                error = function(e) {
                  message('Rank panel skipped for ', id, ': ', conditionMessage(e))
                  NULL
                })
  if (is.null(d) || !all(c('x', 'runningScore') %in% names(d))) return(NULL)
  d <- d[is.finite(d$x) & is.finite(d$runningScore), , drop = FALSE]
  if (nrow(d) < 2L) return(NULL)
  col <- if (nes > 0) up_col else down_col
  ggplot(d, aes(x = .data$x, y = .data$runningScore)) +
    geom_hline(yintercept = 0, linewidth = 0.4, colour = 'grey55') +
    geom_line(colour = col, linewidth = 1) +
    labs(title = wrap_lab(short_lab(desc), 58, max_lines = 4),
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

# Density ridges of the saved ranking statistic for core-enrichment genes.
# Implemented with ggplot2 only; there is no dependency on ggridges.
ridge_plot <- function(gsea, title, top_n = 15) {
  gene_list <- gsea@geneList
  res <- gsea@result
  if (!nrow(res)) return(NULL)
  valid_rows <- is.finite(res$p.adjust) & is.finite(res$NES) &
    !is.na(res$core_enrichment) & nzchar(res$core_enrichment)
  if (any(!valid_rows)) message('Ridge plot: excluding ', sum(!valid_rows),
                                ' row(s) without finite NES/p.adjust or core genes.')
  res <- res[valid_rows, , drop = FALSE]
  res <- res[order(res$p.adjust, -abs(res$NES), res$ID, method = 'radix'), , drop = FALSE]
  res <- head(res, top_n)
  res <- res[order(res$NES, res$ID, method = 'radix'), , drop = FALSE]
  if (!nrow(res)) return(NULL)

  rows <- vector('list', nrow(res))
  for (i in seq_len(nrow(res))) {
    ids <- strsplit(res$core_enrichment[i], '/', fixed = TRUE)[[1]]
    values <- unname(gene_list[names(gene_list) %in% ids])
    if (length(values) < 3L || !is.finite(stats::sd(values)) || stats::sd(values) <= 0) next
    xr <- range(values)
    if (!all(is.finite(xr)) || diff(xr) == 0) next
    d <- tryCatch(stats::density(values), error = function(e) NULL)
    if (is.null(d) || !length(d$x) || max(d$y) <= 0) next
    rows[[i]] <- data.frame(term = unname(res$ID[i]),
                            label = unname(short_lab(res$Description[i])),
                            x = d$x, density = d$y / max(d$y),
                            padj = unname(res$p.adjust[i]), stringsAsFactors = FALSE)
  }
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  for (i in seq_along(rows)) {
    rows[[i]]$base <- i
    rows[[i]]$y <- rows[[i]]$density * 0.88 + i
  }
  df <- do.call(rbind, rows)
  n_terms <- length(rows)
  labs_y <- wrap_lab(vapply(rows, function(r) r$label[1], character(1)), 38, max_lines = 2)
  padj_range <- range(df$padj)
  if (diff(padj_range) == 0) {
    padj_scale <- scale_fill_gradientn(
      colours = c('#08519C', '#3182BD', '#6BAED6', '#BDD7E7'),
      name = 'adjusted p', limits = padj_range + c(-1e-12, 1e-12), breaks = padj_range[1]
    )
  } else {
    padj_scale <- scale_fill_gradientn(
      colours = c('#08519C', '#3182BD', '#6BAED6', '#BDD7E7'),
      name = 'adjusted p', limits = padj_range
    )
  }

  ggplot(df, aes(x = x)) +
    geom_ribbon(aes(ymin = base, ymax = y, group = term, fill = padj),
                colour = 'grey30', linewidth = 0.25, alpha = 0.95) +
    geom_vline(xintercept = 0, linetype = 'dashed', linewidth = 0.35,
               colour = 'grey45') +
    padj_scale +
    scale_y_continuous(breaks = seq_len(n_terms), labels = labs_y,
                       expand = expansion(mult = c(0.02, 0.04))) +
    labs(title = wrap_lab(title, 58, max_lines = 3), x = 'Rank statistic (edgeR stat)', y = NULL) +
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

# Remove only this ontology's known PNG/PDF stems inside its 07gsea directory.
remove_old_figures <- function(comp_dir, lab) {
  stems <- c(paste0('GSEA_up_all_', lab), paste0('GSEA_down_all_', lab),
             paste0('GSEA_up_1_', lab), paste0('gsearank_', lab, '_top3'),
             paste0('ridgeplot_', lab))
  unlink(file.path(comp_dir, as.vector(outer(stems, c('.png', '.pdf'), paste0))))
}

draw_one <- function(comp_dir, lab) {
  gsea <- load_gsea(file.path(comp_dir, paste0('gsea_', lab, '.rds')))
  remove_old_figures(comp_dir, lab)
  if (is.null(gsea)) {
    message(comp_dir, ' ', lab, ': no GSEA results; all stale figures removed.')
    return(invisible(NULL))
  }
  result <- gsea@result
  keep <- is.finite(result$pvalue) & is.finite(result$p.adjust) &
    is.finite(result$NES)
  cut <- result[keep & result$pvalue < 0.05 & result$p.adjust < 0.05 &
                  abs(result$NES) > 1, , drop = FALSE]
  cut_up <- cut[cut$NES > 0, , drop = FALSE]
  cut_down <- cut[cut$NES < 0, , drop = FALSE]
  up <- head(cut_up[order(-cut_up$NES, cut_up$ID, method = 'radix'), , drop = FALSE], 10)
  down <- head(cut_down[order(cut_down$NES, cut_down$ID, method = 'radix'), , drop = FALSE], 10)

  if (nrow(up)) {
    plot_gsea_curves(
      gsea, up$ID, up$Description,
      title = sprintf('%s GSEA - up-regulated pathways', toupper(lab)),
      subtitle = sprintf('top %d significant %s (NES > 0, FDR < 0.05)', nrow(up),
                         if (nrow(up) == 1) 'set' else 'sets'),
      prefix = file.path(comp_dir, paste0('GSEA_up_all_', lab)), direction = 'up'
    )
    top1 <- up[1, ]
    plot_gsea_curves(
      gsea, top1$ID, top1$Description,
      title = wrap_lab(short_lab(top1$Description), 58, max_lines = 4),
      subtitle = sprintf('NES = %.2f | p = %.3g | FDR = %.3g',
                         top1$NES, top1$pvalue, top1$p.adjust),
      prefix = file.path(comp_dir, paste0('GSEA_up_1_', lab)), direction = 'up'
    )
  } else {
    message(comp_dir, ' ', lab, ': no significant up-regulated sets; no up figure written.')
  }
  if (nrow(down)) {
    plot_gsea_curves(
      gsea, down$ID, down$Description,
      title = sprintf('%s GSEA - down-regulated pathways', toupper(lab)),
      subtitle = sprintf('top %d significant %s (NES < 0, FDR < 0.05)', nrow(down),
                         if (nrow(down) == 1) 'set' else 'sets'),
      prefix = file.path(comp_dir, paste0('GSEA_down_all_', lab)), direction = 'down'
    )
  } else {
    message(comp_dir, ' ', lab, ': no significant down-regulated sets; no down figure written.')
  }

  # gsearank: top 3 significant pathways by |NES|, deterministic for ties.
  if (nrow(cut)) {
    top3 <- head(cut[order(-abs(cut$NES), cut$ID, method = 'radix'), , drop = FALSE], 3)
    pp <- lapply(seq_len(nrow(top3)), function(i) {
      rank_panel(gsea, top3$ID[i], top3$Description[i], top3$NES[i], top3$p.adjust[i])
    })
    pp <- Filter(Negate(is.null), pp)
    if (length(pp)) {
      grid <- plot_grid(plotlist = pp, ncol = 1, align = 'v')
      heading <- ggdraw() + draw_label(sprintf('%s GSEA rank plot - top %d by |NES|',
                                               toupper(lab), length(pp)),
                                       fontface = 'bold', fontfamily = font_family, size = 13)
      combined <- plot_grid(heading, grid, ncol = 1, rel_heights = c(0.05, 0.95))
      save_plot(combined, file.path(comp_dir, paste0('gsearank_', lab, '_top3')),
                9, 3.1 * length(pp) + 0.8)
    } else {
      message(comp_dir, ' ', lab, ': no drawable rank panels; no rank figure written.')
    }
  } else {
    message(comp_dir, ' ', lab, ': no significant sets; no rank figure written.')
  }

  ridge <- tryCatch(
    ridge_plot(gsea, sprintf('%s GSEA ridge plot (core-enrichment genes)', toupper(lab))),
    error = function(e) { message('ridgeplot failed: ', conditionMessage(e)); NULL }
  )
  if (!is.null(ridge)) {
    n_terms <- length(unique(ridge$data$term))
    save_plot(ridge, file.path(comp_dir, paste0('ridgeplot_', lab)),
              10.5, max(6, 0.42 * n_terms + 2))
  } else {
    message(comp_dir, ' ', lab, ': no eligible core-enrichment sets; no ridge figure written.')
  }
  invisible(result)
}

comp_dirs <- list.dirs('07gsea', recursive = FALSE, full.names = TRUE)
if (!length(comp_dirs)) stop('No 07gsea/<comparison> stage-09 results found.', call. = FALSE)
for (comp in comp_dirs) {
  for (lab in c('go', 'kegg')) draw_one(comp, lab)
}
