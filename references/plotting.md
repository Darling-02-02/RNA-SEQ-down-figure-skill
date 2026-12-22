# Plotting contract

Figures are advisory outputs of approved tables, not recomputation steps.

- **Step 16go**: GO terms are selected descriptively by `selected_gene_count`
  (top 6 per BP/CC/MF) and shown as count bars; no significance ranking is
  implied. When no terms exist, write an explicit empty note.
- **Step 16kegg**: KEGG bubbles use the supplied BH `padj` unchanged (no
  clipping), top 20 by `padj`/count, x = selected gene ratio. Bubble area uses
  the same scale for data and size legend.
- **Step 16volcano**: all approved genes are retained; the volcano uses
  log2FC versus `-log10(padj)`, dashed thresholds at `padj=0.10` and
  `|log2FC|=1`; zero/missing adjusted p values are handled explicitly. The
  legend is outside the plotting area. MA uses `logCPM` versus log2FC.
- **Step 16gsea**: reads only `07gsea/.../gsea_{go,kegg}.rds` from step 09.
  Never recalculate enrichment here. Preserve `enrichplot::gseaplot2` panels,
  show no p-value table over curves, place multi-pathway legends below the
  panel, wrap long labels, and write PNG at 300 dpi plus Cairo PDF. Remove stale
  direction/ontology figures when a rerun has no results.
- Use Arial when available, otherwise a named sans-serif available on the
  system. Check every output at final size for collisions, clipped labels and
  readable fonts; automated checks are not a substitute for visual review.

All plots read stage tables/RDS. Plotting must not change statistical results or
silently substitute a default dataset.
