# Output schema

## Differential tables

Required columns are `gene_id`, `baseMean`, `log2FoldChange`, `pvalue`, `padj`, `stat`, and `significance`. Additional columns such as `lfcSE`, `logCPM`, and signed `-log10` values are allowed.

`sig.csv` is a subset of `all_genes.csv` selected with `padj < 0.10` and `abs(log2FoldChange) >= 1`.

## ORA tables

Required columns are `term_id`, `term_name`, `background_gene_count`, `selected_gene_count`, `background_ratio`, `selected_ratio`, `pvalue`, `padj`, and `hit_genes`.

## GSEA tables

Required columns include `ID`, `Description`, `setSize`, `enrichmentScore`, `NES`, `pvalue`, `p.adjust`, and `core_enrichment`.
