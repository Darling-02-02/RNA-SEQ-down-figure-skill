# Transcriptome downstream analysis skill

This skill provides a human-reviewed workflow for unreplicated bulk RNA-seq downstream analysis. It includes fixed-BCV edgeR differential analysis, an optional DESeq2 sensitivity branch, annotation-gated eggNOG GO/KEGG ORA, R/clusterProfiler GSEA, and reproducible PNG/PDF figures.

Every major stage requires a human review gate. Annotation must be completed and approved before ORA, GSEA, pathway plots, or biological interpretation. Live database lookups may use approved E-utilities or connected MCP tools when available, with provenance recorded.

The main instructions are in `SKILL.md`.

## Script order

`01` input review, `02` sample grouping review, `03` edgeR, `04` optional DESeq2, `05` table export, `06` annotation review, `07` eggNOG ORA, `08` legacy comparison, `09` R GSEA wrapper, `10-15` validation and delivery checks, and `16` unified plotting.

## Direct calls

Each numbered script can be called independently after its human review gate. The exact command examples are in `SKILL.md`.

Every stage must be preceded by `00_require_review.py`; no script is run before its human approval gate is marked `approved`.
