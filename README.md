# Transcriptome downstream analysis skill

This skill provides a human-reviewed workflow for unreplicated bulk RNA-seq downstream analysis. It includes fixed-BCV edgeR differential analysis, an optional DESeq2 sensitivity branch, annotation-gated eggNOG GO/KEGG ORA, R/clusterProfiler GSEA, and reproducible PNG/PDF figures.

Every major stage requires a human review gate. Annotation must be completed and approved before ORA, GSEA, pathway plots, or biological interpretation. Live database lookups may use approved E-utilities or connected MCP tools when available, with provenance recorded.

The main instructions are in `SKILL.md`.
