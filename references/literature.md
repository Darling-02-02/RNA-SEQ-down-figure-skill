# Method references and scope

The identifiers below were checked against Crossref/Europe PMC records while
building this workflow (2026-12-21). They support the method choices and the
limitations stated in the skill; they are not validation of any particular
biological dataset.

1. Robinson MD, McCarthy DJ, Smyth GK. **edgeR: a Bioconductor package for
   differential expression analysis of digital gene expression data.**
   *Bioinformatics* 2010;26(1):139-140. DOI: 10.1093/bioinformatics/btp616.
   EdgeR models overdispersed counts with empirical-Bayes dispersion moderation.
   It assumes replicated data; fixed-BCV exact tests in this workflow are a
   declared-prior exploratory analysis, not estimated biological dispersion.

2. Subramanian A, Tamayo P, Mootha VK, et al. **Gene set enrichment analysis:
   a knowledge-based approach for interpreting genome-wide expression profiles.**
   *PNAS* 2005;102(43):15545-15550. DOI: 10.1073/pnas.0506580102.
   GSEA ranks the complete expression list and evaluates coherent movement of
   predefined gene sets rather than relying on an arbitrary DEG cutoff.

3. Wu T, Hu E, Xu S, et al. **clusterProfiler 4.0: A universal enrichment tool
   for interpreting omics data.** *The Innovation* 2021;2(3):100141.
   DOI: 10.1016/j.xinn.2021.100141. Provides the R GSEA/ORA and plotting
   interfaces used with user-supplied eggNOG term-to-gene maps.

4. Wijesooriya K, Jadaan SA, Perera KL, et al. **Urgent need for consistent
   standards in functional enrichment analysis.** *PLOS Computational Biology*
   2022;18(4):e1009935. DOI: 10.1371/journal.pcbi.1009935. Documents common
   failures in enrichment reporting, including inappropriate backgrounds,
   missing multiple-testing correction and incomplete method detail. This is why
   the workflow records the annotated background, BH family and review steps.

5. Schurch NJ, Schofield P, Gierliński M, et al. **How many biological replicates
   are needed in an RNA-seq experiment and which differential expression tool
   should you use?** *RNA* 2016;22(6):839-851. DOI: 10.1261/rna.053959.115.
   Shows that replication strongly affects DEG recovery and supports explicit
   reporting of the unreplicated limitation.

## Reporting boundary

- A single library per group cannot estimate biological variability. Treat
  edgeR fixed-BCV p-values, candidate DEGs and enriched terms as exploratory.
- GSEA NES/FDR and core enrichment describe association with a ranking; they do
  not establish causation, pathway activity or clinical utility.
- For a non-model organism, custom eggNOG GO/KEGG sets are preferred to an
  unmapped human/mouse MSigDB collection. Any cross-species mapping must be
  documented as an approximation.
- No cited paper validates the correctness of a particular dataset; inspect
  input quality, mapping coverage and sensitivity analyses separately.
