# Database access and provenance

Use a checked project annotation file whenever possible. Use E-utilities or a
connected MCP only when the human approves live lookup and the tool is
available; never silently mix live results with an older annotation file.

Record the following in `annotation_source.txt` before gate 07 is approved:

- database name and release/version
- endpoint or MCP tool name
- query and identifier type
- access date
- number of queried identifiers
- number mapped and unmapped
- output file checksum or saved response path
- reviewer comment if an annotation source was replaced

At gate 06 inspect mapping coverage, duplicate/missing identifiers, term
coverage and the provenance note. Do not start ORA, GSEA, pathway figures or
biological interpretation until annotation and this provenance record have been
reviewed and approved by a human. The bundled GO/KEGG description files are
labels only; they do not establish that the annotation is current for the
organism.
