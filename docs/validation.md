# Validation

The comparisons below use full Ensembl data. The offline tests use a small fixture.

## BioMart

Fifteen release-116 queries, fourteen on human and one on mouse, return the same rows as BioMart, ignoring row order. They cover gene annotations, HGNC and Entrez cross-references, GO terms, mouse orthologs, canonical transcripts, region and boolean filters, and the BioMart queries in the [examples](examples.md).

For releases 75, 80 and 105, four comparisons each also match: human and mouse mitochondrial genes, chromosome-21 HGNC and Entrez mappings, and chromosome-22 mouse orthologs. For release 110, only the ortholog comparison could be run; the archive returned HTTP 500 for the other three. Other releases and other BioMart query features are not validated.

## pybiomart and Scanpy

Nine release-116 comparisons with pybiomart 0.2.0 and Scanpy 1.13.0, on human and mouse datasets, match on columns, dtypes and values after sorting rows.

## New Ensembl platform

For human and mouse 2026_04 with `include_alt=True`, the tested shared gene and transcript field values match release 116, treating empty and missing gene descriptions alike. Human HGNC mappings and human and mouse Entrez mappings match after projection to unique gene and external ID pairs, excluding missing BioMart mappings. Table layouts and dtypes differ; see the [migration guide](migration.md#2-move-to-the-new-ensembl-platform).

Homologies are the published `homolog_rbbh` and `homolog_bbh` pairs from each species' own file, so they differ from BioMart's Compara orthologs. For human 2026_07_13, the converted table matches the source file in all output fields.

## Data

Ensembl publishes the tables behind BioMart and BioMart's dataset configuration for each release at `pub/release-N/mysql/ensembl_mart_N/` on its FTP site, and the new platform's files at `https://ftp.ebi.ac.uk/pub/ensemblorganisms/`. ens-tables checks each download against Ensembl's `CHECKSUMS` or `md5sum.txt`. Query results record their source, release and dataset in `attrs`, and new-platform tables also record the file and its checksum.
