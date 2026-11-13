# BioMart test data

The files under `ftp/release-116/mysql/ensembl_mart_116/` are a reduced
fixture derived from the [Ensembl release-116 BioMart table dumps](https://ftp.ensembl.org/pub/release-116/mysql/ensembl_mart_116/),
downloaded on 2026-11-13.

The fixture includes MT-ND1, MT-CO1, TP53, BRCA1, OR1D5, SNORD1C, EEF1DP6
and ENSG00000272235, together with their transcripts, HGNC and Entrez
cross-references, mouse homologs and canonical-transcript annotations.
The SQL schema and dataset configuration were reduced to the included
tables. `CHECKSUMS` was regenerated for these fixture files; it is not the
upstream checksum list.

These upstream data and configuration excerpts are distinct from the
package's own source code. See [Ensembl's terms](https://jun2026.archive.ensembl.org/info/about/legal/disclaimer.html)
for data use and third-party restrictions.
