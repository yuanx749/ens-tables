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

The files under `organisms/GCA/000/001/405/29/ensembl/2026_04/` are a
reduced fixture derived from the [new Ensembl platform's GRCh38 2026_04 files](https://ftp.ebi.ac.uk/pub/ensemblorganisms/GCA/000/001/405/29/ensembl/2026_04/),
downloaded on 2026-11-13. They keep the same eight genes plus one gene on a
patch (ENSG00000291343): their gene and transcript records from both GFF3
files, exon and CDS records of TP53, at most six cross-references per gene and
database (all rows of two GO terms per gene), the LRG_321 records, and the
homologies of these genes. `md5sum.txt` was regenerated for these files.

These upstream data and configuration excerpts are distinct from the
package's own source code. See [Ensembl's terms](https://jun2026.archive.ensembl.org/info/about/legal/disclaimer.html)
for data use and third-party restrictions.
