# ens-tables

Ensembl gene annotation, cross-references and orthologs as pandas DataFrames, queried locally from Ensembl's bulk files.

Install from a source checkout:

```bash
pip install .
```

## Usage

```python
import ens_tables as et

mitochondrial = et.query(
    "hsapiens_gene_ensembl",
    ["ensembl_gene_id", "external_gene_name", "start_position", "end_position"],
    {"chromosome_name": "MT"},
    release=116,
)
mouse_orthologs = et.query(
    "hsapiens_gene_ensembl",
    ["ensembl_gene_id", "mmusculus_homolog_ensembl_gene", "mmusculus_homolog_orthology_type"],
)

et.datasets()  # datasets and assemblies of a release
et.attributes("hsapiens_gene_ensembl")  # attribute names, pages and availability
et.filters("hsapiens_gene_ensembl")
```

Attribute and filter names come from BioMart's dataset configuration. List filters take a list or a comma-separated string; boolean filters take `True`/`"only"` or `False`/`"excluded"`. As in BioMart, one query takes attributes from a single attribute page, and duplicate rows are dropped unless `unique=False`.

The composite `chromosomal_region` filter is not supported: `filters()` marks it as unavailable and queries using it raise an error. For an interval, use the `chromosome_name`, `start`, `end` and optional `strand` filters.

## How it works

For legacy releases with BioMart dumps, Ensembl publishes the tables and dataset configuration on its FTP site (`pub/release-N/mysql/ensembl_mart_N/`). ens-tables downloads the tables a query needs, verifies them against Ensembl's `CHECKSUMS`, stores them as parquet and queries them locally. Seven human release-116 comparisons match BioMart row for row, covering selected gene annotations, HGNC and Entrez cross-references, GO terms, mouse orthologs, and filters. Other releases and the full range of BioMart query semantics still need validation.

- Downloads are per table: for human, about 6 MB for gene attributes, 1 MB per ortholog species and 35 MB for transcript attributes, plus 37 MB once per release for BioMart's configuration and schema.
- The cache lives in `~/.cache/ens-tables` (`$XDG_CACHE_HOME` is respected); set `ENS_TABLES_CACHE` to move it. Cached queries work offline.
- `ENS_TABLES_FTP` points to a mirror of `https://ftp.ensembl.org/pub`.
- Each result's `attrs` records the source, release and dataset.
- Sequences and other attributes that the BioMart server computes on the fly are not in the dumps; `attributes()` marks them as unavailable.

## Why

- Ensembl BioMart is frozen at release 116 and is not moving to the new Ensembl platform. The REST API is frozen at 116 too.
- New data is published on the new platform through per-assembly FTP files (`genes.gtf.gz`, `xref.tsv.gz`, `homology.tsv.gz`) and GraphQL. Support for these files is planned below.
- This package focuses on local, repeatable table queries against a chosen Ensembl release.

## Planned

- New-platform annotations (`annotation="2026_04"`): genes, cross-references and homologies from the per-assembly FTP files. New-platform homologies are RBBH/BBH rather than Compara orthology types, so results will record the method.
- Drop-in replacements for pybiomart's `Server` / `Dataset.query` and scanpy's `biomart_annotations` and `mitochondrial_genes`.

## Development

```bash
uv run --group test pytest                # offline tests on a small fixture
uv run --group test pytest -m internet    # downloads from the Ensembl FTP site
uvx ruff check . && uvx ruff format --check .
```

## License

The source code is licensed under [BSD-3-Clause](LICENSE). Upstream test data
and configuration retain their own terms; see [test data provenance](tests/data/README.md).
