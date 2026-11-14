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

Attribute and filter names come from BioMart's dataset configuration. Boolean filters take `True`/`"only"` or `False`/`"excluded"`; other filters take a value, a list or a comma-separated string, and an empty value raises an error. As in BioMart, one query takes attributes from a single attribute page, and duplicate rows are dropped unless `unique=False`.

The composite `chromosomal_region` filter is not supported: `filters()` marks it as unavailable and queries using it raise an error. For an interval, use the `chromosome_name`, `start`, `end` and optional `strand` filters.

## Replacing pybiomart and scanpy.queries

For the supported Ensembl gene queries, change the imports as shown below.

```python
from ens_tables.pybiomart import Dataset  # instead of: from pybiomart import Dataset

dataset = Dataset(name="hsapiens_gene_ensembl", host="http://www.ensembl.org")
dataset.query(attributes=["ensembl_gene_id", "external_gene_name"], filters={"chromosome_name": ["MT"]})

from ens_tables import scanpy as queries  # instead of: scanpy.queries

queries.mitochondrial_genes("hsapiens")
queries.biomart_annotations("hsapiens", ["ensembl_gene_id", "start_position", "end_position", "chromosome_name"])
```

The tested queries have the same columns and dtypes as pybiomart's and Scanpy's: nine release-116 comparisons with pybiomart 0.2.0 and Scanpy 1.13.0, on human and mouse datasets, match after sorting rows. The host only selects the release (`www.ensembl.org` means 116), and a few behaviours differ, such as empty filters raising an error. See the [migration guide](docs/migration.md) for the host table, the differences, raw martservice XML, and moving to the new platform.

## New Ensembl platform

Annotation updates after release 116 appear only on the new Ensembl platform, which publishes files per assembly at `https://ftp.ebi.ac.uk/pub/ensemblorganisms/`. Four functions read them:

```python
human = {"assembly": "GCA_000001405.29", "annotation": "2026_04"}

genes = et.genes(**human)  # one row per gene, alternative haplotypes and patches included
primary = et.genes(**human, include_alt=False)  # primary assembly only
transcripts = et.transcripts(**human)
entrez = et.xrefs(**human, db="NCBI gene (formerly Entrezgene)")
mouse = et.homologies(**human, homology="2026_07_13", ref_species="mus_musculus")

et.annotations("GCA_000001405.29")  # published providers, annotation dates and homology dates
```

| Genome | `assembly` | `annotation` | `homology` |
|---|---|---|---|
| Human GRCh38.p14 | `GCA_000001405.29` | `2026_04` | `2026_07_13` |
| Mouse GRCm39 | `GCA_000001635.9` | `2026_04` | `2026_07_13` |

- Every call names the assembly accession, the annotation date and, for homologies, the homology date; `provider` defaults to `"ensembl"`. Nothing defaults to the latest release, so a script returns the same tables later and offline. `annotations()` lists what is published.
- Files are checked against the directory's `md5sum.txt` and cached as parquet. `genes()` and `transcripts()` share one GFF3 download (95 MB for human); `xrefs()` adds `xref.tsv.gz` (74 MB) and `homologies()` the homology file (7 MB). `xrefs(db=...)` reads only the requested databases. Timings and memory are under [Performance](#performance).
- `include_alt=True`, the default, gives the gene set of BioMart and `query()`. For human and mouse 2026_04, shared gene and transcript fields match release 116 (treating empty and missing gene descriptions alike), and the HGNC and Entrez mappings are identical. Some annotations, such as mouse 2026_04, publish no `genes-including_alt` file and have a single gene set; `attrs["source"]` names the file used.
- Column names follow BioMart's attribute names where the meaning is the same, such as `ensembl_gene_id`, `external_gene_name` and `start_position`. Versions are in `gene_version` and `transcript_version`; `ensembl_gene_id_version` and `ensembl_transcript_id_version` give versioned IDs.
- `xrefs()` returns one row per object and external record, and `level` says whether the record is attached to the gene, a transcript or a protein. Rows are limited to the genes of `genes()` with the same `include_alt`; rows outside them, such as LRG records, are counted in `attrs["excluded_rows"]` after applying `db`. `db` takes full `db_name` values such as `"HGNC Symbol"` or `"GO"`.
- `homologies()` reads the homology file of the assembly's own species. Each row links one of its genes (`ensembl_gene_id`) to a gene of `ref_species`. The relation is directional: mouse homologs of human genes and human homologs of mouse genes are different sets. `homology_type` is `homolog_rbbh` or `homolog_bbh` as published, not Compara's one-to-one or one-to-many types, and `query_perc_id` and `query_perc_cov` refer to the gene of the assembly.
- `db` and `ref_species` accept a name or a list of names. Omit them or pass `None` for no restriction; empty lists and blank names raise an error.
- Empty fields in the source files, such as genes without a name, are missing values in all four tables.

Common tasks:

```python
# Names and coordinates for adata.var indexed by Ensembl gene ID; the rows stay as they are
columns = ["external_gene_name", "chromosome_name", "start_position", "end_position"]
adata.var = adata.var.join(genes.set_index("ensembl_gene_id")[columns])

# tx2gene for quantification with versioned transcript IDs
tx2gene = transcripts[["ensembl_transcript_id_version", "ensembl_gene_id_version"]]

# Gene-GO pairs, one row per pair
go = et.xrefs(**human, db="GO")
gene_go = go[["ensembl_gene_id", "xref_id"]].drop_duplicates()

# Keep evidence codes separately; one gene-GO pair can have several codes
go["evidence"] = go["xref_source"].str.rsplit(":", n=1).str[-1]
gene_go_evidence = go[["ensembl_gene_id", "xref_id", "evidence"]].drop_duplicates()

# One Entrez list per gene, so that a join keeps one row per gene
entrez_ids = entrez.drop_duplicates(["ensembl_gene_id", "xref_id"]).groupby("ensembl_gene_id")["xref_id"].agg(";".join)
```

## Performance

Human data under WSL2 with 4 logical CPUs and 7.7 GiB RAM (Python 3.13, pandas 3.1, pyarrow 26). Each result is one function-call measurement in a fresh process, with imports excluded from timing. "First call" starts from an empty ens-tables cache and reads a local mirror; it includes checksums, local file copying and conversion, but excludes network transfer. The OS filesystem cache was not cleared. Estimate additional network time from the download size and available bandwidth; peak memory is whole-process RSS, including imports.

| Call | Download (MiB) | First call | Peak memory (GiB) | Cached call | Peak memory (GiB) |
|---|---:|---:|---:|---:|---:|
| `query()`, gene attributes | 44 | 10 s | 0.5 | 0.2 s | 0.2 |
| `query()`, HGNC and Entrez | 46 | 10 s | 0.5 | 0.3 s | 0.3 |
| `query()`, mouse orthologs | 46 | 9 s | 0.5 | 0.2 s | 0.3 |
| `query()`, canonical transcripts | 74 | 24 s | 0.8 | 0.4 s | 0.3 |
| `scanpy.biomart_annotations()` | 44 | 10 s | 0.5 | 0.9 s | 0.3 |
| `genes()` | 91 | 10 s | 1.4 | 0.03 s | 0.2 |
| `transcripts()` | 91 | 9 s | 1.4 | 0.1 s | 0.4 |
| `xrefs(db="HGNC Symbol")` | 162 | 26 s | 1.5 | 0.7 s | 0.2 |
| `xrefs(db="GO")`, 1.6 million rows | 162 | 29 s | 1.5 | 2.1 s | 0.8 |
| `homologies(..., ref_species="mus_musculus")` | 7 | 0.6 s | 0.4 | 0.1 s | 0.3 |

- The first legacy query of a release downloads 37 MB of BioMart configuration and schema; each table then adds its own size, about 6 MB for gene attributes and 35 MB for transcripts.
- `xrefs()` also converts the GFF3 of the same gene scope, so its first call includes that of `genes()`.
- The cache holds parquet tables: for human, about 26 MiB for genes and transcripts and 126 MiB for cross-references.

## How it works

For legacy releases with BioMart dumps, Ensembl publishes the tables and dataset configuration on its FTP site (`pub/release-N/mysql/ensembl_mart_N/`). ens-tables downloads the tables a query needs, verifies them against Ensembl's `CHECKSUMS`, stores them as parquet and queries them locally. Seven human release-116 comparisons match BioMart row for row, covering selected gene annotations, HGNC and Entrez cross-references, GO terms, mouse orthologs, and filters. Thirteen older-release comparisons also match: four each for releases 75, 80 and 105 cover human and mouse mitochondrial genes, chromosome-21 HGNC/Entrez mappings and chromosome-22 mouse orthologs. For release 110, only the chromosome-22 ortholog comparison is verified; the other three archive queries returned HTTP 500. Other releases and the full range of BioMart query semantics are not validated.

- Release 89 is not supported: its dumps are compressed a second time with bzip2.
- GRCh37: release 75 is the last Ensembl release on GRCh37 (`release=75`). The GRCh37 BioMart at `grch37.ensembl.org` publishes no table dumps, so its later cross-reference updates are not available.

- The cache lives in `~/.cache/ens-tables` (`$XDG_CACHE_HOME` is respected); set `ENS_TABLES_CACHE` to move it. Cached queries work offline.
- `ENS_TABLES_FTP` points to a mirror of `https://ftp.ensembl.org/pub`, and `ENS_TABLES_ORGANISMS` to a mirror of the new platform's `https://ftp.ebi.ac.uk/pub/ensemblorganisms`.
- Downloads, conversions and cache hits are logged at INFO level; `logging.basicConfig(level=logging.INFO)` shows them.
- Legacy query results record the source, release and dataset in `attrs`. New-platform tables record the source URL, MD5, assembly, provider and annotation date, plus the gene scope or homology date.
- Sequences and other attributes that the BioMart server computes on the fly are not in the dumps; `attributes()` marks them as unavailable.

## Why

- Ensembl BioMart is frozen at release 116 and is not moving to the new Ensembl platform. The REST API is frozen at 116 too.
- New data is published on the new platform through per-assembly FTP files (`genes.gff3.gz`, `xref.tsv.gz`, `homology.tsv.gz`) and GraphQL. ens-tables reads these files too.
- This package focuses on local, repeatable table queries against a chosen Ensembl release or annotation.

## Development

```bash
uv run --group test pytest                # offline tests on a small fixture
uv run --group test pytest -m internet    # downloads from the Ensembl FTP site
uvx ruff check . && uvx ruff format --check .
```

## License

The source code is licensed under [BSD-3-Clause](LICENSE). Upstream test data
and configuration retain their own terms; see [test data provenance](tests/data/README.md).
