# Migrating from BioMart, pybiomart and scanpy.queries

Ensembl BioMart is frozen at release 116 and is not moving to the new Ensembl platform. This guide covers two steps: keeping existing BioMart queries working, and moving to the new platform's tables when you need annotation after release 116.

## 1. Keep existing BioMart queries

### pybiomart

For the supported query and navigation methods shown below, change the import. The tested queries preserve pybiomart's columns and dtypes; see the limitations below before migrating other uses.

```python
from ens_tables.pybiomart import Dataset, Server  # instead of: from pybiomart import Dataset, Server

dataset = Dataset(name="hsapiens_gene_ensembl", host="http://www.ensembl.org")
genes = dataset.query(attributes=["ensembl_gene_id", "external_gene_name"], filters={"chromosome_name": ["MT"]})

mart = Server(host="http://www.ensembl.org")["ENSEMBL_MART_ENSEMBL"]
mouse = mart["mmusculus_gene_ensembl"]
```

The host only selects the Ensembl release:

| Host | Release |
|---|---|
| `www.ensembl.org`, `useast.ensembl.org`, `uswest.ensembl.org`, `asia.ensembl.org` | 116 |
| `jun2026.archive.ensembl.org` … `dec2021.archive.ensembl.org` | 116 … 105 |
| `may2015.archive.ensembl.org`, `oct2014.archive.ensembl.org`, `feb2014.archive.ensembl.org` | 80, 77, 75 |
| any other host | pass `release=N` |

An explicit `release=N` overrides the host mapping and selects the standard Ensembl dump for that release; it does not select another provider or the current GRCh37 service. The default host, including `host=None`, is Ensembl, whereas original pybiomart defaults to `www.biomart.org`.

### scanpy.queries

```python
from ens_tables import scanpy as queries  # instead of: scanpy.queries

mito = queries.mitochondrial_genes("hsapiens")
annotations = queries.biomart_annotations(
    "hsapiens", ["ensembl_gene_id", "start_position", "end_position", "chromosome_name"]
).set_index("ensembl_gene_id")
```

### Raw martservice XML

For a single-dataset XML query using supported attributes and filters, pass the dataset, attribute names and filter values to `query()`. For example:

```xml
<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1">
  <Dataset name="hsapiens_gene_ensembl" interface="default">
    <Filter name="chromosome_name" value="21"/>
    <Attribute name="ensembl_gene_id"/>
    <Attribute name="hgnc_symbol"/>
  </Dataset>
</Query>
```

```python
import ens_tables as et

et.query("hsapiens_gene_ensembl", ["ensembl_gene_id", "hgnc_symbol"], {"chromosome_name": "21"}, release=116)
```

`uniqueRows="1"` is the default; pass `unique=False` for `uniqueRows="0"`. A boolean filter written as `excluded="1"` becomes `False`, and `excluded="0"` becomes `True`.

`query()` returns a DataFrame and does not parse XML or replace GSEApy's `Biomart` class. Multi-dataset XML queries and other BioMart formatters are outside this interface.

### Differences from a BioMart server

| | BioMart and pybiomart | ens-tables |
|---|---|---|
| Option filters such as `ensembl_gene_id` | pybiomart rejects them as unknown | supported |
| Empty filter values (`[]`, `""`, `[""]`) | ignored by some filters, rejected by others | an error; leave the filter out instead |
| `chromosomal_region` | supported | an error; use `chromosome_name`, `start`, `end` and `strand` |
| Sequences and other server-computed attributes | supported | marked unavailable in `attributes()`; querying them raises an error |
| Marts other than `ENSEMBL_MART_ENSEMBL`, virtual schemas other than `default` | available | an error |
| Attributes from several attribute pages in one query | an error | the same error |
| `use_cache`, `path`, `port`, mart `extra_params` | control the remote connection and requests cache | accepted and ignored; the local table cache is always used |
| Other HTTP methods and connection properties | available on pybiomart objects | not reproduced |
| Errors | `BiomartException` | `KeyError` for unknown names, `ValueError` for unsupported requests |
| Row order | server order | not guaranteed; sort if order matters |
| Metadata lists | pybiomart reads its filter and attribute descriptions | include additional option filters and resolved attribute pointers from the dump configuration |
| Single-column results | pybiomart drops missing values through TSV parsing | the adapters do the same; native `query()` retains missing values |
| GRCh37 | `grch37.ensembl.org` | `release=75`, the last release on GRCh37, with its 2014 annotation |
| Release 89 | archive | not supported; its dumps are compressed twice |

Tested: nine release-116 comparisons with pybiomart 0.2.0 and Scanpy 1.13.0 on human and mouse match on columns, dtypes and values after sorting rows.

## 2. Move to the new Ensembl platform

Annotation after release 116 appears only on the new platform. Its tables are pinned by assembly accession and annotation date, and homologies also by homology date:

```python
import ens_tables as et

human = {"assembly": "GCA_000001405.29", "annotation": "2026_04"}
genes = et.genes(**human)
```

For human and mouse 2026_04, the tested shared gene and transcript fields match release 116 when empty and missing gene descriptions are treated alike. HGNC and Entrez mappings match after projecting to unique gene–external-record pairs and excluding missing BioMart mappings. The new functions return separate tables with their own row structure and dtypes, so migrating a query can require projection, deduplication or a join.

| BioMart attribute | New platform |
|---|---|
| `ensembl_gene_id`, `external_gene_name`, `gene_biotype`, `description`, `chromosome_name`, `start_position`, `end_position`, `strand` | `genes()`, same column names |
| `version`, `ensembl_gene_id_version` | `genes()`: `gene_version`, `ensembl_gene_id_version` |
| `ensembl_transcript_id`, `ensembl_transcript_id_version`, `transcript_version`, `external_transcript_name`, `transcript_biotype`, `transcript_start`, `transcript_end` | `transcripts()`, same column names |
| `hgnc_symbol`, `hgnc_id` | `xrefs(db="HGNC Symbol")`: `xref_label`, `xref_id` |
| `entrezgene_id` | `xrefs(db="NCBI gene (formerly Entrezgene)")`: `xref_id` |
| `go_id` | `xrefs(db="GO")`: `xref_id`; the evidence code is the final colon-separated part of `xref_source` |
| `uniprotswissprot` | `xrefs(db="UniProtKB/Swiss-Prot")`: `xref_id` |
| `mmusculus_homolog_ensembl_gene`, `mmusculus_homolog_orthology_type` | `homologies(..., homology="2026_07_13", ref_species="mus_musculus")`: `ref_gene_stable_id`, `homology_type` |

This table locates corresponding fields; it does not promise identical GO, UniProt or homology relations across the two platforms. `xrefs()` keeps gene-, transcript- and protein-level records. For a gene-level mapping, select the gene ID and external ID columns and deduplicate; the README shows GO and Entrez examples.

Homologies differ in kind, not only in name: the new platform publishes `homolog_rbbh` and `homolog_bbh` pairs from each species' own file, not Compara's one-to-one and one-to-many types. Human-to-mouse and mouse-to-human pairs are different sets, so read the file of the species you start from.

### Recipes

```python
# Mitochondrial genes, as scanpy.queries.mitochondrial_genes("hsapiens")
mito = genes.loc[genes["chromosome_name"] == "MT", ["external_gene_name"]]

# HGNC symbols as query(..., ["ensembl_gene_id", "hgnc_symbol"]) gives them, without the genes that have none
hgnc = et.xrefs(**human, db="HGNC Symbol")[["ensembl_gene_id", "xref_label"]]
hgnc = hgnc.drop_duplicates().rename(columns={"xref_label": "hgnc_symbol"})

# Mouse homologs of human genes, one row per pair
mouse = et.homologies(**human, homology="2026_07_13", ref_species="mus_musculus")
pairs = mouse[["ensembl_gene_id", "ref_gene_stable_id", "homology_type"]]
```

Every `db` value is a full `db_name`; a wrong name raises an error that lists the available ones.

## 3. Offline use and CI

- The cache lives in `~/.cache/ens-tables` (`$XDG_CACHE_HOME` is respected); `ENS_TABLES_CACHE` moves it. Run the intended queries once online to fill all required tables and metadata, then restore that cache for offline jobs. Include the ens-tables version in the CI cache key: an update can require a new conversion-cache format.
- Queries and table functions work offline once their inputs are cached. `annotations()` always reads the published directory listing online; record the selected assembly and dates in the script instead of discovering them during an offline run.
- `ENS_TABLES_FTP` and `ENS_TABLES_ORGANISMS` point to mirrors of `https://ftp.ensembl.org/pub` and `https://ftp.ebi.ac.uk/pub/ensemblorganisms`, including `file://` directories.
- Several processes can fill the same cache at once; each writes to its own temporary files.
- `logging.basicConfig(level=logging.INFO)` shows downloads, conversions and cache hits.
