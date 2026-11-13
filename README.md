# ens-tables

Ensembl gene annotation, cross-references and orthologs as pandas DataFrames, built from Ensembl's bulk files instead of BioMart.

```bash
pip install ens-tables
```

```python
import ens_tables
```

## Why

- Ensembl BioMart is frozen at release 116 and is not moving to the new Ensembl platform. The REST API is frozen at 116 too.
- New data is published only on the new platform: per-assembly FTP files (`genes.gtf.gz`, `xref.tsv.gz`, `homology.tsv.gz`) and a single-gene GraphQL API.
- No maintained Python package covers bulk annotation and bulk ortholog mapping with release pinning on a post-BioMart backend.

## Scope of the first version

- `genes`, `xrefs`, `orthologs` for a species, pinned to a legacy release (`release=116`) or a new-platform annotation (`annotation="2026_04"`).
- Backend: Ensembl FTP bulk files, checksum-verified and cached locally as parquet; works offline once cached.
- Compatibility: pybiomart `Server` / `Dataset.query(attributes, filters)`, and scanpy's `biomart_annotations` and `mitochondrial_genes`.
- Every result records its `source`, `method` and release, because legacy Compara orthology types and new-platform RBBH/BBH homologies differ.
