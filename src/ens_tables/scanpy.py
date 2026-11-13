"""Ensembl query adapters for `scanpy.queries.biomart_annotations` and `mitochondrial_genes`."""

from .pybiomart import MART, Server


def _simple_query(org, attrs, *, filters=None, host):
    attrs = [attrs] if isinstance(attrs, str) else list(attrs)
    dataset = Server(host).marts[MART].datasets[f"{org}_gene_ensembl"]
    return dataset.query(attributes=attrs, filters=filters, use_attr_names=True)


def biomart_annotations(org, attrs, *, host="www.ensembl.org", use_cache=False):
    """Gene annotations of an organism such as "hsapiens", like `scanpy.queries.biomart_annotations`."""
    return _simple_query(org, attrs, host=host)


def mitochondrial_genes(
    org, *, attrname="external_gene_name", host="www.ensembl.org", use_cache=False, chromosome="MT"
):
    """Mitochondrial genes of an organism, like `scanpy.queries.mitochondrial_genes`."""
    return _simple_query(org, [attrname], filters={"chromosome_name": [chromosome]}, host=host)
