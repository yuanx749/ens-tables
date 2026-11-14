"""The attribute mapping in docs/migration.md, checked on the fixtures, which share the same genes."""

from pathlib import Path

import pandas as pd
import pytest

import ens_tables as et
from ens_tables import scanpy

HUMAN = "hsapiens_gene_ensembl"
GENOME = {"assembly": "GCA_000001405.29", "annotation": "2026_04"}
ORGANISMS = Path(__file__).parent / "data" / "organisms"


@pytest.fixture
def both(mart, monkeypatch):
    monkeypatch.setenv("ENS_TABLES_ORGANISMS", ORGANISMS.as_uri())


def same(new, old):
    key = list(new.columns)
    new = new.sort_values(key).reset_index(drop=True).replace("", None)
    old = old.sort_values(key).reset_index(drop=True).replace("", None)
    pd.testing.assert_frame_equal(new, old, check_dtype=False)


@pytest.mark.usefixtures("both")
class TestMapping:
    def test_genes(self):
        names = ["ensembl_gene_id", "external_gene_name", "gene_biotype", "description", "chromosome_name"]
        names += ["start_position", "end_position", "strand", "ensembl_gene_id_version"]
        old = et.query(HUMAN, [*names, "version"]).rename(columns={"version": "gene_version"})
        new = et.genes(**GENOME, include_alt=False)[[*names, "gene_version"]]
        same(new, old)

    def test_transcripts(self):
        names = ["ensembl_transcript_id", "ensembl_transcript_id_version", "transcript_version", "ensembl_gene_id"]
        names += ["external_transcript_name", "transcript_biotype", "transcript_start", "transcript_end"]
        same(et.transcripts(**GENOME, include_alt=False)[names], et.query(HUMAN, names))

    @pytest.mark.parametrize(
        ("database", "column", "attribute"),
        [
            ("HGNC Symbol", "xref_label", "hgnc_symbol"),
            ("HGNC Symbol", "xref_id", "hgnc_id"),
            ("NCBI gene (formerly Entrezgene)", "xref_id", "entrezgene_id"),
        ],
    )
    def test_cross_references(self, database, column, attribute):
        xrefs = et.xrefs(**GENOME, db=database, include_alt=False)
        new = xrefs[["ensembl_gene_id", column]].drop_duplicates().set_axis(["ensembl_gene_id", attribute], axis=1)
        old = et.query(HUMAN, ["ensembl_gene_id", attribute]).dropna()
        same(new, old)

    def test_mitochondrial_genes(self):
        genes = et.genes(**GENOME)
        mito = genes.loc[genes["chromosome_name"] == "MT", ["external_gene_name"]]
        same(mito, scanpy.mitochondrial_genes("hsapiens"))
