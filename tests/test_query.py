import gzip
from pathlib import Path

import pandas as pd
import pytest

import ens_tables as et
from ens_tables import _mart
from ens_tables._cache import bsd_sum, fetch

FTP = Path(__file__).parent / "data" / "ftp"

HUMAN = "hsapiens_gene_ensembl"
TP53 = "ENSG00000141510"
BRCA1 = "ENSG00000012048"
OR1D5 = "ENSG00000262628"
SNORD1C = "ENSG00000274091"
UNNAMED = "ENSG00000272235"


def rows(frame):
    return sorted(tuple(None if pd.isna(value) else value for value in row) for row in frame.itertuples(index=False))


@pytest.mark.usefixtures("mart")
class TestQuery:
    def test_datasets(self):
        assert et.datasets().to_dict("records") == [
            {"name": HUMAN, "display_name": "Human genes (GRCh38.p14)", "assembly": "GRCh38.p14"}
        ]

    def test_gene_attributes(self):
        genes = et.query(
            HUMAN,
            ["ensembl_gene_id", "external_gene_name", "chromosome_name", "start_position", "end_position", "strand"],
            {"ensembl_gene_id": TP53},
        )
        assert rows(genes) == [(TP53, "TP53", "17", 7661779, 7687546, -1)]
        assert genes["start_position"].dtype == "Int64"
        assert genes.attrs["release"] == 116

    def test_missing_values_are_null(self):
        genes = et.query(HUMAN, ["external_gene_name", "hgnc_symbol"], {"ensembl_gene_id": UNNAMED})
        assert rows(genes) == [(None, None)]

    def test_multi_valued_attributes_expand_rows(self):
        xrefs = et.query(HUMAN, ["ensembl_gene_id", "entrezgene_id"], {"ensembl_gene_id": OR1D5})
        assert rows(xrefs) == [(OR1D5, "653166"), (OR1D5, "8386")]

    def test_orthologs(self):
        orthologs = et.query(
            HUMAN,
            ["ensembl_gene_id", "mmusculus_homolog_ensembl_gene", "mmusculus_homolog_orthology_type"],
            {"ensembl_gene_id": [TP53, SNORD1C]},
        )
        assert rows(orthologs) == [
            (TP53, "ENSMUSG00000059552", "ortholog_one2one"),
            (SNORD1C, "ENSMUSG00000065635", "ortholog_one2many"),
            (SNORD1C, "ENSMUSG00000065640", "ortholog_one2many"),
            (SNORD1C, "ENSMUSG00000077604", "ortholog_one2many"),
        ]

    @pytest.mark.parametrize("strand", [1, "1", [1]])
    def test_scalar_and_list_filter_values(self, strand):
        genes = et.query(HUMAN, ["external_gene_name"], {"chromosome_name": "MT", "strand": strand})
        assert rows(genes) == [("MT-CO1",), ("MT-ND1",)]

    @pytest.mark.parametrize("filters", [{"chromosome_name": []}, {"start": ""}, {"end": [" "]}])
    def test_empty_filter_is_rejected(self, filters):
        with pytest.raises(ValueError, match="has no value"):
            et.query(HUMAN, ["ensembl_gene_id"], filters)

    def test_range_filter_takes_one_value(self):
        with pytest.raises(ValueError, match="takes one value"):
            et.query(HUMAN, ["ensembl_gene_id"], {"chromosome_name": "1", "start": [1, 2]})

    def test_list_filter_on_cross_reference_table(self):
        genes = et.query(HUMAN, ["ensembl_gene_id", "hgnc_symbol"], {"hgnc_symbol": "TP53,BRCA1"})
        assert rows(genes) == [(BRCA1, "BRCA1"), (TP53, "TP53")]

    @pytest.mark.parametrize("attribute, expected", [("ensembl_gene_id", TP53), ("hgnc_symbol", "TP53")])
    def test_internal_gene_id_filter(self, attribute, expected):
        genes = et.query(HUMAN, [attribute], {"gene_id": ["131372"]})
        assert rows(genes) == [(expected,)]

    def test_internal_transcript_key_attribute(self):
        transcripts = et.query(HUMAN, ["transcript_id_key"], {"ensembl_transcript_id": "ENST00000269305"})
        assert rows(transcripts) == [(535312,)]

    def test_boolean_filter_on_main_table(self):
        without_hgnc = et.query(HUMAN, ["ensembl_gene_id"], {"with_hgnc": False})
        with_hgnc = et.query(HUMAN, ["ensembl_gene_id"], {"with_hgnc": "only"})
        assert rows(without_hgnc) == [(UNNAMED,)]
        assert len(with_hgnc) == 7

    def test_region_filter(self):
        genes = et.query(HUMAN, ["external_gene_name"], {"chromosome_name": "1", "start": 4000000, "end": 5000000})
        assert rows(genes) == [("EEF1DP6",)]

    def test_transcript_attributes_switch_to_transcript_table(self):
        transcripts = et.query(
            HUMAN,
            ["ensembl_gene_id", "ensembl_transcript_id", "transcript_biotype"],
            {"ensembl_gene_id": TP53, "transcript_is_canonical": True},
        )
        assert rows(transcripts) == [(TP53, "ENST00000269305", "protein_coding")]

    def test_unique(self):
        assert len(et.query(HUMAN, ["chromosome_name"])) == 3
        assert len(et.query(HUMAN, ["chromosome_name"], unique=False)) == 8

    def test_unknown_attribute(self):
        with pytest.raises(KeyError, match="Unknown attribute"):
            et.query(HUMAN, ["no_such_attribute"])

    def test_attributes_from_different_pages(self):
        with pytest.raises(ValueError, match="attribute pages"):
            et.query(HUMAN, ["hgnc_symbol", "mmusculus_homolog_ensembl_gene"])

    def test_server_computed_attribute(self):
        attributes = et.attributes(HUMAN)
        sequence = attributes.loc[(attributes["page"] == "sequences") & ~attributes["available"], "name"].iloc[0]
        with pytest.raises(ValueError, match="computed by the BioMart server"):
            et.query(HUMAN, [sequence])

    def test_invalid_boolean_value(self):
        with pytest.raises(ValueError, match="Boolean filter"):
            et.query(HUMAN, ["ensembl_gene_id"], {"with_hgnc": "yes"})

    def test_release_after_116(self):
        with pytest.raises(ValueError, match="up to 116"):
            et.query(HUMAN, ["ensembl_gene_id"], release=117)

    def test_compound_filter_is_rejected(self):
        filters = et.filters(HUMAN).set_index("name")
        assert not filters.loc["chromosomal_region", "available"]
        with pytest.raises(ValueError, match="chromosome_name,start,end,strand"):
            et.query(HUMAN, ["ensembl_gene_id"], {"chromosomal_region": "17:7661779:7687546"})

    def test_cache_is_used_offline(self, monkeypatch, fixture_cache):
        et.query(HUMAN, ["ensembl_gene_id"])
        monkeypatch.setenv("ENS_TABLES_FTP", "file:///nonexistent")
        assert len(et.query(HUMAN, ["ensembl_gene_id"])) == 8
        assert not [path for path in fixture_cache.rglob("*") if path.name.startswith(".")]


def test_bsd_sum(tmp_path):
    path = tmp_path / "abc"
    path.write_bytes(b"abc")
    assert bsd_sum(path) == (16556, 1)


def test_checksum_mismatch(tmp_path):
    source = tmp_path / "source"
    source.write_bytes(b"abc")
    with pytest.raises(et.ChecksumError):
        fetch(source.as_uri(), tmp_path / "copy", (1, 1))
    assert list(tmp_path.iterdir()) == [source]


def test_release_with_older_dump_format(monkeypatch, tmp_path):
    """Releases up to 82 ship CHECKSUMS.gz, and older dumps escape newlines as a backslash and a newline."""
    target = tmp_path / "ftp/release-75/mysql/ensembl_mart_75"
    target.mkdir(parents=True)
    for path in (FTP / "release-116/mysql/ensembl_mart_116").glob("*.gz"):
        data = path.read_bytes()
        if path.name == "meta_conf__xml__dm.txt.gz":
            data = gzip.compress(gzip.decompress(data).replace(b"\\n", b"\\\n"), mtime=0)
        (target / path.name.replace("ensembl_mart_116", "ensembl_mart_75")).write_bytes(data)
    checksums = [
        f"{checksum} {blocks} {path.name}"
        for path in sorted(target.glob("*.gz"))
        for checksum, blocks in [bsd_sum(path)]
    ]
    (target / "CHECKSUMS.gz").write_bytes(gzip.compress("\n".join(checksums).encode()))
    monkeypatch.setenv("ENS_TABLES_FTP", (tmp_path / "ftp").as_uri())
    monkeypatch.setenv("ENS_TABLES_CACHE", str(tmp_path / "cache"))
    for function in [_mart._checksums, _mart._schema, _mart._datasets, _mart._config]:
        function.cache_clear()
    genes = et.query(HUMAN, ["external_gene_name"], {"chromosome_name": "MT"}, release=75)
    assert rows(genes) == [("MT-CO1",), ("MT-ND1",)]
    for function in [_mart._checksums, _mart._schema, _mart._datasets, _mart._config]:
        function.cache_clear()


def test_release_89_is_rejected():
    with pytest.raises(ValueError, match="Release 89"):
        et.query(HUMAN, ["ensembl_gene_id"], release=89)


@pytest.mark.internet
@pytest.mark.usefixtures("ensembl_ftp")
def test_mitochondrial_genes_from_ensembl():
    genes = et.query(HUMAN, ["ensembl_gene_id", "external_gene_name"], {"chromosome_name": "MT"})
    assert len(genes) == 37
    assert "MT-ND1" in set(genes["external_gene_name"])
