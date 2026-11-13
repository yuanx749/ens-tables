import pytest

from ens_tables import scanpy
from ens_tables.pybiomart import DEFAULT_HOST, MART, Dataset, Mart, Server, release_of

HUMAN = "hsapiens_gene_ensembl"


@pytest.mark.parametrize(
    ("host", "release"),
    [
        ("www.ensembl.org", 116),
        ("http://www.ensembl.org", 116),
        ("https://useast.ensembl.org/", 116),
        ("http://jun2026.archive.ensembl.org", 116),
        ("may2024.archive.ensembl.org", 112),
        ("http://feb2014.archive.ensembl.org", 75),
    ],
)
def test_release_of(host, release):
    assert release_of(host) == release


def test_release_of_unknown_host():
    with pytest.raises(ValueError, match="release=N"):
        release_of("grch37.ensembl.org")


@pytest.mark.parametrize("cls, args", [(Server, ()), (Mart, (MART, "ensembl_mart_116", "Genes")), (Dataset, (HUMAN,))])
def test_none_host_uses_default(cls, args):
    instance = cls(*args, host=None)
    assert instance.host == DEFAULT_HOST
    assert instance.release == 116


def test_unsupported_mart_is_rejected():
    with pytest.raises(ValueError, match="Only the gene mart"):
        Mart("ENSEMBL_MART_SNP", "snp_mart_116", "Variation")


@pytest.mark.parametrize("cls, args", [(Mart, (MART, "ensembl_mart_116", "Genes")), (Dataset, (HUMAN,))])
def test_unsupported_schema_is_rejected(cls, args):
    with pytest.raises(ValueError, match="Only the 'default' virtual schema"):
        cls(*args, virtual_schema="no_such_schema")


@pytest.mark.usefixtures("mart")
class TestPybiomart:
    def test_server_mart_dataset(self):
        server = Server(host="http://www.ensembl.org")
        assert server.list_marts().to_dict("records") == [
            {"name": "ENSEMBL_MART_ENSEMBL", "display_name": "Ensembl Genes 116"}
        ]
        mart = server["ENSEMBL_MART_ENSEMBL"]
        assert list(mart.list_datasets()["name"]) == [HUMAN]
        assert mart[HUMAN].display_name == "Human genes (GRCh38.p14)"

    def test_query_uses_display_names_and_inferred_types(self):
        dataset = Dataset(name=HUMAN, host="http://www.ensembl.org")
        result = dataset.query(
            attributes=["ensembl_gene_id", "external_gene_name", "start_position", "entrezgene_id"],
            filters={"chromosome_name": ["MT"]},
        )
        assert list(result.columns) == [
            "Gene stable ID",
            "Gene name",
            "Gene start (bp)",
            "NCBI gene (formerly Entrezgene) ID",
        ]
        assert result["Gene start (bp)"].dtype == "int64"
        assert result["NCBI gene (formerly Entrezgene) ID"].dtype == "int64"
        assert sorted(result["Gene name"]) == ["MT-CO1", "MT-ND1"]

    def test_query_with_attribute_names(self):
        dataset = Dataset(name=HUMAN, host="www.ensembl.org")
        result = dataset.query(attributes=["external_gene_name", "hgnc_symbol"], use_attr_names=True)
        assert list(result.columns) == ["external_gene_name", "hgnc_symbol"]
        assert result["hgnc_symbol"].isna().sum() == 1

    def test_pybiomart_boolean_values(self):
        dataset = Dataset(name=HUMAN, host="www.ensembl.org")
        excluded = dataset.query(attributes=["ensembl_gene_id"], filters={"with_hgnc": "Excluded"})
        included = dataset.query(attributes=["ensembl_gene_id"], filters={"with_hgnc": "included"})
        assert len(excluded) == 1
        assert len(included) == 7

    @pytest.mark.parametrize("chromosome", [17, "17", [17], (17,)])
    def test_numeric_filter_values(self, chromosome):
        result = Dataset(HUMAN).query(
            attributes=["ensembl_gene_id"],
            filters={"chromosome_name": chromosome, "strand": -1, "start": [7661779], "end": (7687546,)},
            use_attr_names=True,
        )
        assert result["ensembl_gene_id"].tolist() == ["ENSG00000141510"]

    @pytest.mark.parametrize("value", [[], (), "", [""], " "])
    def test_empty_filter_is_rejected(self, value):
        with pytest.raises(ValueError, match="has no value"):
            Dataset(HUMAN).query(attributes=["ensembl_gene_id"], filters={"chromosome_name": value})

    def test_empty_unknown_filter_is_rejected(self):
        with pytest.raises(KeyError, match="Unknown filter"):
            Dataset(HUMAN).query(attributes=["ensembl_gene_id"], filters={"no_such_filter": []})

    @pytest.mark.parametrize("only_unique", [True, False])
    def test_single_column_skips_missing_values(self, only_unique):
        result = Dataset(HUMAN).query(attributes=["entrezgene_id"], only_unique=only_unique, use_attr_names=True)
        assert sorted(result["entrezgene_id"]) == [672, 4512, 4535, 7157, 8386, 653166]
        assert result["entrezgene_id"].dtype == "int64"

    def test_single_column_with_only_missing_values_is_empty(self):
        result = Dataset(HUMAN).query(attributes=["hgnc_symbol"], filters={"link_ensembl_gene_id": ["ENSG00000272235"]})
        assert result.empty
        assert list(result.columns) == ["HGNC symbol"]

    def test_missing_values_in_multiple_columns_are_preserved(self):
        result = Dataset(HUMAN).query(
            attributes=["external_gene_name", "hgnc_symbol"],
            filters={"link_ensembl_gene_id": ["ENSG00000272235"]},
        )
        assert result.shape == (1, 2)
        assert result.isna().all().all()

    def test_default_attributes(self):
        dataset = Dataset(name=HUMAN, host="www.ensembl.org")
        assert list(dataset.default_attributes) == [
            "ensembl_gene_id",
            "ensembl_gene_id_version",
            "ensembl_transcript_id",
            "ensembl_transcript_id_version",
        ]
        assert list(dataset.query().columns) == [
            "Gene stable ID",
            "Gene stable ID version",
            "Transcript stable ID",
            "Transcript stable ID version",
        ]


@pytest.mark.usefixtures("mart")
class TestScanpy:
    def test_mitochondrial_genes(self):
        genes = scanpy.mitochondrial_genes("hsapiens")
        assert list(genes.columns) == ["external_gene_name"]
        assert sorted(genes["external_gene_name"]) == ["MT-CO1", "MT-ND1"]

    def test_biomart_annotations(self):
        annotations = scanpy.biomart_annotations(
            "hsapiens", ["ensembl_gene_id", "start_position", "end_position", "chromosome_name"]
        ).set_index("ensembl_gene_id")
        assert annotations.loc["ENSG00000141510"].to_dict() == {
            "start_position": 7661779,
            "end_position": 7687546,
            "chromosome_name": "17",
        }
