import gzip
import shutil
from pathlib import Path

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

import ens_tables as et

ORGANISMS = Path(__file__).parent / "data" / "organisms"

HUMAN = {"assembly": "GCA_000001405.29", "annotation": "2026_04"}
TP53 = "ENSG00000141510"
BRCA1 = "ENSG00000012048"
OR1D5 = "ENSG00000262628"
ALT_GENE = "ENSG00000291343"
ENTREZ = "NCBI gene (formerly Entrezgene)"


@pytest.mark.usefixtures("organisms")
class TestTables:
    def test_genes(self):
        genes = et.genes(**HUMAN)
        assert list(genes.columns) == [
            "ensembl_gene_id",
            "gene_version",
            "ensembl_gene_id_version",
            "external_gene_name",
            "gene_biotype",
            "description",
            "chromosome_name",
            "start_position",
            "end_position",
            "strand",
            "source",
        ]
        tp53 = genes.set_index("ensembl_gene_id").loc[TP53]
        assert tp53.to_dict() == {
            "gene_version": 21,
            "ensembl_gene_id_version": "ENSG00000141510.21",
            "external_gene_name": "TP53",
            "gene_biotype": "protein_coding",
            "description": "tumor protein p53 [Source:HGNC Symbol;Acc:HGNC:11998]",
            "chromosome_name": "17",
            "start_position": 7661779,
            "end_position": 7687546,
            "strand": -1,
            "source": "ensembl_havana",
        }
        assert genes["start_position"].dtype == "Int64"
        assert genes.attrs["include_alt"] is True
        assert genes.attrs["source"].endswith("2026_04/geneset/genes-including_alt.gff3.gz")

    def test_include_alt(self):
        everything = set(et.genes(**HUMAN)["ensembl_gene_id"])
        primary = et.genes(**HUMAN, include_alt=False)
        assert everything - set(primary["ensembl_gene_id"]) == {ALT_GENE}
        assert primary.attrs["source"].endswith("2026_04/geneset/genes.gff3.gz")

    def test_transcripts(self):
        transcripts = et.transcripts(**HUMAN)
        tp53 = transcripts[transcripts["ensembl_gene_id"] == TP53]
        assert len(tp53) == 40
        assert set(tp53["ensembl_gene_id_version"]) == {"ENSG00000141510.21"}
        assert (
            tp53["ensembl_transcript_id"] + "." + tp53["transcript_version"].astype(str)
            == tp53["ensembl_transcript_id_version"]
        ).all()

    def test_xrefs(self):
        xrefs = et.xrefs(**HUMAN)
        assert xrefs.attrs["excluded_rows"] == 38
        assert set(xrefs["level"]) == {"gene", "transcript", "protein"}
        gene_level = xrefs[xrefs["level"] == "gene"]
        assert gene_level["ensembl_transcript_id"].isna().all()
        assert gene_level["ensembl_peptide_id"].isna().all()
        assert not xrefs["ensembl_gene_id"].str.startswith("LRG_").any()

    def test_xrefs_follow_gene_scope(self):
        primary = et.xrefs(**HUMAN, include_alt=False)
        assert ALT_GENE not in set(primary["ensembl_gene_id"])
        assert primary.attrs["excluded_rows"] > et.xrefs(**HUMAN).attrs["excluded_rows"]

    def test_xrefs_by_database(self):
        hgnc = et.xrefs(**HUMAN, db="HGNC Symbol")
        assert set(hgnc["db_name"]) == {"HGNC Symbol"}
        assert hgnc.set_index("ensembl_gene_id").loc[TP53, "xref_id"] == "HGNC:11998"

    def test_unknown_database(self):
        with pytest.raises(ValueError, match=r"Unknown db_name \['HGNC'\]; available: .*'HGNC Symbol'"):
            et.xrefs(**HUMAN, db=["HGNC"])

    def test_homologies(self):
        mouse = et.homologies(**HUMAN, homology="2026_07_13", ref_species="mus_musculus")
        assert list(mouse.columns) == [
            "ensembl_gene_id",
            "external_gene_name",
            "ref_species",
            "ref_assembly_name",
            "ref_gene_stable_id",
            "ref_gene_name",
            "homology_type",
            "query_perc_id",
            "query_perc_cov",
        ]
        tp53 = mouse.set_index("ensembl_gene_id").loc[TP53]
        assert (tp53["ref_gene_stable_id"], tp53["homology_type"]) == ("ENSMUSG00000059552", "homolog_rbbh")
        assert set(mouse["ref_assembly_name"]) == {"GRCm39"}
        assert mouse.attrs["assembly_name"] == "GRCh38"
        assert len(et.homologies(**HUMAN, homology="2026_07_13")["ref_species"].unique()) > 1

    def test_homologies_missing_names_are_null(self):
        homologies = et.homologies(**HUMAN, homology="2026_07_13")
        assert homologies["ref_gene_name"].isna().sum() == 24
        assert not (homologies[["external_gene_name", "ref_gene_name"]] == "").any().any()

    def test_unknown_ref_species(self):
        with pytest.raises(ValueError, match="Unknown ref_species"):
            et.homologies(**HUMAN, homology="2026_07_13", ref_species="mouse")

    @pytest.mark.parametrize("value", [[], (), "", " ", [""], ["mus_musculus", " "]])
    @pytest.mark.parametrize("function, parameter", [("xrefs", "db"), ("homologies", "ref_species")])
    def test_empty_selection(self, monkeypatch, value, function, parameter):
        def no_download(*args, **kwargs):
            pytest.fail("Empty selections must be rejected before reading data")

        monkeypatch.setattr(et._organisms, "_convert", no_download)
        arguments = HUMAN | {parameter: value}
        if function == "homologies":
            arguments["homology"] = "2026_07_13"
        with pytest.raises(ValueError, match=rf"{parameter}.*empty.*None"):
            getattr(et, function)(**arguments)

    @pytest.mark.parametrize(
        ("arguments", "message"),
        [
            ({"assembly": "GRCh38", "annotation": "2026_04"}, "assembly accession"),
            ({"assembly": "GCA_000001405.29", "annotation": "2026-04"}, "annotation date"),
        ],
    )
    def test_invalid_versions(self, arguments, message):
        with pytest.raises(ValueError, match=message):
            et.genes(**arguments)

    def test_invalid_homology_date(self):
        with pytest.raises(ValueError, match="homology date"):
            et.homologies(**HUMAN, homology="latest")


@pytest.mark.usefixtures("organisms")
class TestUserTasks:
    def test_annotate_gene_list(self):
        ids = [BRCA1, "ENSG00000000000", TP53]
        var = pd.DataFrame(index=pd.Index(ids, name="gene_ids"))
        genes = et.genes(**HUMAN).set_index("ensembl_gene_id")
        annotated = var.join(genes[["external_gene_name", "chromosome_name", "start_position"]])
        assert list(annotated.index) == ids
        assert annotated.loc["ENSG00000000000"].isna().all()
        entrez = et.xrefs(**HUMAN, db=ENTREZ).drop_duplicates(["ensembl_gene_id", "xref_id"])
        per_gene = entrez.groupby("ensembl_gene_id")["xref_id"].agg(";".join).rename("entrez")
        annotated = var.join(per_gene)
        assert list(annotated.index) == ids
        assert annotated.loc[TP53, "entrez"] == "7157"

    def test_tx2gene(self):
        transcripts = et.transcripts(**HUMAN)
        tx2gene = transcripts[["ensembl_transcript_id_version", "ensembl_gene_id_version"]]
        quantified = pd.Series(["ENST00000269305.9", "ENST00000357654.9"], name="transcript")
        matched = quantified.map(tx2gene.set_index("ensembl_transcript_id_version")["ensembl_gene_id_version"])
        assert matched.tolist() == ["ENSG00000141510.21", "ENSG00000012048.28"]
        assert transcripts["ensembl_gene_id"].isin(et.genes(**HUMAN)["ensembl_gene_id"]).all()

    def test_gene_to_entrez_and_go(self):
        entrez = et.xrefs(**HUMAN, db=ENTREZ)
        pairs = entrez[["ensembl_gene_id", "xref_id"]].drop_duplicates()
        assert set(pairs.loc[pairs["ensembl_gene_id"] == OR1D5, "xref_id"]) == {"8386", "653166"}
        go = et.xrefs(**HUMAN, db="GO")
        evidence = go["xref_source"].str.rsplit(":", n=1).str[-1]
        assert evidence.str.fullmatch(r"[A-Z]{2,4}").all()
        go_pairs = go[["ensembl_gene_id", "xref_id"]].drop_duplicates()
        assert len(go_pairs) < len(go)

    def test_homologies_offline(self, monkeypatch):
        first = et.homologies(**HUMAN, homology="2026_07_13", ref_species="mus_musculus")
        monkeypatch.setenv("ENS_TABLES_ORGANISMS", "file:///nonexistent")
        again = et.homologies(**HUMAN, homology="2026_07_13", ref_species="mus_musculus")
        pd.testing.assert_frame_equal(first, again)
        assert again.attrs["homology"] == "2026_07_13"


def test_malformed_gff_row(tmp_path):
    source = ORGANISMS / "GCA/000/001/405/29/ensembl/2026_04/geneset/genes.gff3.gz"
    with gzip.open(source, "rt") as stream:
        text = stream.read()
    malformed = tmp_path / "malformed.gff3"
    malformed.write_text(text + "17\tensembl\tgene\t100\t200\t.\t+\t.\n")
    with pytest.raises(pa.ArrowInvalid, match="Expected 9 columns, got 8"):
        et._organisms._read_gff(malformed)


def test_xrefs_on_empty_cache(monkeypatch, tmp_path):
    monkeypatch.setenv("ENS_TABLES_ORGANISMS", ORGANISMS.as_uri())
    monkeypatch.setenv("ENS_TABLES_CACHE", str(tmp_path / "cache"))
    et._organisms._md5sums.cache_clear()
    assert len(et.xrefs(**HUMAN, db="HGNC Symbol")) == 8
    et._organisms._md5sums.cache_clear()


def test_xrefs_without_records(tmp_path):
    source = ORGANISMS / "GCA/000/001/405/29/ensembl/2026_04/geneset/xref.tsv.gz"
    with gzip.open(source, "rt") as stream:
        header = stream.readline()
    raw = tmp_path / "xref.tsv.gz"
    with gzip.open(raw, "wt") as stream:
        stream.write(header)
    target = tmp_path / "tables/xrefs.parquet"
    et._organisms._write_xrefs(raw, {"xrefs": target})
    table = pq.read_table(target)
    assert table.num_rows == 0
    assert table.column_names == list(et._organisms.XREF_COLUMNS.values())
    assert table.schema.field("xref_id").type == pa.string()
    assert table.schema.field("ensembl_identity").type == pa.float64()


def test_failed_xref_conversion_closes_writers(monkeypatch, tmp_path):
    source = ORGANISMS / "GCA/000/001/405/29/ensembl/2026_04/geneset/xref.tsv.gz"
    with gzip.open(source, "rt") as stream:
        header, first = stream.readline(), stream.readline()
    invalid = first.rstrip("\n").split("\t")
    invalid[header.rstrip("\n").split("\t").index("db_name")] = ""
    raw = tmp_path / "xref.tsv.gz"
    with gzip.open(raw, "wt") as stream:
        stream.write(header + first * 100 + "\t".join(invalid) + "\n")

    open_csv = et._organisms.csv.open_csv
    writer_class = pq.ParquetWriter
    writers = []

    def small_batches(*args, **kwargs):
        kwargs["read_options"].block_size = 512
        return open_csv(*args, **kwargs)

    def track_writer(*args, **kwargs):
        writer = writer_class(*args, **kwargs)
        writers.append(writer)
        return writer

    monkeypatch.setattr(et._organisms.csv, "open_csv", small_batches)
    monkeypatch.setattr(et._organisms.pq, "ParquetWriter", track_writer)
    target = tmp_path / "tables/xrefs.parquet"
    try:
        with pytest.raises(ValueError, match="without db_name"):
            et._organisms._write_xrefs(raw, {"xrefs": target})
        assert writers and all(not writer.is_open for writer in writers)
        assert not list(target.parent.iterdir())
    finally:
        for writer in writers:
            writer.close()


def test_annotation_without_alt_file(monkeypatch, tmp_path):
    root = tmp_path / "organisms"
    shutil.copytree(ORGANISMS, root)
    geneset = root / "GCA/000/001/405/29/ensembl/2026_04/geneset"
    (geneset / "genes-including_alt.gff3.gz").unlink()
    md5sum = geneset / "md5sum.txt"
    md5sum.write_text("".join(line for line in md5sum.read_text().splitlines(True) if "including_alt" not in line))
    monkeypatch.setenv("ENS_TABLES_ORGANISMS", root.as_uri())
    monkeypatch.setenv("ENS_TABLES_CACHE", str(tmp_path / "cache"))
    et._organisms._md5sums.cache_clear()
    genes = et.genes(**HUMAN)
    assert genes.attrs["source"].endswith("2026_04/geneset/genes.gff3.gz")
    assert ALT_GENE not in set(genes["ensembl_gene_id"])
    et._organisms._md5sums.cache_clear()


def test_checksum_mismatch(monkeypatch, tmp_path):
    root = tmp_path / "organisms"
    shutil.copytree(ORGANISMS, root)
    md5sum = root / "GCA/000/001/405/29/ensembl/2026_04/geneset/md5sum.txt"
    md5sum.write_text(md5sum.read_text().replace("genes-including_alt.gff3.gz", "other.gz"))
    md5sum.write_text(md5sum.read_text() + f"{'0' * 32}  genes-including_alt.gff3.gz\n")
    monkeypatch.setenv("ENS_TABLES_ORGANISMS", root.as_uri())
    monkeypatch.setenv("ENS_TABLES_CACHE", str(tmp_path / "cache"))
    et._organisms._md5sums.cache_clear()
    with pytest.raises(et.ChecksumError):
        et.genes(**HUMAN)
    assert not [path for path in (tmp_path / "cache").rglob("*") if path.name.startswith(".")]
    et._organisms._md5sums.cache_clear()


@pytest.mark.internet
@pytest.mark.usefixtures("ensembl_ftp")
def test_human_homologies_from_ensembl():
    published = et.annotations(HUMAN["assembly"])
    assert {"provider": "ensembl", "annotation": "2026_04", "homology": "2026_07_13"} in published.to_dict("records")
    mouse = et.homologies(**HUMAN, homology="2026_07_13", ref_species="mus_musculus")
    assert len(mouse) == 18991
    assert mouse["homology_type"].value_counts().to_dict() == {"homolog_rbbh": 15270, "homolog_bbh": 3721}
