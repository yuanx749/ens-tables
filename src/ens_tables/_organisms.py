"""Tables from the per-assembly files of the new Ensembl platform (ftp.ebi.ac.uk/pub/ensemblorganisms)."""

import re
import tempfile
import urllib.request
from contextlib import ExitStack
from functools import cache
from pathlib import Path
from urllib.parse import unquote

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as csv
import pyarrow.parquet as pq

from ._cache import cache_root, download, fetch, logger, md5, organisms_root, temporary

TABLE_FORMAT = 4
ROW_GROUP = 100_000
ACCESSION = re.compile(r"(GC[AF])_(\d{3})(\d{3})(\d{3})\.(\d+)")
ANNOTATION = re.compile(r"\d{4}_\d{2}")
HOMOLOGY = re.compile(r"\d{4}_\d{2}_\d{2}")
LISTING = re.compile(r'href="([^"?/][^"?]*)/"')
GFF_COLUMNS = ["seqid", "source", "type", "start", "end", "score", "strand", "phase", "attributes"]
STRANDS = {"+": 1, "-": -1}
XREF_COLUMNS = {
    "gene_stable_id": "ensembl_gene_id",
    "transcript_stable_id": "ensembl_transcript_id",
    "protein_stable_id": "ensembl_peptide_id",
    "level": "level",
    "db_name": "db_name",
    "xref_id": "xref_id",
    "xref_label": "xref_label",
    "description": "xref_description",
    "info_type": "info_type",
    "source": "xref_source",
    "ensembl_identity": "ensembl_identity",
    "xref_identity": "xref_identity",
}
HOMOLOGY_COLUMNS = {
    "query_gene_stable_id": "ensembl_gene_id",
    "query_gene_name": "external_gene_name",
    "ref_species": "ref_species",
    "ref_assembly": "ref_assembly_name",
    "ref_gene_stable_id": "ref_gene_stable_id",
    "ref_gene_name": "ref_gene_name",
    "homology_type": "homology_type",
    "query_perc_id": "query_perc_id",
    "query_perc_cov": "query_perc_cov",
}


def _check(value, pattern, what, example):
    if not pattern.fullmatch(value):
        raise ValueError(f"{value!r} is not {what} such as {example!r}.")


def _genome_url(assembly, provider, annotation):
    _check(assembly, ACCESSION, "an assembly accession", "GCA_000001405.29")
    _check(annotation, ANNOTATION, "an annotation date", "2026_04")
    return f"{organisms_root()}/{'/'.join(ACCESSION.fullmatch(assembly).groups())}/{provider}/{annotation}"


def _local(assembly, provider, annotation):
    return cache_root() / "ensemblorganisms" / assembly / provider / annotation


@cache
def _md5sums(url, local):
    sums = {}
    for line in fetch(f"{url}/md5sum.txt", local / "md5sum.txt").read_text().splitlines():
        checksum, name = line.split()
        sums[name] = checksum
    return sums


def _convert(url, local, name, path, write):
    """Download `name`, check it against md5sum.txt and let `write(raw, path)` write the tables to `path`."""
    if all(target.exists() for target in path.values()):
        logger.info("Using cached %s", url)
        return
    raw = download(f"{url}/{name}", local, _md5sums(url, local)[name], md5, suffix=f"-{name}")
    try:
        logger.info("Converting %s", name)
        write(raw, path)
    finally:
        raw.unlink()


def _tables(read):
    def write(raw, path):
        for kind, table in read(raw).items():
            part = temporary(path[kind].parent, ".parquet")
            pq.write_table(table, part, row_group_size=ROW_GROUP)
            part.replace(path[kind])

    return write


def _read(path, attrs, filters=None):
    frame = pq.read_table(path, filters=filters).to_pandas(types_mapper={pa.int64(): pd.Int64Dtype()}.get)
    frame.attrs = attrs
    return frame


def _attributes(column):
    return [dict(item.split("=", 1) for item in value.split(";")) for value in column.to_pylist()]


def _text(attributes, key):
    return unquote(attributes[key]) if key in attributes else None


def _read_gff(path):
    reader = csv.open_csv(
        path,
        read_options=csv.ReadOptions(column_names=GFF_COLUMNS),
        parse_options=csv.ParseOptions(
            delimiter="\t",
            quote_char=False,
            invalid_row_handler=lambda row: "skip" if row.text.startswith("#") else "error",
        ),
        convert_options=csv.ConvertOptions(
            column_types={"seqid": pa.string(), "start": pa.int64(), "end": pa.int64()},
            include_columns=["seqid", "source", "start", "end", "strand", "attributes"],
        ),
    )
    table = pa.Table.from_batches(
        [
            batch.filter(
                pc.or_(
                    pc.starts_with(batch["attributes"], "ID=gene:"),
                    pc.starts_with(batch["attributes"], "ID=transcript:"),
                )
            )
            for batch in reader
        ],
        reader.schema,
    )
    genes = table.filter(pc.starts_with(table["attributes"], "ID=gene:"))
    transcripts = table.filter(pc.starts_with(table["attributes"], "ID=transcript:"))

    parsed = _attributes(genes["attributes"])
    gene_ids = [attributes["gene_id"] for attributes in parsed]
    gene_versions = [int(attributes["version"]) for attributes in parsed]
    version_of = dict(zip(gene_ids, gene_versions, strict=True))
    gene_table = pa.table(
        {
            "ensembl_gene_id": gene_ids,
            "gene_version": pa.array(gene_versions, pa.int64()),
            "ensembl_gene_id_version": [f"{gene}.{version_of[gene]}" for gene in gene_ids],
            "external_gene_name": [_text(attributes, "Name") for attributes in parsed],
            "gene_biotype": [attributes["biotype"] for attributes in parsed],
            "description": [_text(attributes, "description") for attributes in parsed],
            "chromosome_name": genes["seqid"],
            "start_position": genes["start"],
            "end_position": genes["end"],
            "strand": pa.array([STRANDS[strand] for strand in genes["strand"].to_pylist()], pa.int64()),
            "source": genes["source"],
        }
    )

    parsed = _attributes(transcripts["attributes"])
    transcript_ids = [attributes["transcript_id"] for attributes in parsed]
    transcript_versions = [int(attributes["version"]) for attributes in parsed]
    parents = [attributes["Parent"].removeprefix("gene:") for attributes in parsed]
    transcript_table = pa.table(
        {
            "ensembl_transcript_id": transcript_ids,
            "transcript_version": pa.array(transcript_versions, pa.int64()),
            "ensembl_transcript_id_version": [
                f"{transcript}.{version}"
                for transcript, version in zip(transcript_ids, transcript_versions, strict=True)
            ],
            "ensembl_gene_id": parents,
            "ensembl_gene_id_version": [f"{gene}.{version_of[gene]}" for gene in parents],
            "external_transcript_name": [_text(attributes, "Name") for attributes in parsed],
            "transcript_biotype": [attributes["biotype"] for attributes in parsed],
            "chromosome_name": transcripts["seqid"],
            "transcript_start": transcripts["start"],
            "transcript_end": transcripts["end"],
            "strand": pa.array([STRANDS[strand] for strand in transcripts["strand"].to_pylist()], pa.int64()),
        }
    )
    return {"genes": gene_table, "transcripts": transcript_table}


def _blank_to_null(column):
    return pc.if_else(pc.equal(column, ""), pa.scalar(None, pa.string()), column)


def _xref_batch(batch):
    columns = {name: _blank_to_null(batch[name]) for name in batch.schema.names}
    for name in ["ensembl_identity", "xref_identity"]:
        columns[name] = columns[name].cast(pa.float64())
    protein, transcript = columns["protein_stable_id"], columns["transcript_stable_id"]
    columns["level"] = pc.if_else(
        pc.is_valid(protein), "protein", pc.if_else(pc.is_valid(transcript), "transcript", "gene")
    )
    return pa.table({new: columns[old] for old, new in XREF_COLUMNS.items()})


def _write_xrefs(raw, path):
    """Write the xref table grouped by `db_name`, so reads of a few databases skip the other row groups.

    Batches are first split into one file per database, then appended database by database, so
    memory is bounded by the largest database rather than the whole table.
    """
    path["xrefs"].parent.mkdir(parents=True, exist_ok=True)
    reader = csv.open_csv(
        raw,
        read_options=csv.ReadOptions(block_size=16 << 20),
        parse_options=csv.ParseOptions(delimiter="\t", quote_char=False),
        convert_options=csv.ConvertOptions(
            column_types={name: pa.string() for name in XREF_COLUMNS if name != "level"}
        ),
    )
    with reader, tempfile.TemporaryDirectory(dir=path["xrefs"].parent) as scratch:
        schema = _xref_batch(pa.Table.from_batches([], reader.schema)).schema
        writers = {}
        with ExitStack() as stack:
            for batch in reader:
                table = _xref_batch(batch)
                for database in pc.unique(table["db_name"]).to_pylist():
                    if database is None:
                        raise ValueError(f"{raw.name} has a row without db_name.")
                    if database not in writers:
                        writers[database] = stack.enter_context(
                            pq.ParquetWriter(Path(scratch) / f"{len(writers)}.parquet", schema)
                        )
                    writers[database].write_table(table.filter(pc.equal(table["db_name"], database)))
        part = temporary(path["xrefs"].parent, ".parquet")
        try:
            with pq.ParquetWriter(part, schema) as out:
                for database in sorted(writers):
                    out.write_table(pq.read_table(writers[database].where), row_group_size=ROW_GROUP)
            part.replace(path["xrefs"])
        finally:
            part.unlink(missing_ok=True)


def _read_homology(path):
    table = csv.read_csv(path, parse_options=csv.ParseOptions(delimiter="\t", quote_char=False))
    names = [*HOMOLOGY_COLUMNS.values(), "query_assembly_name"]
    columns = [table[name] for name in [*HOMOLOGY_COLUMNS, "query_assembly"]]
    columns = [_blank_to_null(column) if pa.types.is_string(column.type) else column for column in columns]
    return {"homologies": pa.table(dict(zip(names, columns, strict=True)))}


def _geneset(assembly, provider, annotation, include_alt):
    url = f"{_genome_url(assembly, provider, annotation)}/geneset"
    local = _local(assembly, provider, annotation)
    sums = _md5sums(url, local / "geneset")
    name = "genes.gff3.gz"
    if include_alt:
        if "genes-including_alt.gff3.gz" in sums:
            name = "genes-including_alt.gff3.gz"
        else:
            logger.info("%s publishes no genes-including_alt.gff3.gz; using %s", url, name)
    directory = local / f"tables-v{TABLE_FORMAT}" / name.removesuffix(".gff3.gz")
    path = {kind: directory / f"{kind}.parquet" for kind in ("genes", "transcripts")}
    _convert(url, local / "geneset", name, path, _tables(_read_gff))
    attrs = {
        "source": f"{url}/{name}",
        "md5": sums[name],
        "assembly": assembly,
        "provider": provider,
        "annotation": annotation,
        "include_alt": include_alt,
    }
    return path, attrs


def _selection(values, name):
    if values is None:
        return None
    values = [values] if isinstance(values, str) else list(values)
    if not values or any(not value.strip() for value in values):
        raise ValueError(f"{name} must not be empty; use None to apply no restriction.")
    return values


def _choose(values, name, available):
    if unknown := sorted(set(values) - set(available)):
        raise ValueError(f"Unknown {name} {unknown}; available: {sorted(available)}")
    return values


def genes(assembly, annotation, *, provider="ensembl", include_alt=True):
    """One row per gene of an annotation, from its GFF3 file.

    `include_alt` adds genes on alternative haplotypes and patches, which is the scope of BioMart
    and of `query()`; set it to False for the primary assembly only. Annotations published without
    a `genes-including_alt` file, such as mouse GRCm39 2026_04, have one gene set; `attrs["source"]`
    names the file used.
    """
    path, attrs = _geneset(assembly, provider, annotation, include_alt)
    return _read(path["genes"], attrs)


def transcripts(assembly, annotation, *, provider="ensembl", include_alt=True):
    """One row per transcript of an annotation, with its gene, from the same GFF3 file as `genes()`."""
    path, attrs = _geneset(assembly, provider, annotation, include_alt)
    return _read(path["transcripts"], attrs)


def xrefs(assembly, annotation, *, db=None, provider="ensembl", include_alt=True):
    """Cross-references of an annotation, one row per object and external record.

    `level` is the object a record is attached to: protein, transcript or gene. Rows are limited
    to the genes of `genes()` with the same `include_alt`; the number of rows left out, such as
    LRG records, is in `attrs["excluded_rows"]` after applying `db`. `db` takes full `db_name`
    values; use None for all databases, not an empty selection.
    """
    db = _selection(db, "db")
    url = f"{_genome_url(assembly, provider, annotation)}/geneset"
    local = _local(assembly, provider, annotation)
    path = {"xrefs": local / f"tables-v{TABLE_FORMAT}" / "xrefs.parquet"}
    _convert(url, local / "geneset", "xref.tsv.gz", path, _write_xrefs)
    filters = None
    if db is not None:
        filters = [("db_name", "in", db)]
    gene_path, attrs = _geneset(assembly, provider, annotation, include_alt)
    frame = _read(path["xrefs"], {}, filters)
    if db is not None and set(db) - set(frame["db_name"]):
        _choose(db, "db_name", pc.unique(pq.read_table(path["xrefs"], columns=["db_name"])[0]).to_pylist())
    inside = frame["ensembl_gene_id"].isin(
        pq.read_table(gene_path["genes"], columns=["ensembl_gene_id"])[0].to_pandas()
    )
    result = frame[inside].reset_index(drop=True)
    result.attrs = attrs | {
        "source": f"{url}/xref.tsv.gz",
        "md5": _md5sums(url, local / "geneset")["xref.tsv.gz"],
        "excluded_rows": int((~inside).sum()),
    }
    return result


def homologies(assembly, annotation, homology, *, ref_species=None, provider="ensembl"):
    """Homologies of an annotation's genes, from that species' own homology file.

    Each row links a gene of `assembly` to a gene of `ref_species`. The relation has a direction:
    the other species' file gives different pairs. `homology_type` is `homolog_rbbh` or
    `homolog_bbh` as published, and the percentages refer to the gene of `assembly`.
    Use `ref_species=None` for all reference species, not an empty selection.
    """
    ref_species = _selection(ref_species, "ref_species")
    _check(homology, HOMOLOGY, "a homology date", "2026_07_13")
    url = f"{_genome_url(assembly, provider, annotation)}/homology/{homology}"
    local = _local(assembly, provider, annotation)
    path = {"homologies": local / f"tables-v{TABLE_FORMAT}" / f"homologies-{homology}.parquet"}
    _convert(url, local / "homology" / homology, "homology.tsv.gz", path, _tables(_read_homology))
    filters = None
    if ref_species is not None:
        available = pc.unique(pq.read_table(path["homologies"], columns=["ref_species"])[0]).to_pylist()
        filters = [("ref_species", "in", _choose(ref_species, "ref_species", available))]
    frame = _read(path["homologies"], {}, filters)
    (query_assembly,) = frame["query_assembly_name"].unique()
    result = frame.drop(columns="query_assembly_name")
    result.attrs = {
        "source": f"{url}/homology.tsv.gz",
        "md5": _md5sums(url, local / "homology" / homology)["homology.tsv.gz"],
        "assembly": assembly,
        "assembly_name": query_assembly,
        "provider": provider,
        "annotation": annotation,
        "homology": homology,
    }
    return result


def _listing(url):
    with urllib.request.urlopen(f"{url}/") as response:
        return LISTING.findall(response.read().decode())


def annotations(assembly):
    """Providers, annotation dates and homology dates published for an assembly, read from the FTP site."""
    _check(assembly, ACCESSION, "an assembly accession", "GCA_000001405.29")
    base = f"{organisms_root()}/{'/'.join(ACCESSION.fullmatch(assembly).groups())}"
    rows = []
    for provider in _listing(base):
        for annotation in _listing(f"{base}/{provider}"):
            directory = f"{base}/{provider}/{annotation}"
            dates = _listing(f"{directory}/homology") if "homology" in _listing(directory) else []
            rows += [(provider, annotation, date) for date in dates or [None]]
    return pd.DataFrame(rows, columns=["provider", "annotation", "homology"])
