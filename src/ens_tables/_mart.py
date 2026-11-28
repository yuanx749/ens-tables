"""Offline BioMart queries over the table dumps Ensembl publishes for releases up to 116."""

import gzip
import re
import xml.etree.ElementTree as ET
from functools import cache

import pandas as pd
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.csv as csv
import pyarrow.parquet as pq

from ._cache import cache_root, download, fetch, ftp_root, logger, temporary

LAST_RELEASE = 116
TABLE_FORMAT = 1
CONFIG_FORMAT = 2
ESCAPES = {"0": "\0", "b": "\b", "n": "\n", "r": "\r", "t": "\t", "Z": "\x1a"}
ARROW_TYPES = dict.fromkeys(["tinyint", "smallint", "mediumint", "int", "bigint"], pa.int64()) | dict.fromkeys(
    ["float", "double", "decimal"], pa.float64()
)
COLUMN_SQL = re.compile(r"^\s+`(\w+)` (\w+)", re.M)
DUMP_TOKEN = re.compile(rb"\\.|\t|[^\\\t]+", re.S)
BOOLEAN_VALUES = {True: True, False: False, "only": True, "excluded": False}
QUALIFIERS = {"=", ">=", "<="}


def _url(release, name):
    return f"{ftp_root()}/release-{release}/mysql/ensembl_mart_{release}/{name}"


def _local(release):
    return cache_root() / f"release-{release}" / "mart"


def _unescape(text):
    return re.sub(r"\\(.)", lambda match: ESCAPES.get(match[1], match[1]), text, flags=re.S)


@cache
def _checksums(release):
    if not 1 <= release <= LAST_RELEASE:
        raise ValueError(f"BioMart table dumps exist for Ensembl releases up to {LAST_RELEASE}, not {release}.")
    if release == 89:
        raise ValueError("Release 89 publishes its BioMart dumps compressed a second time with bzip2; not supported.")
    name = "CHECKSUMS.gz" if release <= 82 else "CHECKSUMS"
    path = fetch(_url(release, name), _local(release) / name)
    text = gzip.decompress(path.read_bytes()).decode() if name.endswith(".gz") else path.read_text()
    checksums = {}
    for line in text.splitlines():
        checksum, blocks, name = line.split()
        checksums[name] = (int(checksum), int(blocks))
    return checksums


def _fetch(release, name):
    return fetch(_url(release, name), _local(release) / name, _checksums(release)[name])


@cache
def _sql(release):
    with gzip.open(_fetch(release, f"ensembl_mart_{release}.sql.gz"), "rt", encoding="utf-8") as stream:
        return stream.read()


def _columns(release, table):
    match = re.search(rf"CREATE TABLE `{table}` \((.*?)\n\) ENGINE", _sql(release), re.S)
    if match is None:
        raise ValueError(f"The release {release} schema has no table {table}.")
    return {name.lower(): sql_type for name, sql_type in COLUMN_SQL.findall(match[1])}


def _arrow_schema(columns):
    return pa.schema([(name, ARROW_TYPES.get(sql_type, pa.string())) for name, sql_type in columns.items()])


def _read_dump(path, columns):
    """Batches of a MySQL text dump with `\\N` as null and backslash escapes resolved."""
    schema = _arrow_schema(columns)
    reader = csv.open_csv(
        path,
        read_options=csv.ReadOptions(column_names=list(columns), block_size=8 << 20),
        parse_options=csv.ParseOptions(delimiter="\t", quote_char=False),
        convert_options=csv.ConvertOptions(
            column_types=schema,
            null_values=[r"\N"],
            strings_can_be_null=True,
        ),
    )
    for batch in reader:
        arrays = []
        for column in batch.columns:
            if pa.types.is_string(column.type) and pc.any(pc.match_substring(column, "\\")).as_py():
                column = pa.array(
                    [None if value is None else _unescape(value) for value in column.to_pylist()], pa.string()
                )
            arrays.append(column)
        yield pa.RecordBatch.from_arrays(arrays, schema=schema)


def _table_path(release, table):
    path = _local(release) / f"tables-v{TABLE_FORMAT}" / f"{table}.parquet"
    if path.exists():
        logger.info("Using cached %s", table)
    else:
        columns = _columns(release, table)
        name = f"{table}.txt.gz"
        raw = download(_url(release, name), path.parent, _checksums(release)[name], suffix=".txt.gz")
        try:
            logger.info("Converting %s", name)
            part = temporary(path.parent, ".parquet")
            with pq.ParquetWriter(part, _arrow_schema(columns)) as writer:
                for batch in _read_dump(raw, columns):
                    writer.write_batch(batch)
            part.replace(path)
        finally:
            raw.unlink()
    return path


def _load(release, table, keys, fields):
    columns = list(dict.fromkeys([*keys, *fields]))
    frame = pq.read_table(_table_path(release, table), columns=columns).to_pandas(
        types_mapper={pa.int64(): pd.Int64Dtype()}.get
    )
    return frame[keys].join(frame[list(fields)].add_prefix(f"{table}."))


@cache
def _datasets(release):
    name = "meta_conf__dataset__main"
    columns = _columns(release, name)
    batches = _read_dump(_fetch(release, f"{name}.txt.gz"), columns)
    return pa.Table.from_batches(list(batches), _arrow_schema(columns)).to_pandas()


def _dataset_xml(release, dataset):
    ids = _datasets(release).set_index("dataset")["dataset_id_key"]
    if dataset not in ids.index:
        raise ValueError(f"Unknown dataset {dataset!r} in release {release}; see ens_tables.datasets().")
    with gzip.open(_fetch(release, "meta_conf__xml__dm.txt.gz")) as stream:
        record = _record(stream, f"{ids[dataset]}\t".encode())
    if record is None:
        raise ValueError(f"No BioMart configuration for {dataset!r} in release {release}.")
    return _unescape(_fields(record)[1].decode("utf-8"))


def _record(stream, prefix):
    """The dump row starting with `prefix`; older dumps write an embedded newline as a backslash and a newline."""
    parts, at_start = None, True
    for line in stream:
        if at_start and line.startswith(prefix):
            parts = []
        if parts is not None:
            parts.append(line)
        body = line.removesuffix(b"\n")
        at_start = (len(body) - len(body.rstrip(b"\\"))) % 2 == 0
        if at_start and parts is not None:
            return b"".join(parts).removesuffix(b"\n")
    return None


def _fields(record):
    fields, parts = [], []
    for token in DUMP_TOKEN.findall(record):
        if token == b"\t":
            fields.append(b"".join(parts))
            parts = []
        else:
            parts.append(token)
    fields.append(b"".join(parts))
    return fields


def _spec(element):
    field = element.get("field")
    return {
        "display_name": element.get("displayName", ""),
        "table": element.get("tableConstraint"),
        "field": field and field.lower(),
        "key": element.get("key"),
    }


def _parse_config(xml):
    root = ET.fromstring(xml)
    attributes = {}
    pages = {}
    pointers = {}
    for index, page in enumerate(root.iter("AttributePage")):
        pages[page.get("internalName")] = names = []
        for element in page.iter("AttributeDescription"):
            names.append(element.get("internalName"))
            if element.get("pointerDataset") == root.get("dataset") and element.get("pointerAttribute"):
                pointers[element.get("internalName")] = element.get("pointerAttribute")
                names.append(element.get("pointerAttribute"))
            attributes.setdefault(
                element.get("internalName"),
                _spec(element)
                | {
                    "description": element.get("description", ""),
                    "page": page.get("internalName"),
                    "default": index == 0 and element.get("default") == "true",
                },
            )
    for name, target in pointers.items():
        if target in attributes:
            attributes[name] = attributes[target] | {key: attributes[name][key] for key in ("page", "default")}
    filters = {}
    for element in root.iter():
        if element.tag in {"FilterDescription", "Option"} and element.get("field") and element.get("tableConstraint"):
            filters.setdefault(
                element.get("internalName"),
                _spec(element)
                | {
                    "type": element.get("type", "").lower(),
                    "qualifier": element.get("qualifier"),
                    "filter_list": element.get("filterList"),
                },
            )
    return {
        "main_tables": [element.text for element in root.findall("MainTable")],
        "keys": [element.text for element in root.findall("Key")],
        "attributes": attributes,
        "pages": pages,
        "filters": filters,
    }


@cache
def _config(release, dataset):
    path = _local(release) / f"config-v{CONFIG_FORMAT}" / f"{dataset}.xml.gz"
    if not path.exists():
        xml = _dataset_xml(release, dataset)
        part = temporary(path.parent, ".xml.gz")
        with gzip.open(part, "wt", encoding="utf-8") as stream:
            stream.write(xml)
        part.replace(path)
    with gzip.open(path, "rt", encoding="utf-8") as stream:
        return _parse_config(stream.read())


def _available(spec, release):
    return bool(spec["field"]) and (spec["table"] == "main" or f"{spec['table']}.txt.gz" in _checksums(release))


def _filter_available(spec, release):
    return (
        _available(spec, release)
        and not spec["filter_list"]
        and (spec["type"] == "boolean" or spec["qualifier"] in QUALIFIERS)
    )


def _lookup(specs, name, kind, dataset, release):
    if name not in specs:
        raise KeyError(f"Unknown {kind} {name!r} for {dataset}; see ens_tables.{kind}s({dataset!r}).")
    spec = specs[name]
    if kind == "filter" and spec["filter_list"]:
        raise ValueError(
            f"The filter {name!r} combines the filters {spec['filter_list']} and is not supported; "
            "use those filters directly."
        )
    available = _filter_available if kind == "filter" else _available
    if not available(spec, release):
        raise ValueError(
            f"The {kind} {name!r} is computed by the BioMart server (for example sequences or links "
            "to other datasets) and is not available from the table dumps."
        )
    return spec


def _boolean(value, name):
    if value not in BOOLEAN_VALUES:
        raise ValueError(f"Boolean filter {name!r} takes True/'only' or False/'excluded', not {value!r}.")
    return BOOLEAN_VALUES[value]


def _mask(column, spec, value, name):
    if spec["type"] == "boolean":
        return column.notna() == _boolean(value, name)
    items = value.split(",") if isinstance(value, str) else value if isinstance(value, (list, tuple)) else [value]
    values = [str(item) for item in items if str(item).strip()]
    if not values:
        raise ValueError(f"Filter {name!r} has no value; leave the filter out to apply no restriction.")
    if spec["qualifier"] == "=":
        return column.astype("string").isin(values)
    if len(values) > 1:
        raise ValueError(f"Filter {name!r} takes one value, not {values}.")
    bound = int(values[0])
    return column >= bound if spec["qualifier"] == ">=" else column <= bound


def datasets(*, release=LAST_RELEASE):
    """BioMart datasets of an Ensembl release, with their assembly."""
    frame = _datasets(release)[["dataset", "display_name", "version"]]
    return frame.set_axis(["name", "display_name", "assembly"], axis=1)


def attributes(dataset, *, release=LAST_RELEASE):
    """Attributes of a BioMart dataset.

    `default` marks BioMart's default attributes; `available` is False for server-computed ones
    such as sequences.
    """
    specs = _config(release, dataset)["attributes"]
    return pd.DataFrame(
        [
            (name, spec["display_name"], spec["description"], spec["page"], spec["default"], _available(spec, release))
            for name, spec in specs.items()
        ],
        columns=["name", "display_name", "description", "page", "default", "available"],
    )


def filters(dataset, *, release=LAST_RELEASE):
    """Filters of a BioMart dataset; `available` is False for ones the table dumps cannot answer."""
    specs = _config(release, dataset)["filters"]
    return pd.DataFrame(
        [
            (name, spec["display_name"], spec["type"], spec["qualifier"], _filter_available(spec, release))
            for name, spec in specs.items()
        ],
        columns=["name", "display_name", "type", "qualifier", "available"],
    )


def query(dataset, attributes, filters=None, *, release=LAST_RELEASE, unique=True):
    """Answer a BioMart query from the release's table dumps.

    `attributes` and `filters` use BioMart's internal names, as listed by `attributes()` and
    `filters()`. Boolean filters take True/'only' or False/'excluded'; equality filters take a
    value, a list or a comma-separated string, while range filters take one value. Empty selections
    raise an error. `unique` drops duplicate rows, like BioMart's `uniqueRows`.
    """
    config = _config(release, dataset)
    attributes = list(attributes)
    filters = dict(filters or {})
    attribute_specs = [_lookup(config["attributes"], name, "attribute", dataset, release) for name in attributes]
    filter_specs = {name: _lookup(config["filters"], name, "filter", dataset, release) for name in filters}
    if not any(set(attributes) <= set(names) for names in config["pages"].values()):
        raise ValueError(
            f"Attributes {attributes} span several attribute pages, which BioMart does not allow. "
            "Query each page separately and merge the results."
        )
    specs = [*attribute_specs, *filter_specs.values()]
    level = max(config["keys"].index(spec["key"]) for spec in specs)
    main = config["main_tables"][level]

    def table_of(spec):
        return main if spec["table"] == "main" else spec["table"]

    fields = {}
    for spec in specs:
        fields.setdefault(table_of(spec), set()).add(spec["field"])

    frame = _load(release, main, config["keys"][: level + 1], fields.pop(main, set()))
    for name, value in filters.items():
        spec = filter_specs[name]
        if table_of(spec) == main:
            frame = frame[_mask(frame[f"{main}.{spec['field']}"], spec, value, name)]

    for table, table_fields in fields.items():
        (key,) = {spec["key"] for spec in specs if table_of(spec) == table}
        rows = _load(release, table, [key], table_fields)
        for name, value in filters.items():
            spec = filter_specs[name]
            if table_of(spec) != table:
                continue
            column = rows[f"{table}.{spec['field']}"]
            if spec["type"] == "boolean":
                frame = frame[frame[key].isin(rows.loc[column.notna(), key]) == _boolean(value, name)]
            else:
                rows = rows[_mask(column, spec, value, name)]
                frame = frame[frame[key].isin(rows[key])]
        columns = list(dict.fromkeys(f"{table}.{spec['field']}" for spec in attribute_specs if table_of(spec) == table))
        if columns:
            frame = frame.merge(rows[[key, *columns]], on=key, how="left")

    result = frame[[f"{table_of(spec)}.{spec['field']}" for spec in attribute_specs]].set_axis(attributes, axis=1)
    if unique:
        result = result.drop_duplicates()
    result = result.reset_index(drop=True)
    result.attrs = {"source": _url(release, ""), "release": release, "dataset": dataset}
    return result
