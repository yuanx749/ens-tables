"""Ensembl query adapters for pybiomart's `Server`, `Mart` and `Dataset`.

Queries are answered from Ensembl's BioMart table dumps instead of a BioMart server. The host
only selects the Ensembl release: the main and mirror sites mean release 116, the last one with
BioMart, and archive sites mean their own release. Pass `release=` for any other host.
"""

from collections import namedtuple
from io import StringIO
from urllib.parse import urlsplit

import pandas as pd

from . import _mart

Attribute = namedtuple("Attribute", ["name", "display_name", "description", "default"])
Filter = namedtuple("Filter", ["name", "type", "description"])

MART = "ENSEMBL_MART_ENSEMBL"
DEFAULT_HOST = "http://www.ensembl.org"
MAIN_HOSTS = {"ensembl.org", "www.ensembl.org", "useast.ensembl.org", "uswest.ensembl.org", "asia.ensembl.org"}
ARCHIVES = {
    "jun2026": 116,
    "sep2025": 115,
    "may2025": 114,
    "oct2024": 113,
    "may2024": 112,
    "jan2024": 111,
    "jul2023": 110,
    "feb2023": 109,
    "oct2022": 108,
    "jul2022": 107,
    "apr2022": 106,
    "dec2021": 105,
    "may2015": 80,
    "oct2014": 77,
    "feb2014": 75,
}
BOOLEAN_VALUES = {"included": True, "only": True, "excluded": False}


def release_of(host):
    """Ensembl release served by a BioMart host such as "www.ensembl.org" or "http://may2024.archive.ensembl.org"."""
    name = urlsplit(host if "//" in host else f"http://{host}").hostname
    archive, _, domain = name.partition(".")
    if name in MAIN_HOSTS:
        return _mart.LAST_RELEASE
    if domain == "archive.ensembl.org" and archive in ARCHIVES:
        return ARCHIVES[archive]
    raise ValueError(f"Cannot tell which Ensembl release {host!r} serves; pass release=N.")


class Server:
    def __init__(self, host=DEFAULT_HOST, path=None, port=None, use_cache=True, *, release=None):
        self.host = DEFAULT_HOST if host is None else host
        self.release = release_of(self.host) if release is None else release

    @property
    def marts(self):
        mart = Mart(
            MART, f"ensembl_mart_{self.release}", f"Ensembl Genes {self.release}", self.host, release=self.release
        )
        return {MART: mart}

    def __getitem__(self, name):
        return self.marts[name]

    def list_marts(self):
        return pd.DataFrame(
            [(mart.name, mart.display_name) for mart in self.marts.values()], columns=["name", "display_name"]
        )

    def __repr__(self):
        return f"<ens_tables.pybiomart.Server host={self.host!r}, release={self.release}>"


class Mart:
    def __init__(
        self,
        name,
        database_name,
        display_name,
        host=DEFAULT_HOST,
        path=None,
        port=None,
        use_cache=True,
        virtual_schema="default",
        extra_params=None,
        *,
        release=None,
    ):
        if name != MART:
            raise ValueError(f"Only the gene mart {MART!r} is supported, not {name!r}.")
        if virtual_schema != "default":
            raise ValueError(f"Only the 'default' virtual schema is supported, not {virtual_schema!r}.")
        self.name = name
        self.database_name = database_name
        self.display_name = display_name
        self.host = DEFAULT_HOST if host is None else host
        self.release = release_of(self.host) if release is None else release

    @property
    def datasets(self):
        return {
            row.name: Dataset(row.name, row.display_name, self.host, release=self.release)
            for row in _mart.datasets(release=self.release).itertuples()
        }

    def __getitem__(self, name):
        return self.datasets[name]

    def list_datasets(self):
        return _mart.datasets(release=self.release)[["name", "display_name"]]

    def __repr__(self):
        return f"<ens_tables.pybiomart.Mart name={self.name!r}, release={self.release}>"


class Dataset:
    def __init__(
        self,
        name,
        display_name="",
        host=DEFAULT_HOST,
        path=None,
        port=None,
        use_cache=True,
        virtual_schema="default",
        *,
        release=None,
    ):
        if virtual_schema != "default":
            raise ValueError(f"Only the 'default' virtual schema is supported, not {virtual_schema!r}.")
        self.name = name
        self.display_name = display_name
        self.host = DEFAULT_HOST if host is None else host
        self.release = release_of(self.host) if release is None else release

    @property
    def attributes(self):
        frame = _mart.attributes(self.name, release=self.release)
        return {
            row.name: Attribute(row.name, row.display_name, row.description, row.default) for row in frame.itertuples()
        }

    @property
    def filters(self):
        frame = _mart.filters(self.name, release=self.release)
        return {row.name: Filter(row.name, row.type, row.display_name) for row in frame.itertuples()}

    @property
    def default_attributes(self):
        return {name: attribute for name, attribute in self.attributes.items() if attribute.default}

    def list_attributes(self):
        return _mart.attributes(self.name, release=self.release)[["name", "display_name", "description"]]

    def list_filters(self):
        return _mart.filters(self.name, release=self.release)[["name", "type", "display_name"]].set_axis(
            ["name", "type", "description"], axis=1
        )

    def query(self, attributes=None, filters=None, only_unique=True, use_attr_names=False):
        """Same columns and types as pybiomart: display names unless `use_attr_names`, types inferred from text."""
        known = self.attributes
        attributes = list(self.default_attributes) if attributes is None else list(attributes)
        booleans = {name for name, spec in self.filters.items() if spec.type == "boolean"}
        filters = dict(filters or {})
        for name, value in filters.items():
            if name in booleans:
                if isinstance(value, str):
                    filters[name] = BOOLEAN_VALUES.get(value.lower(), value)
            else:
                filters[name] = ",".join(map(str, value)) if isinstance(value, (list, tuple)) else str(value)
        result = _mart.query(self.name, attributes, filters, release=self.release, unique=only_unique)
        if len(attributes) == 1:
            # BioMart emits blank lines for missing single-column values; read_csv skips them.
            column = result.iloc[:, 0]
            result = result[column.notna() & column.astype("string").str.strip().ne("")]
        text = result.to_csv(sep="\t", index=False, header=[known[name].display_name for name in attributes])
        frame = pd.read_csv(StringIO(text), sep="\t")
        if use_attr_names:
            frame = frame.rename(columns={known[name].display_name: name for name in attributes})
        frame.attrs = result.attrs
        return frame

    def __repr__(self):
        return f"<ens_tables.pybiomart.Dataset name={self.name!r}, release={self.release}>"
