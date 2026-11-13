from pathlib import Path

import pytest

from ens_tables import _mart

FTP = Path(__file__).parent / "data" / "ftp"
CACHED = [_mart._checksums, _mart._schema, _mart._datasets, _mart._config]


def _use(monkeypatch, ftp, cache):
    if ftp is None:
        monkeypatch.delenv("ENS_TABLES_FTP", raising=False)
    else:
        monkeypatch.setenv("ENS_TABLES_FTP", ftp)
    monkeypatch.setenv("ENS_TABLES_CACHE", str(cache))
    for function in CACHED:
        function.cache_clear()


@pytest.fixture(scope="session")
def fixture_cache(tmp_path_factory):
    return tmp_path_factory.mktemp("cache")


@pytest.fixture
def mart(monkeypatch, fixture_cache):
    _use(monkeypatch, FTP.as_uri(), fixture_cache)
    yield
    for function in CACHED:
        function.cache_clear()


@pytest.fixture
def ensembl_ftp(monkeypatch, tmp_path_factory):
    _use(monkeypatch, None, tmp_path_factory.mktemp("ensembl"))
    yield
    for function in CACHED:
        function.cache_clear()
