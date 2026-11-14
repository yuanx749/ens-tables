from pathlib import Path

import pytest

from ens_tables import _mart, _organisms

DATA = Path(__file__).parent / "data"
FTP = DATA / "ftp"
ORGANISMS = DATA / "organisms"
CACHED = [_mart._checksums, _mart._schema, _mart._datasets, _mart._config, _organisms._md5sums]


def _use(monkeypatch, cache, **roots):
    for variable, root in roots.items():
        if root is None:
            monkeypatch.delenv(variable, raising=False)
        else:
            monkeypatch.setenv(variable, root)
    monkeypatch.setenv("ENS_TABLES_CACHE", str(cache))
    for function in CACHED:
        function.cache_clear()


@pytest.fixture(scope="session")
def fixture_cache(tmp_path_factory):
    return tmp_path_factory.mktemp("cache")


@pytest.fixture
def mart(monkeypatch, fixture_cache):
    _use(monkeypatch, fixture_cache, ENS_TABLES_FTP=FTP.as_uri())
    yield
    for function in CACHED:
        function.cache_clear()


@pytest.fixture
def organisms(monkeypatch, fixture_cache):
    _use(monkeypatch, fixture_cache, ENS_TABLES_ORGANISMS=ORGANISMS.as_uri())
    yield
    for function in CACHED:
        function.cache_clear()


@pytest.fixture
def ensembl_ftp(monkeypatch, tmp_path_factory):
    _use(monkeypatch, tmp_path_factory.mktemp("ensembl"), ENS_TABLES_FTP=None, ENS_TABLES_ORGANISMS=None)
    yield
    for function in CACHED:
        function.cache_clear()
