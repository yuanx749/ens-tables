import logging
import os
import shutil
import tempfile
import urllib.request
from pathlib import Path

logger = logging.getLogger("ens_tables")


class ChecksumError(Exception):
    pass


def ftp_root():
    return os.environ.get("ENS_TABLES_FTP", "https://ftp.ensembl.org/pub").rstrip("/")


def cache_root():
    if path := os.environ.get("ENS_TABLES_CACHE"):
        return Path(path)
    return Path(os.environ.get("XDG_CACHE_HOME", Path.home() / ".cache")) / "ens-tables"


def bsd_sum(path):
    """Checksum and 1 KiB block count, as printed by BSD `sum` and Ensembl's CHECKSUMS files."""
    checksum = 0
    size = 0
    with open(path, "rb") as stream:
        while chunk := stream.read(1 << 20):
            size += len(chunk)
            for byte in chunk:
                checksum = ((checksum >> 1) | ((checksum & 1) << 15)) + byte & 0xFFFF
    return checksum, -(-size // 1024)


def temporary(directory, suffix=""):
    """A new empty file in `directory`, so concurrent processes never write to the same path."""
    directory.mkdir(parents=True, exist_ok=True)
    descriptor, name = tempfile.mkstemp(dir=directory, prefix=".", suffix=suffix)
    os.close(descriptor)
    return Path(name)


def download(url, directory, expected_sum=None, suffix=""):
    """Download `url` to a new temporary file in `directory`, verified against a BSD checksum."""
    path = temporary(directory, suffix)
    logger.info("Downloading %s", url)
    try:
        with urllib.request.urlopen(url) as response, path.open("wb") as out:
            shutil.copyfileobj(response, out, 1 << 20)
        if expected_sum is not None and (actual := bsd_sum(path)) != expected_sum:
            raise ChecksumError(f"{url}: expected checksum {expected_sum}, got {actual}")
    except BaseException:
        path.unlink()
        raise
    return path


def fetch(url, dest, expected_sum=None):
    if not dest.exists():
        download(url, dest.parent, expected_sum).replace(dest)
    return dest
