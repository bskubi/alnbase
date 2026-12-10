"""Where a run's tables live: in a database file, so DuckDB can move them to disk.

    con = alnbase_agg.connect()                  # a new file in .tmp, removed at exit
    con = alnbase_agg.connect(temp_dir="/scratch/me")

A table in DuckDB's in-memory database counts against the memory limit and is
not spilled. The site tables the formats build (lib/store_sites.sql) are about
as large as the hits in single-cell data, so in memory they ran a large run out
of memory where the same work in a file finished. `alnbase-agg run` uses this
unless it is given `--db`.
"""

from __future__ import annotations

import atexit
import os
import tempfile
from contextlib import contextmanager
from pathlib import Path

import duckdb


def connect(path: str | Path | None = None, temp_dir: str | Path | None = None):
    """A DuckDB connection backed by a file.

    `path` is the database file; None makes a new one in `temp_dir` and removes
    it when the process exits. `temp_dir` is where DuckDB spills, `.tmp` in the
    working directory by default, as for an in-memory database.
    """
    con, made = _open(path, temp_dir)
    if made is not None:
        atexit.register(_remove, made)
    return con


@contextmanager
def session(path: str | Path | None = None, temp_dir: str | Path | None = None):
    """`connect`, closed and its file removed when the block ends. What `run` uses."""
    con, made = _open(path, temp_dir)
    try:
        yield con
    finally:
        con.close()
        if made is not None:
            _remove(made)


def _open(path, temp_dir):
    """The connection, and the path of the file it made (None for a given `path`)."""
    directory = Path(temp_dir) if temp_dir is not None else Path(".tmp")
    made = None
    if path is None:
        directory.mkdir(parents=True, exist_ok=True)
        fd, made = tempfile.mkstemp(prefix="alnbase-agg-", suffix=".duckdb", dir=directory)
        os.close(fd)
        os.unlink(made)  # DuckDB refuses an existing empty file
        path = made
    try:
        # The newest storage format: the default, for files older DuckDBs can
        # read, refuses typed macro parameters.
        con = duckdb.connect(str(path), config={"storage_compatibility_version": "latest"})
    except duckdb.Error:
        con = duckdb.connect(str(path))
    if made is not None or temp_dir is not None:
        con.execute("SET temp_directory = ?", [str(directory)])
    return con, made


def _remove(name: str) -> None:
    for suffix in ("", ".wal"):
        try:
            os.unlink(name + suffix)
        except FileNotFoundError:
            pass
