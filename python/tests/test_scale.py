"""A single-cell-sized run under a memory limit smaller than its hits. Opt-in: slow.

    ALNBASE_AGG_SCALE=1 pytest tests/test_scale.py      # about 10 minutes, 3 GB of disk

200 million synthetic calls, 2,000 cells, about one site per call: what a large
single-cell methylation run looks like to the formats. Before lib/store_sites.sql
the CH bedGraph ran out of memory here at 2 GB; the hits are 2.2 GB. Nothing
in the fast tests is large enough to see that.
"""

from __future__ import annotations

import os

import duckdb
import pytest

pytestmark = pytest.mark.skipif(
    not os.environ.get("ALNBASE_AGG_SCALE"), reason="slow: set ALNBASE_AGG_SCALE=1"
)

CALLS_PER_FILE = 12_500_000
FILES = 16

SCRIPT = """
CREATE OR REPLACE VIEW src AS
SELECT *, ref_name AS contig, {'qname': qname, 'mate': true} AS read, CB AS block
FROM read_parquet(getvariable('hits'));
CREATE OR REPLACE VIEW measure (measure, name, category) AS VALUES
  ('mCG', 'CpG_methylated', 'methylated'), ('mCG', 'CpG_unmethylated', 'unmethylated'),
  ('mCH', 'CHG_methylated', 'methylated'), ('mCH', 'CHG_unmethylated', 'unmethylated'),
  ('mCH', 'CHH_methylated', 'methylated'), ('mCH', 'CHH_unmethylated', 'unmethylated');
CREATE OR REPLACE VIEW relation (relation, measure, main, other) AS VALUES
  ('mCG', 'mCG', ['methylated'], ['unmethylated']),
  ('mCH', 'mCH', ['methylated'], ['unmethylated']);
.read lib/filters.sql
CREATE OR REPLACE VIEW resolved AS SELECT * FROM src;
.read lib/count_sites.sql
.read formats/bedgraph.sql
"""


@pytest.fixture(scope="module")
def big_hits(tmp_path_factory) -> str:
    """Reads of 25 calls, one context in 25 CG, positions spread over 19 contigs of 140 Mb."""
    directory = tmp_path_factory.mktemp("scale")
    con = duckdb.connect()
    for f in range(FILES):
        con.execute(f"""
        COPY (
          SELECT 'chr' || (1 + h % 19) AS ref_name,
                 CASE WHEN h % 2 = 0 THEN '+' ELSE '-' END AS strand,
                 'READ_' || (i // 25) AS qname,
                 'CELL:' || ((i // 25) % 2000) AS CB,
                 CASE WHEN h % 25 = 0 THEN (CASE WHEN h % 3 = 0 THEN 'CpG_unmethylated'
                                                 ELSE 'CpG_methylated' END)
                      WHEN h % 25 < 8 THEN (CASE WHEN h % 20 = 1 THEN 'CHG_methylated'
                                                 ELSE 'CHG_unmethylated' END)
                      ELSE (CASE WHEN h % 20 = 1 THEN 'CHH_methylated'
                                 ELSE 'CHH_unmethylated' END) END AS name,
                 ((h // 97) % 140000000)::BIGINT AS refr_pos
          FROM (SELECT i, hash(i * 7) AS h
                FROM range({f * CALLS_PER_FILE}, {(f + 1) * CALLS_PER_FILE}) t(i))
        ) TO '{directory}/hits_{f}.parquet'""")
    return str(directory / "hits_*.parquet")


def test_ch_bedgraph_finishes_under_a_limit_smaller_than_its_hits(big_hits, tmp_path):
    from click.testing import CliRunner

    from alnbase_agg.cli import main

    script = tmp_path / "run.sql"
    script.write_text(SCRIPT)
    out = tmp_path / "mCH.bedGraph"
    result = CliRunner().invoke(main, [
        "run", "-q", str(script), "-s", f"hits={big_hits}", "-s", "relation=mCH",
        "-s", f"out={out}", "--threads", "8", "--memory-limit", "2GB",
        "--temp-dir", str(tmp_path / "spill"),
    ])
    assert result.exit_code == 0, result.output
    expected = duckdb.connect().execute(
        f"SELECT count(DISTINCT (ref_name, refr_pos)) FROM read_parquet('{big_hits}') "
        "WHERE name LIKE 'CH%'"
    ).fetchone()[0]
    with open(out) as f:
        assert sum(1 for _ in f) == expected
