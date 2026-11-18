"""The query-name check: a library file that reads an alnbase query the run never declared stops
the script before it runs, naming the unknown and the declared queries.

The hit tables here carry an alnbase manifest in their parquet footer, as a real run's do, with
one query file declaring CG, TG, hic_end_first and hic_end_last.
"""

from __future__ import annotations

import json

import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from alnbase_agg import script as scriptlib
from alnbase_agg.script import ScriptError

QUERIES = """
[query.CG]
read = "C~"
refr = "CG"
[query.TG]
read = "T~"
refr = "CG"
[query.hic_end_first]
read = "_N"
refr = "~~"
[query.hic_end_last]
read = "N_"
refr = "~~"
"""


def hits(tmp_path, query_text=QUERIES):
    table = pa.table({
        "qname": ["r1", "r1"], "is_first_in_template": [True, True], "record_id": [0, 0],
        "name": ["hic_end_first", "hic_end_last"], "ref_name": ["chr1", "chr1"],
        "refr_pos": pa.array([100, 199], pa.int64()), "read_5p": pa.array([0, 99], pa.int64()),
        "read_3p": pa.array([99, 0], pa.int64()), "mapq": pa.array([60, 60], pa.uint8()),
        "is_reverse": [False, False], "strand": ["+", "+"],
    })
    doc = {"alnbase_version": "0.1.35", "format_version": "10", "coordinate_base": 0,
           "run_id": "t", "output": {"files": ["calls_0_0.parquet"]},
           "query_files": [{"path": "q.toml", "text": query_text}]}
    pq.write_table(table.replace_schema_metadata({"alnbase_manifest": json.dumps(doc)}),
                   tmp_path / "calls_0_0.parquet")
    (tmp_path / "calls.manifest.json").write_text(json.dumps(doc))
    return str(tmp_path / "calls_*_*.parquet")


SRC = """CREATE OR REPLACE VIEW src AS
SELECT *, ref_name AS contig, 'bulk' AS block, {'q': qname} AS read
FROM read_parquet(getvariable('hits'));
"""
MEASURES = """CREATE OR REPLACE VIEW measure (measure, name, category) AS VALUES
  ('mCG', '%s', 'methylated'), ('mCG', 'TG', 'unmethylated');
CREATE OR REPLACE VIEW relation (relation, measure, main, other) AS VALUES
  ('mCG', 'mCG', ['methylated'], ['unmethylated']);
.read lib/filters.sql
"""


def test_a_measure_naming_an_undeclared_query_stops_the_run(con, write, tmp_path):
    with pytest.raises(ScriptError, match=r"filters\.sql reads alnbase queries .* never declared: CG_typo\. "
                                          r"It declared: CG, TG, hic_end_first, hic_end_last"):
        scriptlib.run(con, write(SRC + MEASURES % "CG_typo"), values={"hits": hits(tmp_path)})


def test_declared_queries_pass(con, write, tmp_path):
    scriptlib.run(con, write(SRC + MEASURES % "CG" + ".read lib/hic_pairs.sql\n"),
                  values={"hits": hits(tmp_path)})
    assert con.execute("SELECT count(*) FROM hic_pairs").fetchone()[0] == 1


def test_contacts_need_the_pairs_preset(con, write, tmp_path):
    path = hits(tmp_path, query_text=QUERIES.split("[query.hic_end_first]")[0])
    with pytest.raises(ScriptError, match="never declared: hic_end_first, hic_end_last"):
        scriptlib.run(con, write(SRC + ".read lib/hic_pairs.sql\n"), values={"hits": path})


def test_a_chained_run_is_checked_too(tmp_path):
    from alnbase_agg.pipeline import Measure, Run
    mCG = Measure("mCG", methylated=["CG_typo"], unmethylated=["TG"])
    with pytest.raises(ScriptError, match="never declared: CG_typo"):
        Run(hits(tmp_path)).drop_reads(mCG.ratio.gt(0.5)).count_sites().run(show=None)


def test_no_manifest_means_no_check(con, write, tmp_path):
    """The same hit table with its manifest stripped: nothing to check against, so a measure
    naming an undeclared query is not refused (it simply matches no rows)."""
    path = hits(tmp_path)
    bare = pq.read_table(tmp_path / "calls_0_0.parquet").replace_schema_metadata(None)
    pq.write_table(bare, tmp_path / "bare.parquet")
    scriptlib.run(con, write(SRC + MEASURES % "CG_typo"), values={"hits": str(tmp_path / "bare.parquet")})
    assert con.execute("SELECT count(*) FROM read_relation").fetchone()[0] == 0
