"""Formats written a piece at a time hold what one sort of every site would.

formats/bedgraph.sql writes a contig at a time and formats/amethyst_h5.py reads a
range of blocks at a time, so that no sort holds every site. The fixture in
conftest has too few contigs and blocks to show a piece boundary; this one has
five contigs, named so that their text order is not their reference order, and
sixty blocks of unequal size.
"""

from __future__ import annotations

import duckdb
import pytest

from alnbase_agg import script as scriptlib
from conftest import MEASURES, SRC

CONTIGS = ["chr1", "chr2", "chr10", "chrX", "chrM"]  # reference order

PIPELINE = SRC + MEASURES + """
.read lib/filters.sql
CREATE OR REPLACE VIEW resolved AS SELECT * FROM src;
.read lib/count_sites.sql
"""


@pytest.fixture(scope="module")
def many(tmp_path_factory):
    """(hits, fai): 30,000 calls over five contigs and sixty blocks."""
    folder = tmp_path_factory.mktemp("pieces")
    hits, fai = folder / "calls_0_0.parquet", folder / "genome.fa.fai"
    fai.write_text("".join(f"{c}\t100000\t6\t60\t61\n" for c in CONTIGS))
    duckdb.connect().execute(f"""
        COPY (
          SELECT 'r' || (i // 5) AS qname, true AS is_first_in_template,
                 -- block sizes from 1 to 60 shares, so the ranges are unequal
                 'cell' || lpad((floor(sqrt(hash(i // 5) % 3600)))::INT::VARCHAR, 2, '0') AS XB,
                 CASE hash(i, 1) % 4 WHEN 0 THEN 'CG' WHEN 1 THEN 'TG' WHEN 2 THEN 'CHH' ELSE 'THH' END AS name,
                 {CONTIGS!r}[1 + (hash(i, 2) % 5)::INT] AS ref_name,
                 (hash(i, 3) % 20000)::BIGINT AS refr_pos, '+' AS strand,
                 35 AS qual, 40 AS mapq, 20 AS read_5p, 20 AS read_3p
          FROM range(30000) t(i)
        ) TO '{hits}' (FORMAT parquet)""")
    return str(hits), str(fai)


def test_bedgraph_by_contig_is_the_whole_sort(write, many, tmp_path):
    hits, _ = many
    out = tmp_path / "s.bedGraph"
    con = duckdb.connect()
    scriptlib.run(
        con, write(PIPELINE + "SET VARIABLE relation = 'mCH';\n.read formats/bedgraph.sql\n"),
        values={"hits": hits, "out": str(out)},
    )
    want = con.execute("""
        SELECT contig, refr_pos::VARCHAR, (refr_pos + 1)::VARCHAR,
               printf('%.15g', 100.0 * sum(num) / sum(den))
        FROM site_relation WHERE relation = 'mCH'
        GROUP BY contig, refr_pos ORDER BY contig, refr_pos""").fetchall()
    got = [tuple(line.split("\t")) for line in out.read_text().splitlines()]
    assert len({row[0] for row in got}) == 5
    assert got == want
    assert not (tmp_path / "s.bedGraph.part").exists()


def test_amethyst_by_range_is_the_whole_sort(write, many, tmp_path):
    h5py = pytest.importorskip("h5py")
    pytest.importorskip("pyarrow")
    hits, fai = many
    out = tmp_path / "s.h5"
    con = duckdb.connect()
    scriptlib.run(
        con,
        write(PIPELINE + ".read lib/load_contigs.sql\n"
              "SET VARIABLE relation = 'mCH';\nSET VARIABLE context = 'CH';\n"
              ".read formats/amethyst_h5.sql\n.python formats/amethyst_h5.py\n"),
        values={"hits": hits, "out": str(out), "fai": fai},
    )
    # The view with no range set is the one sort of every site.
    want: dict = {}
    for block, chrom, pos, c, t in con.execute("SELECT block, chr, pos, c, t FROM amethyst").fetchall():
        want.setdefault(block, []).append((chrom.encode(), pos, c, t))
    assert len(want) > 40
    with h5py.File(out, "r") as h5:
        assert list(h5["CH"].keys()) == sorted(want)
        for block, rows in want.items():
            assert h5[f"CH/{block}/1"][:].tolist() == rows
        # Contigs in reference order within a block, not text order.
        first = [r[0].decode() for r in h5[f"CH/{sorted(want)[-1]}/1"][:]]
        assert list(dict.fromkeys(first)) == CONTIGS
