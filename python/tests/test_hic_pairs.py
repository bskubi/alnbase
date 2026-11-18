"""Contacts from aligned ends: lib/hic_pairs.sql and formats/pairs.sql.

Each fragment below is built from alignment records written as (mate, contig, first, last,
strand, bases before, bases after, mapq), and turned into the two hit rows per record that
`query/extract/pairs.toml` produces: its leftmost and rightmost aligned base, with read_5p /
read_3p counted from the read as sequenced. The expected pairs are worked out by hand in each
test's docstring, with "outer" positions: a pair within a mate reports the far end of the
segment beyond the junction, strand flipped as if read from that end.
"""

from __future__ import annotations

import duckdb
import pytest

from alnbase_agg import script as scriptlib

# fragment -> [(mate, contig, first, last, strand, before, after, mapq)], 1-based inclusive
FRAGMENTS = {
    # One record per mate, far apart: one ordinary contact.
    "linear": [(1, "chr1", 101, 200, "+", 0, 0, 60),
               (2, "chr2", 5001, 5100, "-", 0, 0, 60)],
    # One fragment read from both ends: facing, 5' ends 249 bp apart.
    "unligated": [(1, "chr1", 101, 200, "+", 0, 0, 60),
                  (2, "chr1", 251, 350, "-", 0, 0, 60)],
    # Mate 2 unmapped: only placeholder rows.
    "lonely": [(1, "chr1", 101, 200, "+", 0, 0, 60),
               (2, None, None, None, None, None, None, 0)],
    # A multimapping mate 2 is masked.
    "multi": [(1, "chr1", 101, 200, "+", 0, 0, 60),
              (2, "chr2", 5001, 5100, "-", 0, 0, 0)],
    # Mate 1 crosses a junction into chr3; mate 2 reads that chr3 fragment from its other end.
    "merged": [(1, "chr1", 1001, 1100, "+", 0, 50, 60),
               (1, "chr3", 2001, 2050, "+", 100, 0, 60),
               (2, "chr3", 2401, 2500, "-", 0, 0, 60)],
    # The same, but mate 2 is far away on chr3: a real second contact.
    "walk": [(1, "chr1", 1001, 1100, "+", 0, 50, 60),
             (1, "chr3", 2001, 2050, "+", 100, 0, 60),
             (2, "chr3", 9001, 9100, "-", 0, 0, 60)],
    # Both mates read through the same junction (chr1 -> chr2): reported once.
    "shared": [(1, "chr1", 1001, 1100, "+", 0, 50, 60),
               (1, "chr2", 501, 550, "+", 100, 0, 60),
               (2, "chr2", 501, 600, "-", 0, 50, 60),
               (2, "chr1", 1051, 1100, "-", 100, 0, 60)],
    # Three segments on mate 2: both pairs within it are reported.
    "r2walk": [(1, "chr1", 101, 200, "+", 0, 0, 60),
               (2, "chr2", 5001, 5050, "-", 0, 100, 60),
               (2, "chr3", 7001, 7040, "+", 60, 50, 60),
               (2, "chr2", 9001, 9040, "-", 110, 0, 60)],
}


def hit_rows(fragment, records, cell="cellA"):
    """The two hit rows alnbase writes per mapped record, or one placeholder row."""
    rows = []
    for rec, (mate, contig, first, last, strand, before, after, mapq) in enumerate(records):
        record = f"{fragment}/{rec}"
        if contig is None:
            rows.append((fragment, mate == 1, record, None, None, None, None, None, mapq, None, cell))
            continue
        span = last - first + 1
        length = before + span + after
        # Leftmost and rightmost aligned bases; which read end each is depends on the strand.
        if strand == "+":
            left = (before, length - 1 - before)
            right = (before + span - 1, after)
        else:
            left = (before + span - 1, after)
            right = (before, length - 1 - before)
        for name, pos, (r5, r3) in (("hic_end_first", first, left), ("hic_end_last", last, right)):
            rows.append((fragment, mate == 1, record, name, contig, pos - 1, r5, r3, mapq, strand == "-",
                         cell))
    return rows


@pytest.fixture
def hits(tmp_path):
    def make(fragments, cells=None, name="hits", lengths=None):
        con = duckdb.connect()
        con.execute("""CREATE TABLE h (qname VARCHAR, is_first_in_template BOOLEAN, record_id VARCHAR,
            name VARCHAR, ref_name VARCHAR, refr_pos BIGINT, read_5p BIGINT, read_3p BIGINT,
            mapq UTINYINT, is_reverse BOOLEAN, XB VARCHAR, XL INTEGER)""")
        for f, recs in fragments.items():
            con.executemany("INSERT INTO h VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)",
                            [r + ((lengths or {}).get(f),) for r in hit_rows(f, recs, (cells or {}).get(f, "cellA"))])
        path = tmp_path / f"{name}.parquet"
        con.execute(f"COPY h TO '{path}' (FORMAT parquet)")
        return str(path)
    return make


SRC = """
CREATE OR REPLACE VIEW src AS
SELECT *, ref_name AS contig, XB AS block FROM read_parquet(getvariable('hits'));
.read lib/hic_pairs.sql
"""


def run(con, write, hits_path, **values):
    scriptlib.run(con, write(SRC), values={"hits": hits_path, **values})
    out = {}
    for r in con.execute("""SELECT fragment, walk_index, kind, chrom1, pos1, strand1, chrom2, pos2,
                                   strand2, pair_type, gap_bp, same_fragment
                            FROM hic_pairs ORDER BY fragment, walk_index""").fetchall():
        out.setdefault(r[0], []).append(r[1:])
    return out


@pytest.fixture
def all_pairs(con, write, hits):
    return run(con, write, hits(FRAGMENTS))


def test_linear_pair_reports_both_5_prime_ends(all_pairs):
    assert all_pairs["linear"] == [(1, "R1-2", "chr1", 101, "+", "chr2", 5100, "-", "UU", None, False)]


def test_one_fragment_read_from_both_ends_is_flagged_not_dropped(all_pairs):
    """Facing, 5' ends 101 and 350: 249 bp apart, within max_insert_size."""
    assert all_pairs["unligated"] == [(1, "R1-2", "chr1", 101, "+", "chr1", 350, "-", "UU", None, True)]


def test_unmapped_and_multimapping_sides_are_masked_and_keep_minus(all_pairs):
    assert all_pairs["lonely"] == [(1, "R1-2", "chr1", 101, "+", "!", 0, "-", "UN", None, False)]
    assert all_pairs["multi"] == [(1, "R1-2", "chr1", 101, "+", "!", 0, "-", "UM", None, False)]


def test_last_segments_that_are_one_fragment_merge(all_pairs):
    """chr3 2001-2050 (+, mate 1) and chr3 2401-2500 (-, mate 2) are one fragment: no R1-2
    pair, and the chr1-chr3 pair reports that fragment's far end as mate 2 saw it (2500)."""
    assert all_pairs["merged"] == [(1, "R1", "chr1", 1001, "+", "chr3", 2500, "-", "UU", 0, False)]


def test_a_walk_reports_each_adjacent_pair(all_pairs):
    """Without the merge the chr3 segment's own far end is used (2050), and the junction pair
    between the mates is reported from both 5' ends."""
    assert all_pairs["walk"] == [
        (1, "R1", "chr1", 1001, "+", "chr3", 2050, "-", "UU", 0, False),
        (2, "R1-2", "chr3", 2001, "+", "chr3", 9100, "-", "UU", None, False),
    ]


def test_a_junction_both_mates_read_is_reported_once(all_pairs):
    """Mate 1: chr1 1001-1100 then chr2 501-550. Mate 2 from the other end: chr2 501-600 then
    chr1 1051-1100. One pair, R1&2, with chr2's far end from mate 2 (600)."""
    assert all_pairs["shared"] == [(1, "R1&2", "chr1", 1001, "+", "chr2", 600, "-", "UU", 0, False)]


def test_every_pair_within_mate_2_is_reported(all_pairs):
    """Mate 2: chr2 5001-5050 (-), chr3 7001-7040 (+), chr2 9001-9040 (-), 5' to 3'. The walk is
    chr1 | chr2 9001-9040 | chr3 | chr2 5001-5050, so three pairs; pairtools would report only
    the pair nearest mate 2's 5' end. Within mate 2, each pair reports the ends facing away from
    its junction: the walk-earlier segment's 3' end (strand flipped), the other's 5' end."""
    assert all_pairs["r2walk"] == [
        (1, "R1-2", "chr1", 101, "+", "chr2", 9040, "-", "UU", None, False),
        (2, "R2", "chr2", 9001, "+", "chr3", 7001, "+", "UU", 10, False),
        (3, "R2", "chr3", 7040, "-", "chr2", 5050, "-", "UU", 10, False),
    ]


def test_each_side_reports_its_aligned_span(con, write, hits):
    """span1/span2: the read bases each side's record covers, clips excluded. walk: chr1
    1001-1100 (100) then chr3 2001-2050 (50) on mate 1; mate 2 chr3 9001-9100 (100). An
    unmapped side has none."""
    scriptlib.run(con, write(SRC), values={"hits": hits({k: FRAGMENTS[k] for k in ("walk", "lonely")})})
    got = con.execute("""SELECT fragment, walk_index, span1, span2 FROM hic_pairs
                         ORDER BY fragment, walk_index""").fetchall()
    assert got == [("lonely", 1, 100, None), ("walk", 1, 100, 50), ("walk", 2, 50, 100)]


def test_flipping_swaps_the_spans_with_their_sides(con, write, hits, tmp_path):
    """r2walk's third pair, chr3 7001-7040 (40 bp) with chr2 5001-5050 (50 bp), is flipped so
    chr2 comes first; its span goes with it."""
    fai = tmp_path / "g.fa.fai"
    fai.write_text("chr1\t10000\t6\t60\t61\nchr2\t20000\t0\t60\t61\nchr3\t30000\t0\t60\t61\n")
    scriptlib.run(con, write(SRC + """
CREATE OR REPLACE VIEW hic_selected AS SELECT * FROM hic_pairs;
.read lib/load_contigs.sql
.read lib/hic_flip.sql
"""), values={"hits": hits({"r2walk": FRAGMENTS["r2walk"]}), "fai": str(fai)})
    got = con.execute("""SELECT chrom1, span1, chrom2, span2 FROM hic_pairs_flipped
                         WHERE walk_index = 3""").fetchall()
    assert got == [("chr2", 50, "chr3", 40)]


def test_single_end(con, write, hits):
    """Single-end: no mate 2 and no junction pair between mates. A lone alignment is reported
    against an empty side."""
    path = hits({
        "se_walk": [(1, "chr1", 1001, 1100, "+", 0, 50, 60), (1, "chr2", 701, 750, "-", 100, 0, 60)],
        "se_one": [(1, "chr1", 101, 200, "+", 0, 0, 60)],
    })
    got = run(con, write, path, single_end=True)
    assert got["se_walk"] == [(1, "R1", "chr1", 1001, "+", "chr2", 701, "+", "UU", 0, False)]
    assert got["se_one"] == [(1, "R1", "chr1", 101, "+", "!", 0, "-", "UN", None, False)]


def test_expansion_adds_the_non_adjacent_pair(con, write, hits):
    scriptlib.run(con, write(SRC), values={"hits": hits({"r2walk": FRAGMENTS["r2walk"]})})
    got = con.execute("""SELECT walk_index, kind, chrom1, pos1, chrom2, pos2 FROM hic_pairs_expanded
                         ORDER BY walk_index, kind""").fetchall()
    assert len(got) == 6                      # 3 adjacent + 3 combinations
    assert (1, "E2_R1-2", "chr1", 101, "chr2", 5050) in got


def test_pairs_file_is_flipped_sorted_and_has_a_4dn_header(con, write, hits, tmp_path):
    fai = tmp_path / "g.fa.fai"
    fai.write_text("chr1\t10000\t6\t60\t61\nchr2\t20000\t0\t60\t61\nchr3\t30000\t0\t60\t61\n")
    out = tmp_path / "s.pairs"
    scriptlib.run(con, write(SRC + """
.read lib/load_contigs.sql
.read formats/pairs.sql
"""), values={"hits": hits({k: FRAGMENTS[k] for k in ("linear", "lonely", "r2walk")}),
              "fai": str(fai), "out": str(out)})
    lines = out.read_text().splitlines()
    assert lines[:5] == ["## pairs format v1.0.0", "#shape: upper triangle",
                         "#chromsize: chr1 10000", "#chromsize: chr2 20000", "#chromsize: chr3 30000"]
    rows = [l.split("\t") for l in lines if not l.startswith("#")]
    # The masked side comes first; then contig order and position.
    assert rows[0][:8] == ["lonely", "!", "0", "chr1", "101", "-", "+", "NU"]
    # r2walk's chr3-chr2 pair is flipped so chr2 (contig 2) comes before chr3.
    flipped = [r for r in rows if r[0] == "r2walk" and r[9] == "R2" and r[8] == "3"][0]
    assert flipped[1:8] == ["chr2", "5050", "chr3", "7040", "-", "-", "UU"]
    keys = [(r[1], int(r[2]), r[3], int(r[4])) for r in rows if r[1] != "!"]
    order = {"chr1": 1, "chr2": 2, "chr3": 3}
    assert keys == sorted(keys, key=lambda k: (order[k[0]], order[k[2]], k[1], k[3]))


FAI = "chr1\t10000\t6\t60\t61\nchr2\t20000\t0\t60\t61\nchr3\t30000\t0\t60\t61\n"
CELLS = {"linear": "cellA", "walk": "cellA", "r2walk": "cellB", "lonely": "cellB", "unligated": "cellB"}


@pytest.fixture
def fai(tmp_path):
    path = tmp_path / "g.fa.fai"
    path.write_text(FAI)
    return str(path)


def test_pair_types_and_drop_same_fragment_narrow_what_is_written(con, write, hits, fai, tmp_path):
    out = tmp_path / "s.pairs"
    scriptlib.run(con, write(SRC + ".read lib/load_contigs.sql\n.read formats/pairs.sql\n"),
                  values={"hits": hits({k: FRAGMENTS[k] for k in ("linear", "lonely", "unligated")}),
                          "fai": fai, "out": str(out), "pair_types": ["UU"], "drop_same_fragment": True})
    rows = [l.split("\t")[0] for l in out.read_text().splitlines() if not l.startswith("#")]
    assert rows == ["linear"]


def scool_cells(path):
    import cooler
    return {c.split("/")[-1]: cooler.Cooler(f"{path}::{c}").pixels(join=True)[:]
            for c in cooler.fileops.list_scool_cells(str(path))}


def test_scool_has_one_cell_per_block_and_counts_mapped_pairs(con, write, hits, fai, tmp_path):
    """Bins of 1 kb over chr1 (10 bins), chr2 (20), chr3 (30). cellA: linear (chr1:101 x
    chr2:5100) and walk (chr1:1001 x chr3:2050, chr3:2001 x chr3:9100). cellB: r2walk's three
    pairs; lonely and unligated are dropped by the selection."""
    pytest.importorskip("cooler")
    out = tmp_path / "s.scool"
    scriptlib.run(con, write(SRC + """
.read lib/load_contigs.sql
.read formats/scool.sql
.python formats/scool.py
"""), values={"hits": hits({k: FRAGMENTS[k] for k in CELLS}, CELLS), "fai": fai, "out": str(out),
              "resolution": 1000, "pair_types": ["UU"], "drop_same_fragment": True})
    cells = scool_cells(out)
    assert sorted(cells) == ["cellA", "cellB"]
    a = cells["cellA"]
    got = sorted(zip(a.chrom1, a.start1, a.chrom2, a.start2, a["count"]))
    assert got == [("chr1", 0, "chr2", 5000, 1), ("chr1", 1000, "chr3", 2000, 1),
                   ("chr3", 2000, "chr3", 9000, 1)]
    assert cells["cellB"]["count"].sum() == 3


def test_merged_scool_equals_one_written_at_once(con, write, hits, fai, tmp_path):
    pytest.importorskip("cooler")
    from alnbase_agg.scool import merge
    body = SRC + ".read lib/load_contigs.sql\n.read formats/scool.sql\n.python formats/scool.py\n"
    values = {"fai": fai, "resolution": 1000, "pair_types": ["UU"]}
    frags = {k: FRAGMENTS[k] for k in CELLS}
    scriptlib.run(con, write(body), values={**values, "hits": hits(frags, CELLS), "out": str(tmp_path / "all.scool")})
    for cell in ("cellA", "cellB"):
        part = {k: v for k, v in frags.items() if CELLS[k] == cell}
        c = duckdb.connect()
        scriptlib.run(c, write(body), values={**values, "hits": hits(part, CELLS, name=cell),
                                              "out": str(tmp_path / f"{cell}.scool")})
    # A partition with no cells still writes a file; merging it adds nothing.
    scriptlib.run(duckdb.connect(), write(body), values={**values, "pair_types": ["NN"],
                  "hits": hits(frags, CELLS), "out": str(tmp_path / "empty.scool")})
    assert merge([tmp_path / "cellA.scool", tmp_path / "empty.scool", tmp_path / "cellB.scool"],
                 tmp_path / "merged.scool") == 2
    once, merged = scool_cells(tmp_path / "all.scool"), scool_cells(tmp_path / "merged.scool")
    assert sorted(once) == sorted(merged)
    for cell in once:
        assert once[cell].equals(merged[cell])


def test_chained_run_reads_the_library_through_methods(hits, fai, tmp_path):
    """run.hic_pairs(...) and run.pairs(...) are library files; a hit-level where() does not
    remove the alignment ends."""
    from alnbase_agg.pipeline import Run
    out = tmp_path / "chained.pairs"
    run = (Run(hits({k: FRAGMENTS[k] for k in ("linear", "walk")}), block="XB", fai=fai)
           .where("mapq >= 30", "read_5p >= 10")
           .hic_pairs(min_mapq=30)
           .pairs(out=str(out), pair_types=["UU"]))
    run.run(show=None)
    rows = [l.split("\t")[:3] for l in out.read_text().splitlines() if not l.startswith("#")]
    assert [r[0] for r in rows] == ["linear", "walk", "walk"]
    assert "OR name IS NULL" in run.sql()


def test_overlap_fragment_length_flags_a_pair_whose_mate_overlap_removed(con, write, hits):
    """`alnbase overlap` dropped mate 2 (it lay inside mate 1) and wrote the fragment length, 95,
    on both records. With lib/hic_overlap.sql the remaining pair is flagged; without it, it looks
    like a pair with an unmapped mate."""
    path = hits({"contained": FRAGMENTS["lonely"]}, lengths={"contained": 95})
    scriptlib.run(con, write(SRC.replace(".read lib/hic_pairs.sql",
                                         ".read lib/hic_overlap.sql\n.read lib/hic_pairs.sql")),
                  values={"hits": path})
    assert con.execute("SELECT pair_type, same_fragment, fragment_length FROM hic_pairs").fetchall() == [
        ("UN", True, 95)]
    other = duckdb.connect()
    scriptlib.run(other, write(SRC), values={"hits": path})
    assert other.execute("SELECT pair_type, same_fragment, fragment_length FROM hic_pairs").fetchall() == [
        ("UN", False, None)]
