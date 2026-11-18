"""Single-cell cooler (`.scool`), one cell per block. The Python half.

Run by `.python formats/scool.py`, after `formats/scool.sql` has defined `hic_bins` and
`hic_pixels`. Two names are already in scope: `con`, the connection carrying every view the run
has defined, and `var`, which reads a session variable.

`cooler.create_scool` takes a dict of cell name -> pixels, but writes the cells one after
another, and a value may be anything iterable. So each value here is a generator that queries
its own cell only when cooler reaches it: only one cell's pixels are ever in memory, however many
cells the run has.

cooler splits a cell name on '/', so a block containing one is refused rather than silently
renamed.
"""

import cooler

out = var("out")
if not out:
    raise ValueError("formats/scool.py needs `out`")

bins = con.execute('SELECT chrom, start, "end" FROM hic_bins ORDER BY bin_id').df()
cells = [b for (b,) in con.execute("SELECT DISTINCT block FROM hic_pixels ORDER BY block").fetchall()]
bad = [c for c in cells if "/" in str(c)]
if bad:
    raise ValueError(f"block names containing '/' cannot be scool cell names: {bad[:5]}")


def cell_pixels(cell):
    yield con.execute(
        "SELECT bin1_id, bin2_id, count FROM hic_pixels WHERE block = ? ORDER BY bin1_id, bin2_id",
        [cell],
    ).df()


cooler.create_scool(out, bins, {str(c): cell_pixels(c) for c in cells}, ordered=True)
