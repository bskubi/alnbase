"""Write a view to a tab-separated file sorted by contig and position, a contig at a time.

Run by a format's SQL (formats/bedgraph.sql):

    SET VARIABLE by_contig = 'bedgraph_rows';   -- the view to write
    .python lib/write_by_contig.py              -- to the path in `out`

The view has `contig` and `refr_pos` and reads `stored_sites`. Every column but
`refr_pos` is written, in the view's order, without a header. The file is the
one `COPY (SELECT ... ORDER BY contig, refr_pos)` writes. Sorted in one query,
single-cell data spilled about six times the size of its hit tables to disk;
sorted a contig at a time, a sort holds one contig.
"""

import os
import shutil

view = var("by_contig")
out = var("out")
if view is None or out is None:
    raise ValueError("lib/write_by_contig.py needs `by_contig` (a view) and `out` (a path)")

# In the order ORDER BY contig gives, with a missing contig last. Read from the
# stored table: asking the view would count every position to list the contigs.
contigs = [row[0] for row in con.execute(
    "SELECT DISTINCT contig FROM stored_sites ORDER BY contig NULLS LAST").fetchall()]

part = f"{out}.part"
with open(out, "wb") as whole:
    for contig in contigs:
        con.execute("SET VARIABLE by_contig_name = $name", {"name": contig})
        con.execute(f"""
            COPY (SELECT * EXCLUDE (refr_pos) FROM {view}
                  WHERE contig IS NOT DISTINCT FROM getvariable('by_contig_name')
                  ORDER BY refr_pos)
            TO '{part.replace("'", "''")}' (FORMAT csv, DELIMITER E'\\t', HEADER false)""")
        with open(part, "rb") as piece:
            shutil.copyfileobj(piece, whole)
con.execute("RESET VARIABLE by_contig_name")
if os.path.exists(part):
    os.remove(part)
