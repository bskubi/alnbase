"""Fill `stored_sites` from `site_relation`, one contig at a time.

Run by lib/store_sites.sql, which says why. `store_relations` is the list of
relations to store; unset stores every relation.
"""

KEPT = """
INSERT INTO stored_sites
SELECT * FROM site_relation
WHERE (getvariable('store_relations') IS NULL
       OR list_contains(getvariable('store_relations'), relation))
  AND {contig}
"""

contigs = [row[0] for row in con.execute("SELECT DISTINCT contig FROM resolved").fetchall()]
for contig in sorted(c for c in contigs if c is not None):
    # An equality on the contig, so the hit tables are read with it as a filter.
    con.execute(KEPT.format(contig="contig = ?"), [contig])
if None in contigs:
    con.execute(KEPT.format(contig="contig IS NULL"))
