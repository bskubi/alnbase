-- alnbase-agg: use `alnbase overlap`'s fragment length in contact calling.
--
--     .read lib/hic_overlap.sql
--     .read lib/hic_pairs.sql
--
-- Read before lib/hic_pairs.sql, on hits from a BAM that went through `alnbase overlap` and
-- were extracted with `-F ...,XL:i` (the length tag, if --length-tag changed it, renamed to XL
-- in `src`).
--
-- `alnbase overlap` keeps the stretch both mates read on one mate and soft-clips the other's
-- copy. A mate lying entirely inside the other is, by default (`--contained flag`), kept as
-- aligned with the QC-fail flag and an `oD` tag: lib/hic_pairs.sql reads it like any other
-- record, so contacts are the same as without the overlap step, and this file adds only the
-- `fragment_length` column. Those records duplicate their mate's bases: a methylation count in
-- the same run leaves them out with `WHERE NOT is_qc_fail` on its measurement hits (extract
-- `-F is_qc_fail`). Filtering them upstream (`samtools view -F 0x200`) would also remove them
-- from the contacts.
--
-- Under `--contained unmap` that mate's record is written as unmapped instead, and the read
-- pair looks like one with an unmapped mate. The fragment length (XL, on both mates' records)
-- is then the evidence that the two mates read one fragment, so lib/hic_pairs.sql flags that
-- R1-2 pair same_fragment. Pairs whose mates both kept an alignment are judged by their
-- positions as usual: a mate that lost only its overlapping piece can still end in a genuine
-- junction.

CREATE OR REPLACE VIEW hic_fragment_length AS
SELECT qname AS fragment, max(XL) AS fragment_length
FROM src WHERE XL IS NOT NULL
GROUP BY qname;
