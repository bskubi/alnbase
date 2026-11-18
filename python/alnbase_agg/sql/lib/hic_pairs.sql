-- alnbase-agg: Hi-C / 3C contacts (pairs) from the aligned ends of every record.
--
--     .read lib/hic_pairs.sql
--
-- QUERIES hic_end_first, hic_end_last
--
-- The hits come from `alnbase query --query-file query/extract/pairs.toml`, which marks the
-- first and last aligned base of every mapped record (queries hic_end_first, hic_end_last), run
-- with at least `-F qname,is_first_in_template,mapq,is_reverse` (ref_name is in the default
-- `core`).
--
-- WHAT YOUR SCRIPT OWES THIS FILE
--
--   src        the run's hit view, as for every other file here (a chained run defines it
--              from `Run(hits, block=...)`). This file reads, from the rows of the two queries
--              above and from the rows with a null `name` (records without hits, e.g.
--              unmapped, which put every read pair on the list):
--                qname, is_first_in_template, record_id, name, contig, refr_pos, read_5p,
--                read_3p, mapq, is_reverse, block
--              A hit-level filter in `src` must not remove those rows: a base-quality or
--              read-offset cut meant for methylation calls would delete alignment ends. A
--              chained run exempts them automatically; a hand-written `src` should add
--              `OR name IN ('hic_end_first', 'hic_end_last') OR name IS NULL` to its WHERE.
--
-- VARIABLES
--   min_mapq         a segment is unique at MAPQ >= this. Default 1.
--   max_insert_size  the largest distance between the outer ends of one fragment read from
--                    both ends. Default 500.
--   overlap_slack    bp tolerance when matching ends. Default 3.
--   single_end       true for single-end input: no mate, no junction pair. Default false.
--   pair_types, drop_same_fragment   narrow `hic_selected` (below).
--
-- WHAT THIS FILE GIVES BACK
--
--   hic_segment    one row per mapped record: its aligned span on the read and the genome.
--   hic_walk       one row per fragment: both mates' segment lists and the overlap found (a table).
--   hic_pairs      one row per contact (pair), unflipped: side 1 is the walk-earlier segment.
--   hic_pairs_expanded   every two segments of a walk (opt in).
--   hic_selected   what the formats write.
--
-- THE MODEL
--
-- Each mate's segments are its alignment records ordered from the read's 5' end. The molecule
-- is read as one walk: mate 1's segments 5'->3', then mate 2's reversed. Every adjacent pair on
-- the walk is reported, labelled by where it comes from:
--   R1    two consecutive segments of mate 1
--   R2    two consecutive segments of mate 2
--   R1-2  the last segment of mate 1 with the last segment of mate 2 (the junction between mates)
--   R1&2  a pair both mates read through: when mate 1's last c pairs equal mate 2's last c pairs
--         in reverse (ends within overlap_slack), those pairs are reported once, from mate 1.
-- If no pairs are shared but the two last segments are one fragment read from both ends (same
-- contig, opposite strands, facing, outer ends <= max_insert_size apart), they are one walk node:
-- no R1-2 pair, and the neighbouring pairs take that fragment's outer end from the other mate.
-- A read pair whose mates have one segment each is reported as its one R1-2 pair, flagged
-- same_fragment when it is one fragment, so unligated molecules can be counted and removed.
--
-- Positions follow "outer" reporting: a pair within a mate reports the segment ends that face
-- away from the junction between them, so both positions are fragment ends. Unmapped and
-- multimapping sides are '!' / 0 / '-' (type N / M) and are never strand-flipped.
--
-- EXTRA COLUMNS
--   gap_bp          read bases between the two segments of a pair within a mate (negative when
--                   the two alignments share read bases). NULL for R1-2.
--   span1/span2     read bases each side's alignment record covers: the read length less the
--                   bases before and after the alignment (clips included). NULL for an
--                   unmapped side. For filters on short pieces, such as a higher MAPQ for a
--                   short 5' piece before a ligation junction.
--   tail1_bp/2_bp   unaligned bases after each mate's last aligned base.
--   same_fragment   the two sides are one fragment read from both ends (see above).
--   fragment_length the fragment length `alnbase overlap` inferred (XL), with lib/hic_overlap.sql.
--
-- Deliberately unlike pairtools: no rescue step; no null segments for unaligned stretches
-- (gap_bp records them); no cap on pairs within mate 2; the same-fragment test has no lower
-- bound; masked sides keep strand '-'.

CREATE OR REPLACE MACRO hic_unique(s) AS s.mapped AND s.uniq;

-- One end of two pairs matching: both masked, or both unique on one contig in opposite strands.
CREATE OR REPLACE MACRO hic_ends_match(x, y) AS
  CASE WHEN NOT hic_unique(x) AND NOT hic_unique(y) THEN true
       WHEN hic_unique(x) <> hic_unique(y) THEN false
       ELSE x.contig = y.contig AND x.strand <> y.strand END;

-- Pair (l5, l3) on mate 1 and pair (r5, r3) on mate 2 are the same junction read twice.
CREATE OR REPLACE MACRO hic_pairs_match(l5, l3, r5, r3) AS
  hic_ends_match(l5, r3) AND hic_ends_match(l3, r5)
  AND abs(l5.pos3 - r3.pos5) <= coalesce(getvariable('overlap_slack'), 3)
  AND abs(l3.pos5 - r5.pos3) <= coalesce(getvariable('overlap_slack'), 3);

-- Two unique segments are one fragment read from both ends: facing, outer ends close.
CREATE OR REPLACE MACRO hic_same_fragment(a, b) AS
  hic_unique(a) AND hic_unique(b) AND a.contig = b.contig AND a.strand <> b.strand
  AND (CASE WHEN a.strand = '+' THEN b.pos5 - a.pos5 ELSE a.pos5 - b.pos5 END)
      BETWEEN -coalesce(getvariable('overlap_slack'), 3)
          AND coalesce(getvariable('max_insert_size'), 500) + coalesce(getvariable('overlap_slack'), 3);

-- The segment of a mate with nothing mapped.
CREATE OR REPLACE MACRO hic_empty() AS
  {'mapped': false, 'uniq': false, 'contig': '!', 'pos5': 0::BIGINT, 'pos3': 0::BIGINT,
   'strand': '-', 'mapq': 0::UTINYINT, 'd5': NULL::BIGINT, 'span': NULL::BIGINT};

CREATE OR REPLACE MACRO hic_type(s) AS
  CASE WHEN NOT s.mapped THEN 'N' WHEN NOT s.uniq THEN 'M' ELSE 'U' END;


-- Fragment lengths from `alnbase overlap`, if lib/hic_overlap.sql was read first; else none.
CREATE VIEW IF NOT EXISTS hic_fragment_length AS
SELECT NULL::VARCHAR AS fragment, NULL::BIGINT AS fragment_length WHERE false;


-- One row per mapped record. Positions are 1-based; a non-unique record is masked.
CREATE OR REPLACE VIEW hic_segment AS
WITH r AS (
  SELECT qname AS fragment, any_value(block) AS block,
         CASE WHEN coalesce(getvariable('single_end'), false) THEN 1
              WHEN any_value(is_first_in_template) THEN 1 ELSE 2 END AS mate,
         record_id AS record, any_value(contig) AS contig, any_value(mapq) AS mapq,
         any_value(is_reverse) AS is_reverse,
         min(read_5p) AS d5, min(read_3p) AS d3,
         any_value(read_5p + read_3p + 1) - min(read_5p) - min(read_3p) AS span,
         arg_min(refr_pos, read_5p) + 1 - coalesce(getvariable('coordinate_base'), 0) AS p5,
         arg_min(refr_pos, read_3p) + 1 - coalesce(getvariable('coordinate_base'), 0) AS p3,
         any_value(mapq) >= coalesce(getvariable('min_mapq'), 1) AS uniq
  FROM src WHERE name IN ('hic_end_first', 'hic_end_last')
  GROUP BY qname, record_id
)
SELECT fragment, block, mate, record, d5, d3, span,
       {'mapped': true, 'uniq': uniq,
        'contig': CASE WHEN uniq THEN contig ELSE '!' END,
        'pos5':   (CASE WHEN uniq THEN p5 ELSE 0 END)::BIGINT,
        'pos3':   (CASE WHEN uniq THEN p3 ELSE 0 END)::BIGINT,
        'strand': CASE WHEN NOT uniq THEN '-' WHEN is_reverse THEN '-' ELSE '+' END,
        'mapq': mapq::UTINYINT, 'd5': d5::BIGINT, 'span': span::BIGINT} AS seg
FROM r;


-- One row per fragment: each mate's segments, 5' to 3'. A paired mate with nothing mapped is
-- one empty segment; single-end input has no mate 2 at all.
--
-- A table, not a view: the four branches of hic_pairs_raw each read it, and as a view the list
-- building and the overlap search would run four times (70 s instead of 4 s on 1.3M fragments).
-- So `src` must hold its rows when this file is read.
CREATE OR REPLACE TEMP TABLE hic_walk AS
WITH frag AS (
  SELECT qname AS fragment, any_value(block) AS block FROM src GROUP BY qname
), mates AS (
  SELECT fragment, mate, list(seg ORDER BY d5, record) AS segs, min(d3) AS tail
  FROM hic_segment GROUP BY fragment, mate
), w AS (
  SELECT f.fragment, f.block,
         coalesce(m1.segs, [hic_empty()]) AS L,
         CASE WHEN coalesce(getvariable('single_end'), false) THEN []
              ELSE coalesce(m2.segs, [hic_empty()]) END AS R,
         m1.tail AS tail1, m2.tail AS tail2, fl.fragment_length
  FROM frag f
  LEFT JOIN hic_fragment_length fl ON fl.fragment = f.fragment
  LEFT JOIN mates m1 ON m1.fragment = f.fragment AND m1.mate = 1
  LEFT JOIN mates m2 ON m2.fragment = f.fragment AND m2.mate = 2
), n AS (
  SELECT *, len(L) AS n1, len(R) AS n2 FROM w
), o AS (
  -- m: the smallest c whose last c pairs of mate 1 equal mate 2's last c pairs in reverse.
  SELECT *, coalesce(list_min(list_filter(range(1, least(n1, n2)), lambda c:
              list_bool_and(list_transform(range(0, c), lambda s:
                hic_pairs_match(L[n1 - 1 - s], L[n1 - s], R[n2 - c + s], R[n2 - c + s + 1]))))), 0) AS m
  FROM n
)
SELECT *,
       m = 0 AND (n1 > 1 OR n2 > 1) AND n2 > 0 AND hic_same_fragment(L[n1], R[n2]) AS merged,
       -- the last mate-2 segment not shared with mate 1, counting from mate 2's 5' end (0-based)
       CASE WHEN m > 0 THEN n2 - 2 - m ELSE n2 - 1 END AS k_last
FROM o;


-- Every adjacent pair on the walk. a/b are the walk-earlier and walk-later segments; *_end
-- overrides the far end of a segment when the other mate saw it (outer reporting).
CREATE OR REPLACE VIEW hic_pairs_raw AS
SELECT fragment, block, i + 1 AS walk_index,
       CASE WHEN m > 0 AND i >= n1 - 1 - m THEN 'R1&2' ELSE 'R1' END AS kind,
       L[i + 1] AS a, L[i + 2] AS b, NULL::BIGINT AS a_end,
       CASE WHEN m > 0 AND i >= n1 - 1 - m THEN R[n2 - 1 - (i - (n1 - 1 - m))].pos5
            WHEN merged AND i = n1 - 2 THEN R[n2].pos5 END AS b_end,
       L[i + 2].d5 - (L[i + 1].d5 + L[i + 1].span) AS gap_bp, tail1, tail2, fragment_length
FROM hic_walk, unnest(range(0, n1 - 1)) AS t(i)
UNION ALL
SELECT fragment, block, n1, 'R1-2', L[n1], R[n2], NULL, NULL, NULL, tail1, tail2, fragment_length
FROM hic_walk WHERE n2 > 0 AND m = 0 AND NOT merged
UNION ALL
SELECT fragment, block, 1, 'R1', L[1], hic_empty(), NULL, NULL, NULL, tail1, tail2, fragment_length
FROM hic_walk WHERE n2 = 0 AND n1 = 1
UNION ALL
SELECT fragment, block, n1 + (CASE WHEN merged THEN n2 - 2 ELSE k_last END) - i, 'R2',
       R[i + 2], R[i + 1],
       CASE WHEN merged AND i = n2 - 2 THEN L[n1].pos5 END, NULL,
       R[i + 2].d5 - (R[i + 1].d5 + R[i + 1].span), tail1, tail2, fragment_length
FROM hic_walk, unnest(range(0, CASE WHEN m > 0 THEN n2 - 1 - m ELSE n2 - 1 END)) AS t(i);


-- Outer positions: a pair within a mate reports the far end of the segment on the junction's
-- other side (and flips its strand, as if read from that end); R1-2 reports both 5' ends.
CREATE OR REPLACE VIEW hic_pairs AS
SELECT block, fragment, walk_index, kind,
       a.contig AS chrom1,
       CASE WHEN kind = 'R2' THEN coalesce(a_end, a.pos3) ELSE a.pos5 END AS pos1,
       CASE WHEN kind = 'R2' AND hic_unique(a) THEN CASE a.strand WHEN '+' THEN '-' ELSE '+' END
            ELSE a.strand END AS strand1,
       b.contig AS chrom2,
       CASE WHEN kind IN ('R1', 'R1&2') THEN coalesce(b_end, b.pos3) ELSE b.pos5 END AS pos2,
       CASE WHEN kind IN ('R1', 'R1&2') AND hic_unique(b) THEN CASE b.strand WHEN '+' THEN '-' ELSE '+' END
            ELSE b.strand END AS strand2,
       hic_type(a) || hic_type(b) AS pair_type,
       a.mapq AS mapq1, b.mapq AS mapq2, a.span AS span1, b.span AS span2,
       gap_bp, tail1 AS tail1_bp, tail2 AS tail2_bp, fragment_length,
       hic_same_fragment(a, b)
         -- `alnbase overlap` removed a whole mate that lay inside the other (lib/hic_overlap.sql)
         OR (kind = 'R1-2' AND fragment_length IS NOT NULL AND a.mapped <> b.mapped) AS same_fragment
FROM hic_pairs_raw;


-- Every two segments of a walk, not only adjacent ones: side 1 of the earlier pair with side 2
-- of the later one (the adjacent pairs themselves included). The kind says which reads the two
-- sides came from, prefixed with how many pairs apart they are. Opt in by reading it; nothing
-- else in the toolchain uses it.
CREATE OR REPLACE VIEW hic_pairs_expanded AS
SELECT p.block, p.fragment, p.walk_index,
       CASE WHEN p.walk_index = q.walk_index THEN p.kind
            ELSE 'E' || (q.walk_index - p.walk_index) || '_' ||
                 CASE WHEN 'R1-2' IN (p.kind, q.kind) OR (p.kind = 'R1' AND q.kind = 'R2') THEN 'R1-2'
                      WHEN p.kind = q.kind THEN p.kind
                      WHEN p.kind = 'R1&2' THEN q.kind ELSE p.kind END END AS kind,
       p.chrom1, p.pos1, p.strand1, q.chrom2, q.pos2, q.strand2,
       left(p.pair_type, 1) || right(q.pair_type, 1) AS pair_type, p.mapq1, q.mapq2,
       p.span1, q.span2
FROM hic_pairs p JOIN hic_pairs q ON q.fragment = p.fragment AND q.walk_index >= p.walk_index;


-- What the formats write. All pairs, narrowed by two variables (read when a format runs, so a
-- chained call can pass them: `run.pairs(out=..., pair_types=['UU'], drop_same_fragment=True)`):
--   pair_types           keep only these pair types, e.g. ['UU']. Default: all.
--   drop_same_fragment   drop pairs that are one fragment read from both ends. Default: false.
-- A script wanting anything else redefines the view after reading this file.
CREATE OR REPLACE VIEW hic_selected AS
SELECT * FROM hic_pairs
WHERE (getvariable('pair_types') IS NULL OR list_contains(getvariable('pair_types'), pair_type))
  AND NOT (coalesce(getvariable('drop_same_fragment'), false) AND same_fragment);
