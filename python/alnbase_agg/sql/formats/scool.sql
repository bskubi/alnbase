-- Single-cell cooler (`.scool`): one contact matrix per block, at one resolution.
--
--     SET VARIABLE fai = 'genome.fa.fai';
--     SET VARIABLE resolution = 100000;
--     SET VARIABLE out = 'sample.scool';
--     .read formats/scool.sql
--     .python formats/scool.py
--
-- REQUIRES lib/hic_pairs.sql, lib/load_contigs.sql
--
-- Bins `hic_selected` into fixed-size bins over the contigs of the .fai (in .fai order) and
-- writes one cell per block. Only pairs with both sides on a contig count; a masked side ('!')
-- has no bin. Each pair is one count in the upper triangle (bin1_id <= bin2_id). A block with no
-- such pair has no cell in the file.
--
-- Cells are written one at a time (see formats/scool.py), so memory is bounded by the largest
-- cell rather than the whole run. Files written per shard can be combined with
-- `alnbase-agg merge-scool`, provided they used the same .fai and resolution.
--
-- VARIABLES
--   out          the path to write.
--   fai          the reference index: contig order and lengths.
--   resolution   bin size in bp.

CREATE OR REPLACE TEMP TABLE hic_bins AS
WITH c AS (
  SELECT name, i, length, (length + getvariable('resolution') - 1) // getvariable('resolution') AS n
  FROM contigs
), o AS (
  SELECT *, coalesce(sum(n) OVER (ORDER BY i ROWS BETWEEN UNBOUNDED PRECEDING AND 1 PRECEDING), 0) AS bin_offset
  FROM c
)
SELECT bin_offset + b AS bin_id, name AS chrom, b * getvariable('resolution') AS start,
       least((b + 1) * getvariable('resolution'), length) AS "end", bin_offset, i
FROM o, unnest(range(0, n)) AS t(b)
ORDER BY bin_id;

CREATE OR REPLACE TEMP TABLE hic_pixels AS
WITH b AS (
  SELECT s.block,
         o1.bin_offset + (s.pos1 - 1) // getvariable('resolution') AS x,
         o2.bin_offset + (s.pos2 - 1) // getvariable('resolution') AS y
  FROM hic_selected s
  JOIN (SELECT DISTINCT chrom, bin_offset FROM hic_bins) o1 ON o1.chrom = s.chrom1
  JOIN (SELECT DISTINCT chrom, bin_offset FROM hic_bins) o2 ON o2.chrom = s.chrom2
)
SELECT block, least(x, y) AS bin1_id, greatest(x, y) AS bin2_id, count(*)::INT AS count
FROM b GROUP BY ALL
ORDER BY block, bin1_id, bin2_id;
