-- alnbase-agg: flip each pair into the upper triangle.
--
--     SET VARIABLE fai = 'genome.fa.fai';
--     .read lib/load_contigs.sql
--     .read lib/hic_flip.sql
--
-- REQUIRES lib/load_contigs.sql
--
-- Reads `hic_selected` (from lib/hic_pairs.sql, or a script's own view). Defines the
-- temp table `hic_pairs_flipped`: every row of `hic_selected`, flipped so side 1 comes
-- first. A masked side ('!') goes before a mapped one; otherwise sides are
-- ordered by contig order in the .fai, then position. Every column of `hic_selected` is
-- kept: the side-specific ones (chrom, pos, strand, mapq, span, the pair type's two letters) are
-- swapped together, and the rest pass through unchanged. `kind` (R1, R2, R1-2, R1&2) is not
-- flipped. Two columns are added: `i1` and `i2`, each side's contig index, for sorting.
--
-- Formats that need a sorted file sort on (i1, i2, pos1, pos2), which is the contig order
-- `hictk load` and `cooler cload pairs` accept.

CREATE OR REPLACE TEMP TABLE hic_pairs_flipped AS
WITH s AS (
  SELECT h.*, coalesce(c1.i, 0) AS i1, coalesce(c2.i, 0) AS i2
  FROM hic_selected h
  LEFT JOIN contigs c1 ON c1.name = h.chrom1
  LEFT JOIN contigs c2 ON c2.name = h.chrom2
), o AS (
  SELECT *,
    CASE WHEN chrom1 <> '!' AND chrom2 <> '!' THEN (i1, pos1) <= (i2, pos2)
         ELSE (left(pair_type, 1) <> 'N', left(pair_type, 1) = 'U')
              <= (right(pair_type, 1) <> 'N', right(pair_type, 1) = 'U') END AS keep
  FROM s
)
SELECT * EXCLUDE (keep) REPLACE (
  CASE WHEN keep THEN chrom1 ELSE chrom2 END AS chrom1,
  CASE WHEN keep THEN pos1 ELSE pos2 END AS pos1,
  CASE WHEN keep THEN chrom2 ELSE chrom1 END AS chrom2,
  CASE WHEN keep THEN pos2 ELSE pos1 END AS pos2,
  CASE WHEN keep THEN strand1 ELSE strand2 END AS strand1,
  CASE WHEN keep THEN strand2 ELSE strand1 END AS strand2,
  CASE WHEN keep THEN pair_type ELSE right(pair_type, 1) || left(pair_type, 1) END AS pair_type,
  CASE WHEN keep THEN mapq1 ELSE mapq2 END AS mapq1,
  CASE WHEN keep THEN mapq2 ELSE mapq1 END AS mapq2,
  CASE WHEN keep THEN span1 ELSE span2 END AS span1,
  CASE WHEN keep THEN span2 ELSE span1 END AS span2,
  CASE WHEN keep THEN i1 ELSE i2 END AS i1,
  CASE WHEN keep THEN i2 ELSE i1 END AS i2)
FROM o;
