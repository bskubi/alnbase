-- 4DN pairs (`.pairs`), upper triangle, sorted.
--
--     SET VARIABLE fai = 'genome.fa.fai';
--     SET VARIABLE out = 'sample.pairs';
--     .read formats/pairs.sql
--
-- REQUIRES lib/hic_pairs.sql, lib/load_contigs.sql
--
-- Writes `hic_selected` (all pairs unless the script redefined it), flipped by
-- lib/hic_flip.sql so side 1 comes first: a masked side ('!') before a mapped one, otherwise
-- by contig order in the .fai, then position. Rows are sorted by chrom1, chrom2, pos1, pos2 in contig order, which
-- `hictk load` and `cooler cload pairs` accept. `walk_pair_type` is the pair's kind (R1, R2,
-- R1-2, R1&2) and is not flipped.
--
-- A file meant for a contact matrix should hold mapped pairs only, e.g. pair_type 'UU' and not
-- same_fragment: `!` is not a contig any matrix tool knows.
--
-- VARIABLES
--   out   the path to write. Plain text; bgzip it for pairix.
--   fai   the reference index, for the contig order and the #chromsize lines.

.read lib/hic_flip.sql

-- One text column, so the header lines and the rows go through one COPY. The delimiter is a
-- character no line contains, and QUOTE '' turns quoting off (with a quote character set, DuckDB
-- wraps every line in it).
COPY (
  SELECT line FROM (
    SELECT 0 AS part, 0 AS i, '## pairs format v1.0.0' AS line, 0 AS a, 0 AS b, 0 AS c, 0 AS d
    UNION ALL SELECT 0, 1, '#shape: upper triangle', 0, 0, 0, 0
    UNION ALL
    SELECT 1, i, '#chromsize: ' || name || ' ' || length, 0, 0, 0, 0 FROM contigs
    UNION ALL SELECT 2, 0, '#columns: readID chrom1 pos1 chrom2 pos2 strand1 strand2 pair_type '
                        || 'walk_pair_index walk_pair_type mapq1 mapq2 gap_bp same_fragment block', 0, 0, 0, 0
    UNION ALL
    SELECT 3, 0, concat_ws(E'\t', fragment, chrom1, pos1, chrom2, pos2, strand1, strand2, pair_type,
                           walk_index, kind, mapq1, mapq2, coalesce(gap_bp::VARCHAR, '.'),
                           CASE WHEN same_fragment THEN 'True' ELSE 'False' END, block),
           i1, i2, pos1, pos2
    FROM hic_pairs_flipped
  ) ORDER BY part, i, a, b, c, d
) TO (getvariable('out')) (FORMAT csv, HEADER false, DELIMITER E'\x1f', QUOTE '');
