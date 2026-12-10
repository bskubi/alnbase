-- alnbase-agg: the sites one format writes, counted once into a table.
--
--     SET VARIABLE store_relations = [getvariable('relation')];   -- NULL::VARCHAR[] stores every relation
--     .read lib/store_sites.sql
--     ... FROM stored_sites ...
--
-- REQUIRES lib/count_sites.sql
--
-- Every format that writes sites reads this first and then reads `stored_sites`,
-- never `site_relation` directly. `site_relation` is a view: counting the sites
-- and then grouping or sorting them in the same query made DuckDB run out of
-- memory on single-cell data, which has about one site per call, at about the
-- size of the hit tables. So the count is stored first and the format reads
-- the table.
--
-- The table is in the run's database, which `alnbase-agg run` and
-- `alnbase_agg.connect()` keep in a file: DuckDB spills a table in a file, not
-- one in an in-memory database.
--
-- Why each format stores its own sites rather than count_sites.sql storing
-- them all: a script redefines `resolved` and `site_relation` after reading
-- the library (the cells it keeps, the sites a filter drops), and a format is
-- read last, after all of that. A table made earlier would miss those changes
-- without any error. `site_relation` itself is left as it is, so a script can
-- read several formats, each with its own relations.

-- One contig at a time (lib/store_sites.py). DuckDB splits a count that does
-- not fit in memory into at most 256 parts and must hold a whole part in memory
-- to finish it. With about one site per call a part is that share of the hits,
-- and several are finished at once, so a run of ten billion calls ran out of
-- memory at 48 GB. Counted per contig, a part is 256 times smaller than the
-- contig's calls. Each contig reads the hits again, but only that contig's rows.

CREATE OR REPLACE TABLE stored_sites AS SELECT * FROM site_relation LIMIT 0;
.python lib/store_sites.py
