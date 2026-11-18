-- Hi-C / 3C contacts, end to end: pairs, a bulk .pairs file, and a per-cell .scool.
--
--     alnbase-agg run contacts.sql \
--         -s hits='calls_*_*.parquet' -s fai=genome.fa.fai -s sample=pbmc
--
-- The hit tables come from one alnbase run with the contact preset (it can share the run with
-- methylation queries; the two never see each other's rows):
--
--     samtools collate -O reads.bam | alnbase overlap - - |    # optional, see step 2
--       alnbase query --parquet --query-file query/extract/pairs.toml \
--         --query-file query/strand/bwameth.toml \
--         -F qname,is_first_in_template,mapq,is_reverse,is_qc_fail,XB:Z,XL:i \
--         - ref.aref calls
--
-- The same run as a chain of method calls, which writes this script for you:
--
--     from alnbase_agg.pipeline import Run
--     (Run("calls_*_*.parquet", block="XB", fai="genome.fa.fai")
--        .hic_overlap()                     # only if the BAM went through `alnbase overlap`
--        .hic_pairs()
--        .pairs(out="pbmc.pairs", pair_types=["UU"], drop_same_fragment=True)
--        .scool(out="pbmc.scool", resolution=100_000, pair_types=["UU"], drop_same_fragment=True)
--        .run())


-- 1. THE HITS ----------------------------------------------------------------
--
-- `src` is the run's view of the hit tables, as in every alnbase-agg script: the parquet rows
-- plus `contig` (the reference name) and `block` (what the outputs are split by: here the cell
-- barcode in XB; 'bulk' for one sample). The contact library reads its rows from here.

CREATE OR REPLACE VIEW src AS
SELECT *, ref_name AS contig, XB AS block
FROM read_parquet(getvariable('hits'));


-- 2. FRAGMENT LENGTHS FROM `alnbase overlap` (optional) ------------------------
--
-- Adds the fragment length `alnbase overlap` inferred (XL) as a column. Under its
-- `--contained unmap` mode, where a mate lying entirely inside the other is written as unmapped,
-- XL is also what keeps that read pair recognisable as one fragment rather than a pair with an
-- unmapped mate. Skip this line if the BAM did not go through `alnbase overlap`.

.read lib/hic_overlap.sql

-- alnbase applies no filters of its own. `alnbase overlap` keeps a mate lying entirely inside
-- the other aligned but QC-failed (0x200); contacts use it, while a methylation count in the
-- same run would leave it out downstream, e.g. its src with `WHERE NOT is_qc_fail OR name IN
-- ('hic_end_first', 'hic_end_last') OR name IS NULL`.


-- 3. THE PAIRS ---------------------------------------------------------------
--
-- `hic_pairs`: one row per contact, every adjacent pair of segments along each read pair's
-- molecule, with pair_type (U unique / M multimapper / N unmapped per side), kind (R1, R2,
-- R1-2, R1&2), gap_bp, the two 3' tails, same_fragment and fragment_length.

.read lib/hic_pairs.sql

SELECT kind, count(*) AS pairs, count(*) FILTER (pair_type = 'UU') AS uu,
       count(*) FILTER (same_fragment) AS same_fragment
FROM hic_pairs GROUP BY kind ORDER BY pairs DESC;


-- 4. THE FILES ----------------------------------------------------------------
--
-- Both formats write `hic_selected`, which `pair_types` and `drop_same_fragment` narrow. A
-- matrix wants pairs with both sides unique that are not one fragment read from both ends.

SET VARIABLE pair_types = ['UU'];
SET VARIABLE drop_same_fragment = true;
.read lib/load_contigs.sql

-- A bulk 4DN .pairs file. For .cool / .mcool / .hic:
--     hictk load -f 4dn -b 10000 pbmc.pairs pbmc.cool
--     hictk zoomify pbmc.cool pbmc.mcool
--     hictk convert pbmc.mcool pbmc.hic
SET VARIABLE out = getvariable('sample') || '.pairs';
.read formats/pairs.sql

-- One contact matrix per cell. Shards written separately combine with
--     alnbase-agg merge-scool all.scool shard_*.scool
SET VARIABLE resolution = 100000;
SET VARIABLE out = getvariable('sample') || '.scool';
.read formats/scool.sql
.python formats/scool.py
