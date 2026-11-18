"""Combining `.scool` files written separately, e.g. one per shard.

A run partitioned by cell (`alnbase query --partition-by <cell tag>`) can write one `.scool` per
shard in parallel; this puts their cells into one file. Needs h5py only.

In a `.scool`, each cell under `/cells/<name>` is a full cooler whose `chroms` and `bins` groups
are hard links to the file's root `chroms` and `bins`. Merging copies each cell's `pixels` and
`indexes`, links its `chroms` and `bins` to the merged file's root tables (as cooler itself
writes them, so the bin table is stored once), and sets `ncells`. The inputs must have identical
bins and distinct cell names.
"""

from __future__ import annotations

from pathlib import Path


def merge(paths, out) -> int:
    """Write the cells of every file in `paths` into one new `.scool` at `out`. Returns the
    number of cells. A file without cells (written for an empty partition) adds nothing."""
    import h5py
    import numpy as np

    paths = [Path(p) for p in paths]
    if not paths:
        raise ValueError("no .scool files to merge")
    n = 0
    with h5py.File(paths[0], "r") as first, h5py.File(out, "w") as dst:
        for key, value in first.attrs.items():
            dst.attrs[key] = value
        first.copy(first["chroms"], dst, "chroms")
        first.copy(first["bins"], dst, "bins")
        dst.create_group("cells")
        for path in paths:
            with h5py.File(path, "r") as src:
                for column in ("chrom", "start", "end"):
                    if not np.array_equal(src["bins"][column][:], dst["bins"][column][:]):
                        raise ValueError(f"{path}: bins differ from {paths[0]} ({column})")
                # A file written for a partition that held no cells has no cells group.
                for cell in src.get("cells", {}):
                    if cell in dst["cells"]:
                        raise ValueError(f"{path}: cell {cell!r} is already in the merged file")
                    group = dst["cells"].create_group(cell)
                    for key, value in src["cells"][cell].attrs.items():
                        group.attrs[key] = value
                    for part in src["cells"][cell]:
                        if part in ("chroms", "bins"):
                            group[part] = dst[part]          # hard link to the root table
                        else:
                            src.copy(src["cells"][cell][part], group, part)
                    n += 1
        dst.attrs["ncells"] = n
    return n
