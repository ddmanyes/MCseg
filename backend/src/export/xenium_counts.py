"""Validate the v3 feature matrix and repair the aggregate column from 0.1.7."""
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy import sparse
import zarr


def verify_cell_totals(path: Path, table) -> None:
    # The upstream writer transposes cells × genes before summing axis 1.
    # Only replace its last column, never reorder cells or change gene counts.
    totals = np.asarray(table.X.sum(axis=1, dtype=np.float64)).ravel()
    with zarr.ZipStore(str(path), mode="r") as store:
        group = zarr.open_group(store, mode="r")["cell_features"]
        attrs = group.attrs.asdict()
        if (attrs["major_version"] != 3 or attrs["number_cells"] != table.n_obs
                or attrs["feature_ids"] != [*table.var_names, "Total transcripts"]):
            raise ValueError("Unexpected Xenium cell or feature order")
        ptr = group["indptr"][:]
        end = int(ptr[-2])
        data = group["data"][:]
        indices = group["indices"][:]
        cell_ids = group["cell_id"][:]
        if (len(ptr) != table.n_vars + 2 or ptr[-1] != len(data)
                or len(data) != len(indices) or len(cell_ids) != table.n_obs
                or (indices[:end] >= table.n_obs).any()):
            raise ValueError("Invalid Xenium sparse matrix")
        genes = sparse.csc_matrix((data[:end], indices[:end], ptr[:-1]), shape=table.shape)
        genes.check_format(full_check=True)
        if (genes != sparse.csc_matrix(table.X)).nnz:
            raise ValueError("Xenium gene counts differ from the source matrix")
        cells = np.flatnonzero(totals)
        if (np.array_equal(indices[end:], cells)
                and np.array_equal(data[end:], totals[cells])):
            return
    if end + len(cells) > np.iinfo(ptr.dtype).max or (totals > np.iinfo(data.dtype).max).any():
        raise OverflowError("Xenium totals exceed the output format")
    ptr[-1] = end + len(cells)
    with TemporaryDirectory(dir=path.parent) as work:
        tmp = Path(work) / path.name
        with zarr.ZipStore(str(tmp), mode="w") as store:
            group = zarr.group(store=store).create_group("cell_features")
            group.attrs.put(attrs)
            group.array("cell_id", cell_ids, chunks=cell_ids.shape)
            group.array("indptr", ptr, chunks=ptr.shape)
            for key, original, suffix in (("indices", indices, cells), ("data", data, totals[cells])):
                values = np.concatenate((original[:end], suffix.astype(original.dtype)))
                group.array(key, values, chunks=(max(1, len(values)),))
        tmp.replace(path)
