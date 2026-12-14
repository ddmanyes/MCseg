"""Count consumers must never silently use scaled or log-transformed expression."""
import numpy as np
from scipy.sparse import issparse


def raw_counts(adata):
    matrix = adata.layers["counts"] if "counts" in adata.layers else adata.X
    if matrix is None:
        raise ValueError("缺少原始計數矩陣")
    values = matrix.data if issparse(matrix) else np.asarray(matrix)
    # Validate in bounded chunks even for full-slide dense matrices.
    for start in range(0, values.size, 1_000_000):
        chunk = values.flat[start:start + 1_000_000]
        if not (np.isfinite(chunk).all() and (chunk >= 0).all()
                and np.equal(chunk, np.floor(chunk)).all()):
            raise ValueError("需要非負整數原始計數，請提供 layers['counts']")
    return matrix
