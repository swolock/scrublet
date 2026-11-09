"""Optional native kernels and equivalent NumPy/SciPy implementations.

Set SCRUBLET_DISABLE_NATIVE=1 before importing scrublet to use the fallback.
The statistical model and random number generation live in Python.
"""

import os

import numpy as np
from scipy import sparse

try:
    if os.environ.get('SCRUBLET_DISABLE_NATIVE') == '1':
        raise ImportError('native backend disabled')
    from . import _native
except ImportError:
    _native = None


def get_backend():
    """Return the active numerical backend: 'c' or 'python'."""
    return 'c' if _native is not None else 'python'


def sparse_moments(matrix, axis=0):
    """Compute mean and population variance, including implicit zero entries."""
    if axis not in (0, 1):
        raise ValueError('axis must be 0 or 1')
    matrix = matrix.tocsc() if axis == 0 else matrix.tocsr()
    if not matrix.has_canonical_format:
        matrix = matrix.copy()
        matrix.sum_duplicates()
    size = matrix.shape[axis]
    if size == 0:
        shape = matrix.shape[1 - axis]
        return np.full(shape, np.nan), np.full(shape, np.nan)
    # Retain SciPy's complex arithmetic in the uncommon complex-valued case.
    if (_native is not None and matrix.dtype.kind in 'biuf'
            and matrix.dtype.itemsize <= 8):
        return _native.sparse_moments(matrix.data, matrix.indptr, size)
    values = matrix.astype(np.result_type(matrix.dtype, np.float64), copy=False)
    mean = np.asarray(values.mean(axis=axis)).reshape(-1)
    squared = values.copy()
    squared.data **= 2
    variance = np.asarray(squared.mean(axis=axis)).reshape(-1) - mean ** 2
    return mean, variance


def scale_rows(matrix, factors):
    """Scale sparse data directly, without constructing a diagonal matrix."""
    factors = np.asarray(factors).reshape(-1)
    if factors.size == 1:
        factors = np.full(matrix.shape[0], factors[0])
    if factors.size != matrix.shape[0]:
        raise ValueError('one scaling factor is required per row')
    if not sparse.issparse(matrix):
        return np.multiply(matrix, factors[:, None])
    if (_native is not None and matrix.dtype.kind in 'biuf'
            and factors.dtype.kind in 'biuf' and matrix.dtype.itemsize <= 8
            and factors.dtype.itemsize <= 8):
        # CSC indices are row indices. Copy the structure, not the input data.
        compressed = matrix.tocsc()
        data = _native.scale_rows(compressed.data, compressed.indices, factors)
        return compressed.__class__(
            (data, compressed.indices.copy(), compressed.indptr.copy()),
            shape=compressed.shape)
    return matrix.multiply(factors[:, None]).tocsc()


def doublet_scores(neighbors, n_obs, n_sim, rho, stdev_rho):
    """Fuse neighbor counting, Bayesian scoring, and standard error calculation."""
    neighbors = np.asarray(neighbors)
    if neighbors.ndim != 2 or neighbors.dtype.kind not in 'iu':
        raise ValueError('neighbors must be a two-dimensional integer array')
    if n_obs <= 0 or n_sim <= 0:
        raise ValueError('observed and simulated cell counts must be positive')
    if not np.isfinite(rho) or not 0 < rho < 1:
        raise ValueError('expected doublet rate must be between 0 and 1')
    if not np.isfinite(stdev_rho) or stdev_rho < 0:
        raise ValueError('doublet rate standard deviation must be nonnegative')
    if _native is not None:
        return _native.doublet_scores(neighbors, n_obs, n_sim, rho, stdev_rho)
    if np.any(neighbors < 0) or np.any(neighbors >= n_obs + n_sim):
        raise ValueError('neighbor index out of bounds')
    nd = np.count_nonzero(neighbors >= n_obs, axis=1).astype(float)
    k = neighbors.shape[1]
    r = n_sim / float(n_obs)
    q = (nd + 1) / (k + 2)
    denominator = 1 - rho - q * (1 - rho - rho / r)
    scores = q * rho / r / denominator
    se_q = np.sqrt(q * (1 - q) / (k + 3))
    errors = q * rho / r / denominator**2 * np.sqrt(
        (se_q / q * (1 - rho))**2 + (stdev_rho / rho * (1 - q))**2)
    return scores, errors


def simulate_pairs(matrix, parents, preserve_order=False):
    """Add CSR parent rows without allocating two sampled count matrices.

    Native kernels retain the input value dtype; other dtypes use SciPy.
    preserve_order uses legacy CSC indexing/addition for seeded subsampling:
    SciPy's unsorted output order determines which binomial draw each UMI gets.
    """
    parents = np.asarray(parents)
    if parents.ndim != 2 or parents.shape[1] != 2 or parents.dtype.kind not in 'iu':
        raise ValueError('parents must be an integer array with shape (n_doublets, 2)')
    if np.any(parents < 0) or np.any(parents >= matrix.shape[0]):
        raise ValueError('parent index out of bounds')
    if preserve_order:
        matrix = matrix.tocsc()
        return matrix[parents[:, 0]] + matrix[parents[:, 1]]
    matrix = matrix.tocsr()
    if not matrix.has_canonical_format:
        matrix = matrix.copy()
        matrix.sum_duplicates()
    supported = matrix.dtype.newbyteorder('=') in (
        np.dtype('int32'), np.dtype('int64'), np.dtype('float32'), np.dtype('float64'))
    if _native is not None and supported:
        data, indices, indptr = _native.simulate_pairs(
            matrix.data, matrix.indices, matrix.indptr, parents, matrix.shape[1])
        result = sparse.csc_matrix((data, indices, indptr),
                                   shape=(len(parents), matrix.shape[1]))
    else:
        result = matrix[parents[:, 0]] + matrix[parents[:, 1]]
    return result.tocsc()
