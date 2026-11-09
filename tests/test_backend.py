import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy import sparse

import scrublet as scr
from scrublet import _backend


@pytest.fixture(params=['python', 'c'])
def backend(request, monkeypatch):
    if request.param == 'python':
        monkeypatch.setattr(_backend, '_native', None)
    elif _backend._native is None:
        pytest.skip('C extension is not installed')
    return request.param


@pytest.mark.parametrize('fmt', ['csr', 'csc', 'coo'])
@pytest.mark.parametrize('dtype', [np.int32, np.int64, np.float32, np.float64])
@pytest.mark.parametrize('axis', [0, 1])
def test_sparse_moments(backend, fmt, dtype, axis):
    dense = np.array([[0, 2, 0, 5], [3, 0, 0, 7], [0, 9, 0, 0]], dtype=dtype)
    matrix = sparse.coo_matrix(dense).asformat(fmt)
    before = matrix.toarray().copy()
    mean, variance = _backend.sparse_moments(matrix, axis)
    assert_allclose(mean, dense.astype(float).mean(axis=axis), atol=1e-14)
    assert_allclose(variance, dense.astype(float).var(axis=axis), atol=1e-14)
    assert_allclose(scr.sparse_var(matrix, axis), variance.squeeze())
    assert_array_equal(matrix.toarray(), before)


def test_duplicate_indices_and_integer_overflow(backend):
    matrix = sparse.csc_matrix((np.array([50000, 50000, 200000], dtype=np.int32),
                                [0, 0, 1], [0, 3, 3]), shape=(3, 2))
    assert not matrix.has_canonical_format
    before = matrix.data.copy()
    mean, variance = _backend.sparse_moments(matrix)
    assert_allclose(mean, matrix.toarray().mean(axis=0))
    assert_allclose(variance, matrix.toarray().astype(float).var(axis=0))
    assert_array_equal(matrix.data, before)


@pytest.mark.parametrize('shape', [(1, 1), (1, 4), (5, 1), (4, 3)])
def test_zero_moments(backend, shape):
    for axis in (0, 1):
        mean, variance = _backend.sparse_moments(sparse.csc_matrix(shape), axis)
        assert_array_equal(mean, np.zeros(shape[1 - axis]))
        assert_array_equal(variance, np.zeros(shape[1 - axis]))


@pytest.mark.parametrize('shape,axis', [((0, 3), 0), ((3, 0), 1)])
def test_empty_moments(backend, shape, axis):
    mean, variance = _backend.sparse_moments(sparse.csc_matrix(shape), axis)
    assert np.isnan(mean).all()
    assert np.isnan(variance).all()


def test_extended_precision_uses_fallback(backend):
    dtype = np.longdouble
    matrix = sparse.csc_matrix(np.array([[0, 1], [2, 3]], dtype=dtype))
    mean, variance = _backend.sparse_moments(matrix)
    assert_allclose(mean, [1, 2])
    assert_allclose(variance, [1, 1])
    result = _backend.scale_rows(matrix, np.array([2, 3], dtype=dtype))
    assert_allclose(result.toarray(), [[0, 2], [6, 9]])


@pytest.mark.parametrize('fmt', ['csr', 'csc', 'coo', 'dense', 'matrix'])
def test_scale_rows(backend, fmt):
    dense = np.array([[1, 0, 3], [0, 4, 0], [6, 7, 8]], dtype=np.int32)
    matrix = (dense if fmt == 'dense' else np.asmatrix(dense) if fmt == 'matrix'
              else sparse.coo_matrix(dense).asformat(fmt))
    weights = np.array([2.0, -0.5, 0.0])
    result = scr.sparse_multiply(matrix, weights)
    actual = result.toarray() if sparse.issparse(result) else result
    assert_allclose(actual, dense * weights[:, None])
    assert_array_equal(matrix.toarray() if sparse.issparse(matrix) else matrix, dense)
    result = scr.sparse_multiply(matrix, 2)
    assert_allclose(result.toarray() if sparse.issparse(result) else result, dense * 2)


@pytest.mark.parametrize('options', [
    {}, {'target_total': 100}, {'total_counts': np.array([8, 12, 16])},
    {'included': [0, 2]}, {'exclude_dominant_frac': 0.7},
])
def test_normalization(backend, options):
    dense = np.array([[5, 1, 0], [0, 2, 4], [3, 0, 3]], dtype=float)
    matrix = sparse.csc_matrix(dense)
    if 'total_counts' in options:
        totals = options['total_counts']
    elif 'included' in options:
        totals = dense[:, options['included']].sum(axis=1)
    elif 'exclude_dominant_frac' in options:
        included = ~np.any(dense / dense.sum(axis=1)[:, None] > 0.7, axis=0)
        totals = dense[:, included].sum(axis=1)
    else:
        totals = dense.sum(axis=1)
    target = options.get('target_total', totals.mean())
    result = scr.tot_counts_norm(matrix, **options)
    assert sparse.isspmatrix_csc(result)
    assert_allclose(result.toarray(), dense * (target / totals)[:, None])
    assert_array_equal(matrix.toarray(), dense)


def legacy_scores(neighbors, n_obs, n_sim, rho, stdev_rho):
    labels = np.r_[np.zeros(n_obs, dtype=int), np.ones(n_sim, dtype=int)]
    nd = (labels[neighbors] == 1).sum(axis=1).astype(float)
    r = n_sim / float(n_obs)
    k = float(neighbors.shape[1])
    q = (nd + 1) / (k + 2)
    scores = q * rho / r / (1 - rho - q * (1 - rho - rho / r))
    se_q = np.sqrt(q * (1 - q) / (k + 3))
    errors = q * rho / r / (1 - rho - q * (1 - rho - rho / r))**2 * np.sqrt(
        (se_q / q * (1 - rho))**2 + (stdev_rho / rho * (1 - q))**2)
    return scores, errors


@pytest.mark.parametrize('rho', [0.001, 0.1, 0.9])
@pytest.mark.parametrize('dtype', [np.int32, np.int64])
def test_scores_match_original_formula(backend, rho, dtype):
    rng = np.random.RandomState(8)
    neighbors = rng.randint(0, 75, size=(75, 14)).astype(dtype)[:, ::2]
    # Includes noncontiguous input, all observed, and all simulated neighbors.
    neighbors[0] = 0
    neighbors[1] = 74
    actual = _backend.doublet_scores(neighbors, 25, 50, rho, 0.02)
    expected = legacy_scores(neighbors, 25, 50, rho, 0.02)
    assert_allclose(actual, expected, rtol=2e-14, atol=1e-16)


@pytest.mark.parametrize('neighbors,n_obs,n_sim,rho,stdev', [
    (np.array([1, 2]), 2, 2, 0.1, 0.02),
    (np.array([[1.5]]), 2, 2, 0.1, 0.02),
    (np.array([[-1]]), 2, 2, 0.1, 0.02),
    (np.array([[4]]), 2, 2, 0.1, 0.02),
    (np.array([[1]]), 0, 2, 0.1, 0.02),
    (np.array([[1]]), 2, 0, 0.1, 0.02),
    (np.array([[1]]), 2, 2, 0.0, 0.02),
    (np.array([[1]]), 2, 2, 1.0, 0.02),
    (np.array([[1]]), 2, 2, np.nan, 0.02),
    (np.array([[1]]), 2, 2, 0.1, -0.02),
    (np.array([[1]]), 2, 2, 0.1, np.inf),
])
def test_invalid_scores(backend, neighbors, n_obs, n_sim, rho, stdev):
    with pytest.raises(ValueError):
        _backend.doublet_scores(neighbors, n_obs, n_sim, rho, stdev)


def test_invalid_sparse_wrapper(backend):
    with pytest.raises(ValueError):
        scr.sparse_var(sparse.eye(3), axis=2)
    with pytest.raises(ValueError):
        scr.sparse_multiply(sparse.eye(3), [1, 2])


def test_native_rejects_malformed_buffers():
    native = pytest.importorskip('scrublet._native')
    for ptr in ([], [1, 2], [0, 3, 2], [0, -1, 2], [0, 1, 3]):
        with pytest.raises(ValueError):
            native.sparse_moments(np.ones(2), np.array(ptr, dtype=np.intp), 3)
    with pytest.raises(ValueError):
        native.sparse_moments(np.ones(2), np.array([0, 2]), -1)
    for indices in ([-1, 0], [0, 3], [0]):
        with pytest.raises(ValueError):
            native.scale_rows(np.ones(2), np.array(indices), np.ones(3))
    for neighbors in (np.array([0, 1]), np.array([[-1]]), np.array([[4]])):
        with pytest.raises(ValueError):
            native.doublet_scores(neighbors, 2, 2, 0.1, 0.02)


def test_native_does_not_modify_readonly_buffers():
    native = pytest.importorskip('scrublet._native')
    data = np.arange(1.0, 5.0)[::2]
    data.flags.writeable = False
    indices = np.array([0, 1], dtype=np.int32)
    indices.flags.writeable = False
    assert_allclose(native.scale_rows(data, indices, np.array([2., 3.])), [2, 9])
    assert_array_equal(data, [1, 3])
