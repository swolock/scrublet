import numpy as np
import pytest
from numpy.testing import assert_array_equal
from scipy import sparse

from scrublet import _backend
from test_backend import backend


@pytest.mark.parametrize('dtype', ['int32', 'int64', 'float32', 'float64', 'int16', 'bool'])
@pytest.mark.parametrize('fmt', ['csr', 'csc', 'coo'])
def test_pair_merging_matches_sparse_addition(backend, dtype, fmt):
    dense = np.array([[0, 1, 2, 0, 0], [3, 0, 1, 0, 4],
                      [0, 0, 0, 0, 0], [7, 1, 0, 8, 0]], dtype=dtype)
    matrix = sparse.csr_matrix(dense).asformat(fmt)
    parents = np.array([[0, 1], [1, 0], [0, 0], [2, 2], [2, 3], [1, 3]])[::-1]
    before = matrix.toarray().copy()
    expected = matrix.tocsc()[parents[:, 0]] + matrix.tocsc()[parents[:, 1]]
    actual = _backend.simulate_pairs(matrix, parents)
    assert sparse.isspmatrix_csc(actual)
    assert actual.dtype == expected.dtype
    assert_array_equal(actual.toarray(), expected.toarray())
    assert_array_equal(matrix.toarray(), before)


def test_explicit_zeros_cancellation_and_duplicates(backend):
    matrix = sparse.csr_matrix((np.array([2., 3., 0., -5., 4., -4.]),
                                [0, 0, 2, 0, 1, 1], [0, 3, 5, 6]), shape=(3, 4))
    parents = np.array([[0, 1], [1, 2], [2, 2]])
    expected = matrix[parents[:, 0]] + matrix[parents[:, 1]]
    actual = _backend.simulate_pairs(matrix, parents)
    assert_array_equal(actual.toarray(), expected.toarray())
    assert not np.any(actual.data == 0)


@pytest.mark.parametrize('dtype', ['int32', 'int64'])
def test_integer_addition_has_numpy_overflow_semantics(backend, dtype):
    matrix = sparse.csr_matrix(np.array([[np.iinfo(dtype).max, 1]], dtype=dtype))
    parents = np.array([[0, 0]])
    assert_array_equal(_backend.simulate_pairs(matrix, parents).toarray(),
                       (matrix + matrix).toarray())


def test_legacy_subsampling_storage_order_is_retained(backend):
    rng = np.random.RandomState(8)
    matrix = sparse.random(20, 12, density=0.3, format='csc', random_state=rng)
    parents = rng.randint(0, 20, size=(40, 2))
    expected = matrix[parents[:, 0]] + matrix[parents[:, 1]]
    actual = _backend.simulate_pairs(matrix, parents, preserve_order=True)
    for name in ('data', 'indices', 'indptr'):
        assert_array_equal(getattr(actual, name), getattr(expected, name))


@pytest.mark.parametrize('shape', [(0, 3), (2, 0)])
def test_empty_outputs(backend, shape):
    matrix = sparse.csr_matrix((2, shape[1]))
    parents = np.zeros((shape[0], 2), dtype=int)
    actual = _backend.simulate_pairs(matrix, parents)
    assert actual.shape == shape
    assert actual.nnz == 0


@pytest.mark.parametrize('parents', [np.array([0, 1]), np.array([[0, 1, 2]]),
                                     np.array([[0., 1.]]), np.array([[-1, 0]]),
                                     np.array([[0, 3]])])
def test_invalid_parents(backend, parents):
    with pytest.raises(ValueError):
        _backend.simulate_pairs(sparse.eye(3, format='csr'), parents)


def test_native_buffers_are_validated_and_byte_order_is_handled():
    native = pytest.importorskip('scrublet._native')
    data = np.array([1., 2.], dtype='>f8')
    indices = np.array([0, 1], dtype='>i4')
    ptr = np.array([0, 1, 2], dtype='>i8')
    out = native.simulate_pairs(data, indices, ptr, np.array([[0, 1]]), 2)
    assert_array_equal(sparse.csc_matrix(out, shape=(1, 2)).toarray(), [[1, 2]])
    invalid = [
        (np.array([0, 1]), np.array([0, 3, 2]), np.array([[0, 1]]), 2),
        (np.array([-1, 1]), ptr, np.array([[0, 1]]), 2),
        (np.array([2, 1]), ptr, np.array([[0, 1]]), 2),
        (indices, ptr, np.array([[0, 2]]), 2),
        (indices, ptr, np.array([[0, 1]]), -1),
        (np.array([0, 0]), np.array([0, 2]), np.array([[0, 0]]), 2),
    ]
    for cols, offsets, parents, width in invalid:
        with pytest.raises(ValueError):
            native.simulate_pairs(data, cols, offsets, parents, width)
