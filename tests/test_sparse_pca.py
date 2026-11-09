import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy import sparse

from scrublet import Scrublet
from test_pipeline import make_counts
from test_regressions import OPTIONS


@pytest.mark.parametrize('normalize_variance', [False, True])
@pytest.mark.parametrize('log_transform', [False, True])
@pytest.mark.parametrize('subsampling', [1.0, 0.6])
def test_implicit_pca_matches_dense(normalize_variance, log_transform, subsampling):
    models = []
    for memory_efficient in (False, True):
        model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
        model.scrub_doublets(
            **OPTIONS, memory_efficient=memory_efficient,
            normalize_variance=normalize_variance, log_transform=log_transform,
            synthetic_doublet_umi_subsampling=subsampling,
            get_doublet_neighbor_parents=True)
        model.call_doublets(threshold=0.15, verbose=False)
        models.append(model)
    expected, actual = models
    assert sparse.issparse(actual._E_obs_norm)
    assert sparse.issparse(actual._E_sim_norm)
    assert_allclose(actual.manifold_obs_, expected.manifold_obs_, rtol=2e-9, atol=1e-8)
    assert_allclose(actual.manifold_sim_, expected.manifold_sim_, rtol=2e-9, atol=1e-8)
    for name in ('doublet_scores_obs_', 'doublet_scores_sim_',
                 'doublet_errors_obs_', 'doublet_errors_sim_', 'predicted_doublets_',
                 '_gene_filter', 'doublet_parents_'):
        assert_array_equal(getattr(actual, name), getattr(expected, name))


def test_sparse_pipeline_never_converts_counts_to_dense(monkeypatch):
    def fail(*args, **kwargs):
        raise AssertionError('sparse counts were densified')

    for cls in (sparse.csc_matrix, sparse.csr_matrix):
        monkeypatch.setattr(cls, 'toarray', fail)
        monkeypatch.setattr(cls, 'todense', fail)
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    scores, _ = model.scrub_doublets(**OPTIONS, memory_efficient=True)
    assert scores.shape == (120,)
    assert np.isfinite(scores).all()


def test_sparse_pipeline_can_be_repeated():
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    first = model.scrub_doublets(**OPTIONS, memory_efficient=True)[0].copy()
    assert_array_equal(model.scrub_doublets(**OPTIONS, memory_efficient=True)[0], first)


def test_memory_mode_rejects_unsupported_centered_solver():
    model = Scrublet(make_counts())
    with pytest.raises(ValueError, match='arpack'):
        model.scrub_doublets(memory_efficient=True, svd_solver='randomized')


def test_memory_flag_keeps_uncentered_svd_path():
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    scores, _ = model.scrub_doublets(**dict(OPTIONS, svd_solver='randomized'),
                                    memory_efficient=True, mean_center=False)
    assert np.isfinite(scores).all()
    assert sparse.issparse(model._E_obs_norm)
