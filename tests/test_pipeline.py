import importlib
import os
import subprocess
import sys

import numpy as np
import pytest
from numpy.testing import assert_allclose, assert_array_equal
from scipy import sparse

from scrublet import Scrublet, _backend


def make_counts():
    rng = np.random.RandomState(12)
    rates = rng.gamma(0.7, 1.5, size=(3, 160))
    return sparse.csc_matrix(rng.poisson(rates[np.arange(120) % 3]))


@pytest.mark.parametrize('mean_center,normalize_variance,log_transform', [
    (True, True, False), (True, False, False),
    (False, True, False), (False, False, True),
])
@pytest.mark.parametrize('subsampling', [1.0, 0.6])
@pytest.mark.parametrize('approx', [False, True])
def test_full_pipeline_matches_fallback(monkeypatch, mean_center, normalize_variance,
                                       log_transform, subsampling, approx):
    pytest.importorskip('scrublet._native')
    runs = []
    for native in (_backend._native, None):
        with monkeypatch.context() as patch:
            patch.setattr(_backend, '_native', native)
            model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
            model.scrub_doublets(
                use_approx_neighbors=approx, min_counts=1, min_cells=2,
                min_gene_variability_pctl=50, n_prin_comps=8,
                synthetic_doublet_umi_subsampling=subsampling,
                mean_center=mean_center, normalize_variance=normalize_variance,
                log_transform=log_transform, get_doublet_neighbor_parents=True,
                verbose=False)
            model.call_doublets(threshold=0.15, verbose=False)
            runs.append(model)
    actual, expected = runs
    for name in ('doublet_scores_obs_', 'doublet_scores_sim_',
                 'doublet_errors_obs_', 'doublet_errors_sim_', 'z_scores_'):
        assert_allclose(getattr(actual, name), getattr(expected, name), rtol=1e-12)
    for name in ('_gene_filter', 'doublet_parents_', '_total_counts_sim',
                 'predicted_doublets_'):
        assert_array_equal(getattr(actual, name), getattr(expected, name))
    assert_allclose(actual._E_sim.toarray(), expected._E_sim.toarray())
    assert actual.doublet_neighbor_parents_.shape == (120,)
    for a, b in zip(actual.doublet_neighbor_parents_, expected.doublet_neighbor_parents_):
        assert_array_equal(a, b)


def test_neighbor_classifier_matches_original_formula(monkeypatch):
    module = importlib.import_module('scrublet.scrublet')
    model = Scrublet(sparse.eye(4, format='csc'), n_neighbors=1)
    model.set_manifold(np.zeros((4, 2)), np.zeros((8, 2)))
    model.doublet_parents_ = np.array([[0, 1], [2, 3]] * 4)
    neighbors = np.array([[1, 2, 3], [4, 5, 6], [0, 1, 4], [2, 8, 9]] * 3)
    monkeypatch.setattr(module, 'get_knn_graph', lambda *args, **kwargs: neighbors)
    model.calculate_doublet_scores(get_doublet_neighbor_parents=True)
    from test_backend import legacy_scores
    scores, errors = legacy_scores(neighbors, 4, 8, 0.1, 0.02)
    assert_allclose(model.doublet_scores_obs_, scores[:4])
    assert_allclose(model.doublet_errors_sim_, errors[4:])
    assert_array_equal(model.doublet_neighbor_parents_[0], [])
    assert_array_equal(model.doublet_neighbor_parents_[1], [0, 1, 2, 3])


def test_disable_native_in_fresh_process():
    environment = dict(os.environ, SCRUBLET_DISABLE_NATIVE='1')
    subprocess.run([sys.executable, '-c',
                    "import scrublet; assert scrublet.get_backend() == 'python'"],
                   env=environment, check=True)


def test_pipeline_works_without_requiring_extension():
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    scores, _ = model.scrub_doublets(
        use_approx_neighbors=False, min_counts=1, min_cells=2,
        min_gene_variability_pctl=50, n_prin_comps=8, verbose=False)
    assert scores.shape == (120,)
    assert np.isfinite(scores).all()
    assert np.all((scores >= 0) & (scores <= 1))
    assert model.doublet_scores_sim_.shape == (240,)
