"""State, reproducibility, and parallel-neighbor regression checks."""
import importlib

import numpy as np
import pytest
from numpy.testing import assert_array_equal
from scipy import sparse

from scrublet import Scrublet, get_knn_graph
from scrublet.helper_functions import _query_annoy
from test_pipeline import make_counts


OPTIONS = dict(use_approx_neighbors=False, min_counts=1, min_cells=2,
               min_gene_variability_pctl=50, n_prin_comps=8, verbose=False)


@pytest.mark.parametrize('subsampling', [1.0, 0.6])
def test_repeat_run_matches_first_and_fresh_model(subsampling):
    options = dict(OPTIONS, synthetic_doublet_umi_subsampling=subsampling)
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    first = model.scrub_doublets(**options)[0].copy()
    gene_filter = model._gene_filter.copy()
    parents = model.doublet_parents_.copy()
    assert_array_equal(model.scrub_doublets(**options)[0], first)
    assert_array_equal(model._gene_filter, gene_filter)
    assert_array_equal(model.doublet_parents_, parents)
    changed = dict(options, min_gene_variability_pctl=30)
    fresh = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    assert_array_equal(model.scrub_doublets(**changed)[0],
                       fresh.scrub_doublets(**changed)[0])
    assert_array_equal(model._gene_filter, fresh._gene_filter)
    assert model._E_obs_raw.shape == (120, 160)


def test_input_is_owned_and_previous_parent_results_are_cleared():
    counts = make_counts()
    model = Scrublet(counts, n_neighbors=5, random_state=4)
    original = counts.toarray()
    counts.data[:] = 0
    assert_array_equal(model._E_obs_raw.toarray(), original)
    model.scrub_doublets(**OPTIONS, get_doublet_neighbor_parents=True)
    assert hasattr(model, 'doublet_neighbor_parents_')
    model.scrub_doublets(**OPTIONS)
    assert not hasattr(model, 'doublet_neighbor_parents_')


def test_failed_threshold_does_not_leave_old_threshold_or_rates(monkeypatch):
    import skimage.filters
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    model.scrub_doublets(**OPTIONS)
    model.call_doublets(threshold=0.15, verbose=False)
    assert hasattr(model, 'z_scores_')

    def fail(*args, **kwargs):
        raise RuntimeError('no bimodal histogram')

    monkeypatch.setattr(skimage.filters, 'threshold_minimum', fail)
    model.call_doublets(verbose=False)
    assert model.predicted_doublets_ is None
    for name in ('threshold_', 'z_scores_', 'detected_doublet_rate_',
                 'detectable_doublet_fraction_', 'overall_doublet_rate_'):
        assert not hasattr(model, name)


def test_pipeline_does_not_change_global_random_state():
    state = np.random.get_state()
    model = Scrublet(make_counts(), n_neighbors=5, random_state=4)
    model.scrub_doublets(**OPTIONS, synthetic_doublet_umi_subsampling=0.6)
    after = np.random.get_state()
    assert state[0] == after[0]
    assert_array_equal(state[1], after[1])
    assert state[2:] == after[2:]


def test_simulation_and_subsampling_preserve_legacy_random_sequence():
    counts = make_counts()
    model = Scrublet(counts, random_state=4)
    model.simulate_doublets(synthetic_doublet_umi_subsampling=0.6)
    rng = np.random.RandomState(4)
    parents = rng.randint(0, 120, size=(240, 2))
    assert_array_equal(model.doublet_parents_, parents)
    original = counts[parents[:, 0]] + counts[parents[:, 1]]
    totals = np.asarray(counts.sum(axis=1)).ravel()[parents].sum(axis=1)
    rng = np.random.RandomState(4)
    original.data = rng.binomial(np.round(original.data).astype(int), 0.6)
    current = np.asarray(original.sum(axis=1)).ravel()
    expected_totals = current + rng.binomial(np.round(totals - current).astype(int), 0.6)
    assert_array_equal(model._E_sim.toarray(), original.toarray())
    assert_array_equal(model._total_counts_sim, expected_totals)


@pytest.mark.parametrize('counts,totals', [
    (np.empty((0, 3)), None), (np.empty((3, 0)), None),
    ([[-1, 2]], None), ([[np.nan, 2]], None), ([[np.inf, 2]], None),
    ([[0, 0]], None), ([[1, 2]], [0]), ([[1, 2]], [np.nan]),
    ([[1, 2]], [2, 3]), ([[1, 2]], [[3]]),
    ([[1 + 2j, 3]], None),
])
def test_invalid_counts_rejected(counts, totals):
    with pytest.raises(ValueError):
        Scrublet(counts, total_counts=totals)


@pytest.mark.parametrize('jobs', [1, 2, -1])
def test_annoy_queries_identical_on_same_index(jobs):
    annoy = pytest.importorskip('annoy')
    x = np.random.RandomState(7).normal(size=(600, 8))
    index = annoy.AnnoyIndex(8, 'euclidean')
    index.set_seed(7)
    for i, row in enumerate(x):
        index.add_item(i, row.tolist())
    index.build(10)
    expected = np.array([index.get_nns_by_item(i, 12)[1:] for i in range(len(x))])
    assert_array_equal(_query_annoy(index, len(x), 11, jobs if jobs > 0 else 4), expected)


@pytest.mark.parametrize('approx', [False, True])
def test_identical_points_exclude_self_by_index(approx):
    x = np.zeros((300, 3))
    neighbors = get_knn_graph(x, k=5, approx=approx, n_jobs=2, return_edges=False)
    assert neighbors.shape == (300, 5)
    assert not np.any(neighbors == np.arange(300)[:, None])


def test_query_keeps_first_neighbor_when_self_is_not_first():
    class Index:
        def get_nns_by_item(self, i, n, search_k):
            return [(i + 1) % 5, i, (i + 2) % 5]

    neighbors = _query_annoy(Index(), 5, 2)
    assert_array_equal(neighbors[:, 0], (np.arange(5) + 1) % 5)
    assert not np.any(neighbors == np.arange(5)[:, None])


@pytest.mark.parametrize('options', [dict(k=0), dict(k=3), dict(n_jobs=0),
                                    dict(n_trees=0), dict(search_k=0)])
def test_invalid_knn_parameters(options):
    parameters = dict(k=1, return_edges=False)
    parameters.update(options)
    with pytest.raises(ValueError):
        get_knn_graph(np.ones((3, 2)), **parameters)


def test_short_annoy_results_rejected():
    class Index:
        def get_nns_by_item(self, i, n, search_k):
            return [i]

    with pytest.raises(ValueError, match='too few neighbors'):
        _query_annoy(Index(), 5, 2)


@pytest.mark.parametrize('approx', [False, True])
def test_parallel_pipeline_matches_serial(approx):
    models = [Scrublet(make_counts(), n_neighbors=5, random_state=4, n_jobs=jobs)
              for jobs in (1, 4)]
    for model in models:
        model.scrub_doublets(**dict(OPTIONS, use_approx_neighbors=approx),
                             get_doublet_neighbor_parents=True)
    assert_array_equal(models[0].doublet_scores_obs_, models[1].doublet_scores_obs_)
    assert_array_equal(models[0].doublet_errors_sim_, models[1].doublet_errors_sim_)


def test_knn_options_are_forwarded(monkeypatch):
    module = importlib.import_module('scrublet.scrublet')
    model = Scrublet(make_counts(), n_neighbors=5, n_jobs=3,
                    annoy_n_trees=12, annoy_search_k=500)
    seen = {}

    def knn(x, **kwargs):
        seen.update(kwargs)
        return np.tile(np.arange(kwargs['k']), (len(x), 1))

    monkeypatch.setattr(module, 'get_knn_graph', knn)
    model.scrub_doublets(**OPTIONS)
    assert seen['n_jobs'] == 3
    assert seen['n_trees'] == 12
    assert seen['search_k'] == 500
