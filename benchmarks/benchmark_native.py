"""Run from an installed checkout: python benchmarks/benchmark_native.py.

Kernel baselines reproduce the original implementation. Pipeline timings compare
the new C backend with its NumPy/SciPy fallback, not with the original release.
"""

import argparse
import importlib.util
import json
import platform
from pathlib import Path
import statistics
import sys
import time

import numpy as np
import scipy
from scipy import sparse
from threadpoolctl import threadpool_limits

from scrublet import Scrublet, _backend


def legacy_moments(matrix):
    mean = matrix.mean(axis=0).A.squeeze()
    squared = matrix.copy()
    squared.data **= 2
    return mean, squared.mean(axis=0).A.squeeze() - mean**2


def legacy_scale(matrix, factors):
    diagonal = sparse.lil_matrix((matrix.shape[0], matrix.shape[0]))
    diagonal.setdiag(factors)
    return (diagonal * matrix).tocsc()


def legacy_scores(neighbors, n_obs, n_sim):
    labels = np.r_[np.zeros(n_obs, dtype=int), np.ones(n_sim, dtype=int)]
    mask = labels[neighbors] == 1
    n_sim_neigh = mask.sum(1)
    n_obs_neigh = mask.shape[1] - n_sim_neigh
    nd = n_sim_neigh.astype(float)
    ns = n_obs_neigh.astype(float)
    rho, stdev = 0.1, 0.02
    r = n_sim / float(n_obs)
    k = float(neighbors.shape[1])
    q = (nd + 1) / (k + 2)
    scores = q * rho / r / (1 - rho - q * (1 - rho - rho / r))
    se_q = np.sqrt(q * (1 - q) / (k + 3))
    errors = q * rho / r / (1 - rho - q * (1 - rho - rho / r))**2 * np.sqrt(
        (se_q / q * (1 - rho))**2 + (stdev / rho * (1 - q))**2)
    return scores, errors


def timed(function, repeats):
    function()  # warm up imports, allocators, and numerical libraries
    samples = []
    for _ in range(repeats):
        start = time.perf_counter()
        function()
        samples.append(time.perf_counter() - start)
    return statistics.median(samples)


def compare(name, baseline, accelerated, repeats):
    old, new = baseline(), accelerated()
    if sparse.issparse(old):
        difference = old - new
        np.testing.assert_allclose(difference.data, 0, atol=1e-10)
    else:
        np.testing.assert_allclose(new, old, rtol=1e-10, atol=1e-12)
    old_time = timed(baseline, repeats)
    new_time = timed(accelerated, repeats)
    return {'name': name, 'baseline_seconds': old_time,
            'c_seconds': new_time, 'speedup': old_time / new_time}


def pipeline(counts, native, model_class=Scrublet):
    saved = _backend._native
    try:
        _backend._native = native
        model = model_class(counts, random_state=17)
        model.scrub_doublets(use_approx_neighbors=True, n_prin_comps=20,
                             svd_solver='randomized', verbose=False)
        return model.doublet_scores_obs_
    finally:
        _backend._native = saved


def paired_times(baseline, accelerated, repeats):
    """Alternate order to reduce bias from sustained CPU load."""
    samples = [[], []]
    for i in range(repeats):
        for index in ((0, 1) if i % 2 == 0 else (1, 0)):
            start = time.perf_counter()
            (baseline if index == 0 else accelerated)()
            samples[index].append(time.perf_counter() - start)
    return tuple(statistics.median(values) for values in samples)


def load_baseline(path):
    directory = Path(path).resolve()
    name = '_scrublet_benchmark_baseline'
    spec = importlib.util.spec_from_file_location(
        name, directory / '__init__.py', submodule_search_locations=[str(directory)])
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module.Scrublet


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, default=10000)
    parser.add_argument('--genes', type=int, default=2000)
    parser.add_argument('--density', type=float, default=0.05)
    parser.add_argument('--neighbors', type=int, default=150)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--pipeline', action='store_true')
    parser.add_argument('--baseline-source',
                        help='optional path to an original src/scrublet directory; implies --pipeline')
    args = parser.parse_args()
    if _backend._native is None:
        parser.error('build the C extension before benchmarking')
    if min(args.cells, args.genes, args.repeats) <= 0 or args.neighbors < 0:
        parser.error('dimensions and repeats must be positive; neighbors nonnegative')
    rng = np.random.RandomState(42)
    counts = sparse.random(args.cells, args.genes, density=args.density,
                           format='csc', random_state=rng,
                           data_rvs=lambda n: rng.poisson(2, size=n).astype(float))
    counts.eliminate_zeros()
    totals = np.asarray(counts.sum(axis=1)).ravel()
    factors = 1e4 / np.maximum(totals, 1)
    n_sim = 2 * args.cells
    neighbors = rng.randint(0, args.cells + n_sim,
                            size=(args.cells + n_sim, args.neighbors))
    parents = rng.randint(0, args.cells, size=(n_sim, 2))
    with threadpool_limits(limits=1):
        results = [
            compare('pair_simulation',
                    lambda: counts[parents[:, 0]] + counts[parents[:, 1]],
                    lambda: _backend.simulate_pairs(counts, parents), args.repeats),
            compare('sparse_moments', lambda: legacy_moments(counts),
                    lambda: _backend.sparse_moments(counts), args.repeats),
            compare('row_normalization', lambda: legacy_scale(counts, factors),
                    lambda: _backend.scale_rows(counts, factors), args.repeats),
            compare('doublet_scores', lambda: legacy_scores(neighbors, args.cells, n_sim),
                    lambda: _backend.doublet_scores(neighbors, args.cells, n_sim, 0.1, 0.02),
                    args.repeats),
        ]
        if args.pipeline or args.baseline_source:
            native = _backend._native
            expected = pipeline(counts, None)
            actual = pipeline(counts, native)
            np.testing.assert_allclose(actual, expected, rtol=1e-10)
            fallback_time, c_time = paired_times(
                lambda: pipeline(counts, None), lambda: pipeline(counts, native), args.repeats)
            results.append({'name': 'pipeline_vs_new_python_fallback',
                            'baseline_seconds': fallback_time, 'c_seconds': c_time,
                            'speedup': fallback_time / c_time})
            if args.baseline_source:
                original = load_baseline(args.baseline_source)
                expected = pipeline(counts, None, original)
                np.testing.assert_allclose(actual, expected, rtol=1e-10)
                old_time, c_time = paired_times(
                    lambda: pipeline(counts, None, original),
                    lambda: pipeline(counts, native), args.repeats)
                results.append({'name': 'pipeline_vs_original_source',
                                'baseline_seconds': old_time, 'c_seconds': c_time,
                                'speedup': old_time / c_time})
    print(json.dumps({'python': platform.python_version(), 'platform': platform.platform(),
                      'numpy': np.__version__, 'scipy': scipy.__version__,
                      'workload': vars(args), 'nnz': counts.nnz,
                      'blas_threads': 1, 'results': results}, indent=2))


if __name__ == '__main__':
    main()
