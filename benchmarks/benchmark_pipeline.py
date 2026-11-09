"""Measure full-pipeline time and peak process RSS in fresh child processes.

Example: python benchmarks/benchmark_pipeline.py --jobs 1 4 8 --repeats 3
On Linux, /proc/self/status VmHWM includes imports, input, and pipeline allocations.
Input generation happens in the parent so it does not inflate worker peak RSS.
"""
import argparse
import importlib
import inspect
import json
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import tempfile
import time
import warnings

import numpy as np
from scipy import sparse
from threadpoolctl import threadpool_limits

from scrublet import Scrublet
from benchmark_native import load_baseline


def worker(args):
    counts = sparse.load_npz(args.input)
    cls = load_baseline(args.baseline_source) if args.mode == 'baseline' else Scrublet
    package = importlib.import_module(cls.__module__.rsplit('.', 1)[0])
    constructor = dict(random_state=17)
    if 'n_jobs' in inspect.signature(cls).parameters:
        constructor['n_jobs'] = args.worker_jobs
    options = dict(n_prin_comps=args.components, svd_solver='arpack', verbose=False)
    if args.mode == 'sparse':
        options['memory_efficient'] = True
    with threadpool_limits(limits=1), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        start = time.perf_counter()
        model = cls(counts, **constructor)
        model.scrub_doublets(**options)
        seconds = time.perf_counter() - start
        # ru_maxrss can retain the parent's pre-exec high-water mark on Linux.
        # VmHWM belongs to this worker's current address space instead.
        with open('/proc/self/status') as status:
            peak_kib = next(float(line.split()[1]) for line in status
                            if line.startswith('VmHWM:'))
    peak_mib = peak_kib / 1024
    np.savez(args.output, scores=model.doublet_scores_obs_,
             sim_scores=model.doublet_scores_sim_, parents=model.doublet_parents_,
             genes=model._gene_filter,
             predictions=(model.predicted_doublets_ if model.predicted_doublets_ is not None
                          else np.empty(0, dtype=bool)))
    print(json.dumps(dict(seconds=seconds, peak_rss_mib=peak_mib,
                         backend=getattr(package, 'get_backend', lambda: 'legacy')(),
                         warnings=sorted(set(str(w.message) for w in caught)))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, default=10000)
    parser.add_argument('--genes', type=int, default=2000)
    parser.add_argument('--density', type=float, default=0.05)
    parser.add_argument('--components', type=int, default=30)
    parser.add_argument('--jobs', type=int, nargs='+', default=[1, 4])
    parser.add_argument('--modes', nargs='+', choices=['dense', 'sparse'], default=['dense', 'sparse'])
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--baseline-source')
    parser.add_argument('--worker', action='store_true', help=argparse.SUPPRESS)
    parser.add_argument('--input', help=argparse.SUPPRESS)
    parser.add_argument('--output', help=argparse.SUPPRESS)
    parser.add_argument('--mode', help=argparse.SUPPRESS)
    parser.add_argument('--worker-jobs', type=int, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if sys.platform != 'linux':
        parser.error('peak RSS measurement requires Linux /proc/self/status')
    if args.worker:
        worker(args)
        return
    if min(args.cells, args.genes, args.components, args.repeats) <= 0:
        parser.error('dimensions, components, and repeats must be positive')
    if not 0 < args.density <= 1 or 0 in args.jobs:
        parser.error('density must be in (0, 1]; jobs must be nonzero')
    configs = [('baseline', 1)] if args.baseline_source else []
    configs += [(mode, jobs) for mode in args.modes for jobs in args.jobs]
    samples = {config: [] for config in configs}
    validation = {}
    reference = None
    dense_reference = None
    with tempfile.TemporaryDirectory(prefix='scrublet-pipeline-') as directory:
        matrix_path = str(Path(directory) / 'counts.npz')
        rng = np.random.RandomState(42)
        counts = sparse.random(args.cells, args.genes, density=args.density,
                               format='csc', random_state=rng,
                               data_rvs=lambda n: rng.poisson(2, size=n).astype(float))
        counts.eliminate_zeros()
        sparse.save_npz(matrix_path, counts)
        nnz = counts.nnz
        for repeat in range(args.repeats):
            # Alternate measurement order; each run gets a fresh process.
            order = configs if repeat % 2 == 0 else configs[::-1]
            for mode, jobs in order:
                output = str(Path(directory) / 'result.npz')
                command = [sys.executable, str(Path(__file__).resolve()), '--worker',
                           '--input', matrix_path, '--output', output, '--mode', mode,
                           '--worker-jobs', str(jobs), '--components', str(args.components)]
                if args.baseline_source:
                    command += ['--baseline-source', args.baseline_source]
                completed = subprocess.run(command, capture_output=True, text=True)
                if completed.returncode:
                    raise RuntimeError(completed.stderr or completed.stdout)
                # Older versions can print threshold warnings even with verbose=False.
                record = json.loads(completed.stdout.strip().splitlines()[-1])
                samples[(mode, jobs)].append(record)
                with np.load(output) as result:
                    actual = {key: result[key] for key in result.files}
                if reference is None:
                    reference = actual
                np.testing.assert_array_equal(actual['parents'], reference['parents'])
                np.testing.assert_array_equal(actual['genes'], reference['genes'])
                difference = np.max(np.abs(actual['scores'] - reference['scores']))
                sim_difference = np.max(np.abs(actual['sim_scores'] - reference['sim_scores']))
                disagreement = np.count_nonzero((actual['scores'] > 0.15) !=
                                                (reference['scores'] > 0.15))
                key = '{}_jobs_{}'.format(mode, jobs)
                previous = validation.get(key, dict(max_abs_score_difference=0,
                                                    max_abs_sim_score_difference=0,
                                                    differing_observed_scores=0,
                                                    differing_simulated_scores=0,
                                                    automatic_threshold_disagreements=0,
                                                    fixed_threshold_disagreements=0))
                automatic_disagreements = (
                    int(np.count_nonzero(actual['predictions'] != reference['predictions']))
                    if actual['predictions'].shape == reference['predictions'].shape else None)
                validation[key] = dict(
                    max_abs_score_difference=max(float(difference), previous['max_abs_score_difference']),
                    max_abs_sim_score_difference=max(float(sim_difference), previous['max_abs_sim_score_difference']),
                    differing_observed_scores=max(int(np.count_nonzero(~np.isclose(
                        actual['scores'], reference['scores'], rtol=1e-10, atol=1e-12))),
                        previous['differing_observed_scores']),
                    differing_simulated_scores=max(int(np.count_nonzero(~np.isclose(
                        actual['sim_scores'], reference['sim_scores'], rtol=1e-10, atol=1e-12))),
                        previous['differing_simulated_scores']),
                    automatic_threshold_disagreements=(
                        max(automatic_disagreements, previous['automatic_threshold_disagreements'])
                        if automatic_disagreements is not None and previous['automatic_threshold_disagreements'] is not None
                        else None),
                    fixed_threshold_disagreements=max(int(disagreement), previous['fixed_threshold_disagreements']))
                if mode == 'dense':
                    if dense_reference is None:
                        dense_reference = actual
                    # Parallel queries must preserve the current serial results.
                    # Old code can include self for tied coordinates; record those
                    # intentional corrections against the baseline above.
                    np.testing.assert_allclose(actual['scores'], dense_reference['scores'], rtol=1e-10)
                    np.testing.assert_allclose(actual['sim_scores'], dense_reference['sim_scores'], rtol=1e-10)
                print('{} repeat {}: {:.3f}s, {:.1f} MiB'.format(
                    key, repeat + 1, record['seconds'], record['peak_rss_mib']),
                    file=sys.stderr, flush=True)
    results = []
    for (mode, jobs), records in samples.items():
        key = '{}_jobs_{}'.format(mode, jobs)
        results.append(dict(mode=mode, n_jobs=jobs,
                            median_seconds=statistics.median(r['seconds'] for r in records),
                            median_peak_rss_mib=statistics.median(r['peak_rss_mib'] for r in records),
                            max_peak_rss_mib=max(r['peak_rss_mib'] for r in records),
                            validation=validation[key], samples=records))
    print(json.dumps(dict(python=platform.python_version(), platform=platform.platform(),
                          workload=vars(args), nnz=nnz, matrix_seed=42, pipeline_seed=17,
                          blas_threads=1, peak_rss_source='/proc/self/status VmHWM',
                          results=results), indent=2))


if __name__ == '__main__':
    main()
