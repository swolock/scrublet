"""Run a fixed, label-blind protocol on public experimentally annotated cohorts.

python -m validation.run_biology --data-dir validation_data --output-dir validation_results/bio \
    --original-source /path/to/original/src/scrublet --previous-source /path/to/720da35/src/scrublet
"""
import argparse
import csv
import hashlib
import importlib
import importlib.metadata
import importlib.util
import inspect
import json
from pathlib import Path
import platform
import statistics
import subprocess
import sys
import time
import warnings

import numpy as np
from scipy import sparse
from sklearn.neighbors import NearestNeighbors
from threadpoolctl import threadpool_limits

from scrublet import Scrublet
from validation.metrics import detection_metrics, neighbor_recall, paired_comparison
from validation.prepare_data import sha256


def load_baseline(path):
    name = '_scrublet_biological_baseline'
    path = Path(path).resolve()
    spec = importlib.util.spec_from_file_location(name, path / '__init__.py',
                                                 submodule_search_locations=[str(path)])
    package = importlib.util.module_from_spec(spec)
    sys.modules[name] = package
    spec.loader.exec_module(package)
    return package.Scrublet


def canonical_digest(matrix):
    matrix = matrix.tocsr(copy=True)
    matrix.sum_duplicates()
    matrix.sort_indices()
    digest = hashlib.sha256()
    for values, dtype in ((np.array(matrix.shape), '<i8'), (matrix.indptr, '<i8'),
                           (matrix.indices, '<i8'), (matrix.data, '<f8')):
        digest.update(np.asarray(values, dtype=dtype).tobytes())
    return digest.hexdigest()


def audit_neighbors(manifold, neighbors, n_obs, seed, protocol):
    start = time.perf_counter()
    k = neighbors.shape[1]
    rng = np.random.RandomState(protocol['audit_seed'])
    query_ids = rng.choice(len(manifold), min(protocol['audit_queries'], len(manifold)), replace=False)
    exact_index = NearestNeighbors(n_neighbors=k + 1, algorithm='brute', n_jobs=1).fit(manifold)
    exact = []
    for offset in range(0, len(query_ids), 128):
        ids = query_ids[offset:offset + 128]
        block = exact_index.kneighbors(manifold[ids], return_distance=False)
        exact.extend([row[row != i][:k] for row, i in zip(block, ids)])
    exact = np.asarray(exact)
    from annoy import AnnoyIndex
    high = AnnoyIndex(manifold.shape[1], 'euclidean')
    high.set_seed(seed)
    for i, row in enumerate(manifold):
        high.add_item(i, row.tolist())
    high.build(protocol['high_recall_n_trees'])
    high_neighbors = []
    for i in query_ids:
        candidates = high.get_nns_by_item(int(i), k + 1)
        high_neighbors.append([j for j in candidates if j != i][:k])
    high_neighbors = np.asarray(high_neighbors)
    return dict(queries=len(query_ids), k=k,
                query_ids_sha256=hashlib.sha256(query_ids.astype('<i8').tobytes()).hexdigest(),
                default_annoy_recall=neighbor_recall(neighbors[query_ids], exact),
                high_recall_annoy_recall=neighbor_recall(high_neighbors, exact),
                default_simulated_fraction_mae=float(np.mean(np.abs(
                    (neighbors[query_ids] >= n_obs).mean(axis=1) - (exact >= n_obs).mean(axis=1)))),
                high_recall_simulated_fraction_mae=float(np.mean(np.abs(
                    (high_neighbors >= n_obs).mean(axis=1) - (exact >= n_obs).mean(axis=1)))),
                audit_seconds=time.perf_counter() - start)


def worker(payload):
    protocol = payload['protocol']
    directory = Path(payload['data_dir']) / payload['dataset']
    manifest = json.loads((directory / 'manifest.json').read_text())
    for filename, key in [('counts.npz', 'counts_sha256'), ('labels.tsv', 'labels_sha256')]:
        if sha256(directory / filename) != manifest[key]:
            raise ValueError('prepared dataset checksum mismatch')
    counts = sparse.load_npz(directory / 'counts.npz')
    cls = load_baseline(payload['source']) if payload.get('source') else Scrublet
    module = importlib.import_module(cls.__module__)
    captured = {}
    graph = module.get_knn_graph

    def capture(x, **kwargs):
        result = graph(x, **kwargs)
        if payload['audit']:
            captured.update(manifold=x, neighbors=result)
        return result

    module.get_knn_graph = capture
    constructor = dict(protocol['model'], random_state=payload['seed'])
    if 'n_jobs' in inspect.signature(cls).parameters:
        constructor['n_jobs'] = payload['n_jobs']
    options = dict(protocol['pipeline'], use_approx_neighbors=not payload['exact'], verbose=False)
    if payload['memory_efficient']:
        options['memory_efficient'] = True
    with threadpool_limits(limits=1), warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        start = time.perf_counter()
        model = cls(counts, **constructor)
        model.scrub_doublets(**options)
        elapsed = time.perf_counter() - start
        peak_mib = None
        if sys.platform == 'linux':
            with open('/proc/self/status') as status:
                peak_mib = next(float(line.split()[1]) / 1024 for line in status if line.startswith('VmHWM:'))
        matrix_digest = canonical_digest(model._E_sim)
        neighbor_audit = (audit_neighbors(captured['manifold'], captured['neighbors'], counts.shape[0],
                                          payload['seed'], protocol['neighbors']) if payload['audit'] else None)
    # Experimental labels never enter the model or the neighbor construction.
    rows = list(csv.DictReader((directory / 'labels.tsv').open(), delimiter='\t'))
    labels = np.array([row['label'] == 'doublet' for row in rows])
    predictions = model.predicted_doublets_
    metrics = detection_metrics(labels, model.doublet_scores_obs_, predictions)
    metrics['fixed_threshold'] = detection_metrics(
        labels, model.doublet_scores_obs_, model.doublet_scores_obs_ > protocol['fixed_threshold'])['classification']
    package = importlib.import_module(cls.__module__.rsplit('.', 1)[0])
    record = dict(dataset=payload['dataset'], config=payload['config'], seed=payload['seed'],
                  seconds=elapsed, peak_rss_mib=peak_mib, metrics=metrics,
                  threshold=float(model.threshold_) if predictions is not None else None,
                  selected_genes=len(model._gene_filter), simulation_sha256=matrix_digest,
                  backend=getattr(package, 'get_backend', lambda: 'legacy')(),
                  warnings=sorted(set(str(item.message) for item in caught)), neighbor_audit=neighbor_audit)
    output = Path(payload['output'])
    np.savez_compressed(output.with_suffix('.npz'), scores=model.doublet_scores_obs_,
                        sim_scores=model.doublet_scores_sim_, errors=model.doublet_errors_obs_,
                        predictions=predictions if predictions is not None else np.empty(0, dtype=bool),
                        parents=model.doublet_parents_, genes=model._gene_filter, labels=labels)
    output.write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
    print(json.dumps(record, allow_nan=False))


def read_arrays(path):
    with np.load(path) as archive:
        return {key: archive[key] for key in archive.files}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, default=Path('validation_data'))
    parser.add_argument('--output-dir', type=Path, default=Path('validation_results/bio'))
    parser.add_argument('--original-source', type=Path)
    parser.add_argument('--previous-source', type=Path)
    parser.add_argument('--n-jobs', type=int, default=8)
    parser.add_argument('--datasets', nargs='+', default=['J293t-dm', 'pbmc-1A-dm', 'pbmc-ch'])
    parser.add_argument('--worker', type=Path, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.worker:
        worker(json.loads(args.worker.read_text()))
        return
    protocol_path = Path(__file__).with_name('protocol.json')
    protocol = json.loads(protocol_path.read_text())
    configs = []
    if args.original_source:
        configs.append(dict(config='original', source=str(args.original_source.resolve()),
                            n_jobs=1, memory_efficient=False, exact=False, audit=False))
    if args.previous_source:
        configs.append(dict(config='previous', source=str(args.previous_source.resolve()),
                            n_jobs=1, memory_efficient=False, exact=False, audit=False))
    configs += [dict(config='current_serial', source=None, n_jobs=1, memory_efficient=False, exact=False, audit=False),
                dict(config='optimized', source=None, n_jobs=args.n_jobs, memory_efficient=True, exact=False, audit=True),
                dict(config='exact', source=None, n_jobs=args.n_jobs, memory_efficient=True, exact=True, audit=False)]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    records, comparisons, manifests = [], [], {}
    for dataset in args.datasets:
        manifest = json.loads((args.data_dir / dataset / 'manifest.json').read_text())
        manifests[dataset] = manifest
        for seed in protocol['seeds']:
            paths = {}
            for config in (configs if seed % 2 == 0 else configs[::-1]):
                if config['exact'] and manifest['shape'][0] > protocol['neighbors']['exact_full_max_cells']:
                    continue
                prefix = args.output_dir / '{}_{}_seed{}'.format(dataset, config['config'], seed)
                output = prefix.with_suffix('.json')
                payload = dict(config, data_dir=str(args.data_dir.resolve()), dataset=dataset, seed=seed,
                               protocol=protocol, output=str(output.resolve()))
                payload_path = prefix.with_suffix('.job.json')
                payload_path.write_text(json.dumps(payload))
                completed = subprocess.run([sys.executable, '-m', 'validation.run_biology',
                                            '--worker', str(payload_path.resolve())],
                                           capture_output=True, text=True)
                if completed.returncode:
                    raise RuntimeError('{} {} seed {} failed:\n{}'.format(
                        dataset, config['config'], seed, completed.stderr or completed.stdout))
                record = json.loads(output.read_text())
                records.append(record)
                paths[config['config']] = output.with_suffix('.npz')
                print('{} {} seed {}: {:.2f}s, AUROC {:.4f}, AP {:.4f}'.format(
                    dataset, config['config'], seed, record['seconds'], record['metrics']['auroc'],
                    record['metrics']['average_precision']), file=sys.stderr, flush=True)
            for reference_name in ('original', 'previous', 'current_serial'):
                if reference_name not in paths:
                    continue
                reference = read_arrays(paths[reference_name])
                for current_name in ('current_serial', 'optimized', 'exact'):
                    if current_name not in paths or current_name == reference_name:
                        continue
                    current = read_arrays(paths[current_name])
                    np.testing.assert_array_equal(reference['labels'], current['labels'])
                    comparison = paired_comparison(reference['labels'], reference, current,
                                                   protocol['fixed_threshold'],
                                                   protocol['bootstrap']['replicates'],
                                                   protocol['bootstrap']['seed'])
                    comparison.update(dataset=dataset, seed=seed, reference=reference_name,
                                      current=current_name,
                                      identical_genes=bool(np.array_equal(reference['genes'], current['genes'])),
                                      identical_parents=bool(np.array_equal(reference['parents'], current['parents'])))
                    limits = protocol['engineering_tolerances']
                    agreement = comparison['automatic_call_agreement']
                    comparison['regression_gate'] = (
                        comparison['delta_auroc'] >= -limits['maximum_auroc_drop']
                        and comparison['delta_average_precision'] >= -limits['maximum_ap_drop']
                        and (agreement is None or agreement >= limits['minimum_automatic_call_agreement']))
                    if agreement is None:
                        comparison['automatic_call_gate'] = 'not_assessable'
                    comparisons.append(comparison)
    groups = []
    for dataset in args.datasets:
        for config in configs:
            subset = [r for r in records if r['dataset'] == dataset and r['config'] == config['config']]
            if not subset:
                continue
            groups.append(dict(dataset=dataset, config=config['config'], runs=len(subset),
                               mean_auroc=statistics.mean(r['metrics']['auroc'] for r in subset),
                               std_auroc=statistics.stdev(r['metrics']['auroc'] for r in subset) if len(subset) > 1 else 0,
                               mean_average_precision=statistics.mean(r['metrics']['average_precision'] for r in subset),
                               std_average_precision=statistics.stdev(r['metrics']['average_precision'] for r in subset) if len(subset) > 1 else 0,
                               median_seconds=statistics.median(r['seconds'] for r in subset),
                               median_peak_rss_mib=statistics.median(r['peak_rss_mib'] for r in subset if r['peak_rss_mib'] is not None)
                               if any(r['peak_rss_mib'] is not None for r in subset) else None))
    root = Path(__file__).resolve().parents[1]
    sources = {str(path.relative_to(root)): sha256(path) for path in
               [root / 'src/scrublet' / name for name in ('scrublet.py', 'helper_functions.py', '_backend.py', '_native.c')]}
    result = dict(protocol=protocol, protocol_sha256=sha256(protocol_path), datasets=manifests,
                  environment=dict(python=platform.python_version(), platform=platform.platform(),
                                   packages={name: importlib.metadata.version(name) for name in
                                             ('numpy', 'scipy', 'scikit-learn', 'annoy')}, blas_threads=1),
                  source_sha256=sources, groups=groups, comparisons=comparisons, runs=records)
    (args.output_dir / 'results.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(groups, indent=2))


if __name__ == '__main__':
    main()
