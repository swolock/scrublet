"""Compare legacy CSC sampling and fused CSR-row/CSC-output simulation.

Each measurement uses a fresh Linux process and /proc/self/status VmHWM.
python -m benchmarks.benchmark_simulation --cells 50000 --genes 2000 --repeats 3
"""
import argparse
import hashlib
import json
from pathlib import Path
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np
from scipy import sparse
from scrublet import _backend


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cells', type=int, default=50000)
    parser.add_argument('--genes', type=int, default=2000)
    parser.add_argument('--density', type=float, default=.05)
    parser.add_argument('--repeats', type=int, default=3)
    parser.add_argument('--worker', choices=['legacy', 'fused'])
    parser.add_argument('--input', type=Path)
    args = parser.parse_args()
    if sys.platform != 'linux':
        parser.error('peak RSS measurement requires Linux /proc')
    if args.worker:
        matrix = sparse.load_npz(args.input).tocsc()
        pairs = np.random.RandomState(17).randint(0, matrix.shape[0], (2 * matrix.shape[0], 2))
        start = time.perf_counter()
        if args.worker == 'legacy':
            result = matrix[pairs[:, 0]] + matrix[pairs[:, 1]]
        else:
            if _backend.get_backend() != 'c':
                raise RuntimeError('fused benchmark requires the C backend')
            result = _backend.simulate_pairs(matrix, pairs)
        seconds = time.perf_counter() - start
        with open('/proc/self/status') as stream:
            peak = next(float(line.split()[1]) / 1024 for line in stream if line.startswith('VmHWM:'))
        result.sum_duplicates()
        result.sort_indices()
        digest = hashlib.sha256()
        for data in (result.data, result.indices, result.indptr):
            digest.update(data.tobytes())
        print(json.dumps(dict(seconds=seconds, peak_rss_mib=peak, sha256=digest.hexdigest(),
                              nnz=result.nnz, dtype=str(result.dtype))))
        return
    rng = np.random.RandomState(42)
    matrix = sparse.random(args.cells, args.genes, density=args.density, format='csc',
                           random_state=rng, data_rvs=lambda n: rng.poisson(2, n).astype(float))
    matrix.eliminate_zeros()
    samples = {'legacy': [], 'fused': []}
    with tempfile.TemporaryDirectory(prefix='scrublet-simulation-') as directory:
        path = Path(directory) / 'counts.npz'
        sparse.save_npz(path, matrix)
        for repeat in range(args.repeats):
            for mode in (['legacy', 'fused'] if repeat % 2 == 0 else ['fused', 'legacy']):
                completed = subprocess.run([sys.executable, '-m', 'benchmarks.benchmark_simulation',
                                            '--worker', mode, '--input', str(path)],
                                           capture_output=True, text=True, check=True)
                samples[mode].append(json.loads(completed.stdout))
    if len({r['sha256'] for group in samples.values() for r in group}) != 1:
        raise AssertionError('simulation outputs differ')
    result = {mode: dict(median_seconds=statistics.median(r['seconds'] for r in rows),
                         median_peak_rss_mib=statistics.median(r['peak_rss_mib'] for r in rows),
                         samples=rows) for mode, rows in samples.items()}
    print(json.dumps(dict(workload=vars(args), input_nnz=matrix.nnz, results=result), indent=2))


if __name__ == '__main__':
    main()
