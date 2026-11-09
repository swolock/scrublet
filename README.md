# Scrublet
**S**ingle-**C**ell **R**emover of Do**ublet**s  
  
Python code for identifying doublets in single-cell RNA-seq data. For details and validation of the method, see our paper in [Cell Systems](https://www.sciencedirect.com/science/article/pii/S2405471218304745) or the preprint on [bioRxiv](https://www.biorxiv.org/content/early/2018/07/09/357368).

#### Quick start:
For a typical workflow, including interpretation of predicted doublet scores, see the example [notebook](./examples/scrublet_basics.ipynb).  
  
Given a raw (unnormalized) UMI counts matrix `counts_matrix` with cells as rows and genes as columns, calculate a doublet score for each cell: 
```python
import scrublet as scr
scrub = scr.Scrublet(counts_matrix)
doublet_scores, predicted_doublets = scrub.scrub_doublets()
```
`scr.scrub_doublets()` simulates doublets from the observed data and uses a k-nearest-neighbor classifier to calculate a continuous `doublet_score` (between 0 and 1) for each transcriptome. The score is automatically thresholded to generate `predicted_doublets`, a boolean array that is `True` for predicted doublets and `False` otherwise. 

#### Best practices:  
- When working with data from multiple samples, run Scrublet on each sample separately. Because Scrublet is designed to detect technical doublets formed by the random co-encapsulation of two cells, it may perform poorly on merged datasets where the cell type proportions are not representative of any single sample. 
- Check that the doublet score threshold is reasonable (in an ideal case, separating the two peaks of a bimodal simulated doublet score histogram, as in [this example](./examples/scrublet_basics.ipynb)), and adjust manually if necessary.
- Visualize the doublet predictions in a 2-D embedding (e.g., UMAP or t-SNE). Predicted doublets should mostly co-localize (possibly in multiple clusters). If they do not, you may need to adjust the doublet score threshold, or change the pre-processing parameters to better resolve the cell states present in your data.

#### Installation:
To install with PyPI:
```bash
pip install scrublet
```

To install from source:
```bash
git clone https://github.com/swolock/scrublet.git
cd scrublet
pip install -r requirements.txt
pip install --upgrade .
```

#### Native C acceleration:
Source installs build an optional C extension for sparse moments, row
normalization, and Bayesian doublet scoring. The existing Python API is unchanged;
PCA/SVD and nearest-neighbor search continue to use scikit-learn and Annoy.
A C compiler and Python development headers are required to build the extension.
If compilation is unavailable, installation falls back to NumPy/SciPy.

```python
import scrublet as scr
print(scr.get_backend())  # 'c' or 'python'
```

Set `SCRUBLET_DISABLE_NATIVE=1` before installation or import to select the Python
backend. For tests and reproducible benchmarks, see
[the acceleration notes](docs/acceleration.md).

To enable parallel nearest-neighbor queries and centered sparse PCA:

```python
scrub = scr.Scrublet(counts_matrix, n_jobs=4)
doublet_scores, predicted_doublets = scrub.scrub_doublets(memory_efficient=True)
```

`n_jobs` defaults to 1; `-1` uses available CPUs for queries. The optional
`memory_efficient=True` path preserves centering and requires `svd_solver='arpack'`
(the default). It keeps normalized counts sparse and projects cells in blocks.
Repeated calls start from the owned original counts rather than filtering an
already filtered matrix. Integer seeds preserve simulation sequences without
changing NumPy's global random state.

Doublet simulation now merges CSR parent rows directly into its CSC output to
reduce peak memory. Seeded UMI subsampling retains the legacy storage-order path.
The [experimental-label validation report](docs/biological_validation.md) compares
three public cohorts across three seeds. Optimized observed scores and calls
match the original on these cohorts; automatic thresholds can still have low
recall and vary substantially between seeds. Check the score histogram and
interpret calls in the context of the sample.

Precompiled Linux/macOS/Windows wheel builds are configured in
[the wheel workflow](.github/workflows/wheels.yml). It produces CI artifacts
without publishing to PyPI. Runtime NumPy is required to be at least 1.23.5,
consistent with the build requirements.

#### Old versions:
Previous versions can be found [here](./old_versions/).

#### Other doublet detection tools:
[DoubletFinder](https://github.com/chris-mcginnis-ucsf/DoubletFinder)  
[DoubletDecon](https://github.com/EDePasquale/DoubletDecon)  
[DoubletDetection](https://github.com/JonathanShor/DoubletDetection)
