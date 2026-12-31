# Statistically Validated Hierarchical Clustering (SVHC)

SVHC identifies statistically supported groups at different levels of a dendrogram. For each internal node, it tests how often resampling the observations reverses the order of the node’s merge distance and its parent’s merge distance. The resulting groups can be nested.

[Method paper](https://doi.org/10.1016/j.physa.2022.126933) · [Example notebook](examples/SVHC.ipynb) · [Benchmarks](benchmarks/RESULTS.md)

## Installation

From the repository root, run the following command in a Python 3.9+ virtual environment.

```sh
python -m pip install .
```

The build uses Cython and a C compiler for the optional native extension. SVHC uses NumPy when the extension is unavailable.

## Quick start

In Python, **each row is an object and each column is an observation**. This example simulates 100 objects with 500 observations from the included factor model.

```python
from importlib.resources import files

import numpy as np
import svhc

np.random.seed(42)
loadings = np.loadtxt(files("svhc") / "example" / "pattern_example.dat")
X, reference = svhc.CREATE_DATA(loadings, T=500)

result = svhc.Find_ValidatedCluster(X, Nt=1000, ncpu=4, random_state=42)
groups = result["validated"]
print([len(group) for group in groups])
# [100, 70, 30, 25, 10, 7, 5, 5]

svhc.DendroAndCorrDist(X, groups, result["dendrogram"])
```

The eight groups in this example match the factor model, including the root. A group can contain other groups, so their sizes need not sum to 100.

| Result | Contents |
| --- | --- |
| `validated` | Groups of zero-based object indices, largest first. The root is always included. |
| `pvalues` | Raw p-values keyed by group. The root has no parent and its p-value is `NaN`. |
| `dendrogram` | The two children of each internal node. Pass it back as `dendrogram=` to reuse the tree with the same object order. |

To filter a correlation matrix using the validated groups, run `svhc.FiltMatrix(np.corrcoef(X), groups)`.

## Validation options

- `Nt=1000` draws 1,000 bootstrap samples. `Nt=0` uses the analytical approximation for the difference between mean correlations.
- `method` controls linkage. Choose `"average"` (default), `"single"` or `"complete"`. The analytical test always compares means.
- `metric` selects `"pearson"` (default) or `"spearman"`. With missing values, correlations use observations available for each pair.
- `alpha=0.05` sets the false discovery rate (FDR) threshold.
- `ncpu` controls the number of workers. An integer `random_state` reproduces the same simple bootstrap draws across worker counts. Omitting it respects `np.random.seed`.
- `bootstrap="meboot"` uses the external MEBOOT sampler. It requires complete data and does not accept `random_state`.

### Change to analytical results since 0.42

Version 0.42 applied the FDR thresholds to analytical p-values in tree traversal order. SVHC now ranks p-values from smallest to largest before thresholding in both modes. This can change the groups selected with `Nt=0`. The bootstrap already ranked p-values and retains its previous behavior.

## Command line

The CLI reads headerless TSV or CSV files with **one object per column** by default. Use `--row 1` for the Python orientation.

```sh
svhc_benchmark svhc/example/pattern_example.dat 500 demo --seed 42
svhc demo_dataSeries_benchmark.dat 1000 demo --ncpu 4 --seed 42
svhc_plot demo_dataSeries_benchmark.dat demo_Validated_Cluster.dat demo_dendrogram.dat demo
```

The clustering command writes the validated groups, p-values, dendrogram and object ordering. The last command saves `demo.pdf`. Use the same `--method` and `--metric` for clustering and plotting.

## Performance

For average linkage with complete data, SVHC uses sums of standardized rows to compute mean cross-correlations. Once the tree is built, the main bootstrap calculation takes O(NT) work per draw for N objects and T observations. The initial tree still requires pairwise correlations.

On an Intel Core i7-11850H with 16 workers, 1,000 Pearson bootstrap draws on 100 objects with 500 observations took **18 ms**, compared with **1.94 s** in version 0.42. These are medians of three complete calls. See the [benchmark report](benchmarks/RESULTS.md) for single-worker results, memory usage and reproduction instructions.

## Citation

Christian Bongiorno, Salvatore Miccichè and Rosario N. Mantegna (2022). [Statistically validated hierarchical clustering: Nested partitions in hierarchical trees](https://doi.org/10.1016/j.physa.2022.126933). *Physica A*, **593**, 126933.

[GPL-3.0 license](LICENSE)
