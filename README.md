# Statistically Validated Hierarchical Clustering (SVHC)

SVHC tests whether the separation of two child clusters persists when the observations are resampled. It returns a dendrogram, a p-value per tested internal node and the clusters retained after multiple testing.

This development branch starts from the [Python 3 release on PyPI](https://pypi.org/project/svhc/0.42/). Its public Python entry points match version 0.42. The older GitHub master used Python 2 and a different return type.

## Install from this checkout

Use a virtual environment with Python 3.9 or newer.

```sh
python -m pip install .
```

The build uses Cython and a C compiler for an optional native kernel. A NumPy implementation is available when the extension is absent. To work on the source, install with `python -m pip install -e .` and rebuild after changing the Cython file.

## Run SVHC in Python

Rows are objects and columns are observations. This example generates data from the included factor model.

```python
from importlib.resources import files
import numpy as np
import svhc

np.random.seed(42)
loadings = np.loadtxt(files("svhc") / "example" / "pattern_example.dat")
X, reference = svhc.CREATE_DATA(loadings, T=500)
result = svhc.Find_ValidatedCluster(X, Nt=1000, ncpu=4, random_state=42)
print(result["validated"])
print(result["pvalues"])
svhc.DendroAndCorrDist(X, result["validated"], result["dendrogram"])
filtered = svhc.FiltMatrix(np.corrcoef(X), result["validated"])
```

- The default is average linkage with Pearson correlations and a simple bootstrap. Other choices are `method="single"`, `method="complete"` and `metric="spearman"`.
- `Nt` sets the number of resamples. `Nt=0` uses the analytical approximation for the difference between **mean** correlations, as in 0.42.
- `alpha` defaults to 0.05. The root is always included, with a NaN p-value.
- `ncpu` controls the number of worker threads. For the simple bootstrap, `random_state` accepts a seed or a NumPy random generator. With the default `None`, `np.random.seed` continues to work. A seed gives the same resamples across thread counts.
- NaNs trigger pairwise-complete correlations. Each pair needs enough common observations and nonzero variance. The optional `bootstrap="meboot"` uses the external MEBOOT sampler, which does not support missing values or the new seed argument.
- Pass a previous `result["dendrogram"]` as `dendrogram=` to test a fixed tree with the same object order.

### Statistical compatibility

The default threshold calculation intentionally preserves 0.42, including its strict first comparison. The bootstrap sorts p-values before thresholding. The analytical path retains tree traversal order, which can select a different set of clusters from applying the same rule to sorted p-values. Consider this distinction before interpreting analytical results. Numerical differences can be larger for nearly identical series, where the variance of a contrast approaches zero.

## Command line

Input is a headerless, tab- or comma-separated file with one object per **column**. Use `--row 1` for one object per row. The three commands below use the same file orientation.

```sh
svhc_benchmark svhc/example/pattern_example.dat 500 demo --seed 42
svhc demo_dataSeries_benchmark.dat 1000 demo --ncpu 4 --seed 42
svhc_plot demo_dataSeries_benchmark.dat demo_Validated_Cluster.dat demo_dendrogram.dat demo
```

The clustering command also writes `demo_pvalues.dat` and `demo_ordering.dat`. The last command creates `demo.pdf`. If you change the linkage or correlation metric, pass the same options to the clustering and plotting commands.

## Performance and verification

For a fixed hierarchy, the average cross-correlation of two subtrees is the scalar product of their sums of standardized rows divided by the product of their sizes. The ordinary average-linkage bootstrap uses this identity to reduce the main calculation from O(N²T) to O(NT) per draw, for N objects and T observations. The initial hierarchy still needs the pairwise correlations. Near ties and degenerate resamples are checked with the original matrix calculation.

The native kernel uses multiplicities of resampled columns and a postorder traversal. It keeps O(T log N) working space for subtree sums per worker, in addition to the data, tree, bounded draw batches and comparison buffers. Spearman ranks are recomputed from each draw's multiplicities, including midranks for ties. For the analytical variance, a matrix contraction replaces the sum over pairs of edges.

```sh
python -m pip install pytest
python -m pytest -q
python -m benchmarks.compare --objects 1000 --observations 500 --nt 100 --ncpu 4
```

See [benchmark results and reproduction instructions](benchmarks/RESULTS.md). The comparison against 0.42 checks the entire dendrogram, all p-values and the ordered list of validated clusters.
