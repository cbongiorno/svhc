"""Statistically Validated Hierarchical Clustering."""

from multiprocessing import cpu_count

import fastcluster
import numpy as np
from scipy.spatial.distance import squareform

from ._analytic import analytic_pvalues
from ._bootstrap import bootstrap_pvalues, correlation


def dist(R, method):
    """Build the public dendrogram in linkage order without recursive flattening."""
    distances = squareform(R, checks=False)
    try:
        linkage = fastcluster.linkage(distances, method=method)
    except ValueError as exc:
        # fastcluster 1.3 passes copy=None for single linkage. NumPy 1.x
        # rejects it in some pre-existing mixed installations.
        if method != "single" or "NoneType copy mode" not in str(exc):
            raise
        from scipy.cluster.hierarchy import single
        linkage = single(distances)
    nodes = [(i,) for i in range(len(R))]
    dendrogram = {}
    for i, j in linkage[:, :2].astype(np.intp):
        left, right = nodes[i], nodes[j]
        key = left + right
        dendrogram[key] = (np.asarray(left), np.asarray(right))
        nodes.append(key)
    return dendrogram


def FDR(PV, alpha, N):
    """Apply the SVHC step-up rule by p-value rank, then include the root."""
    p = np.array([value for value, _ in PV])
    root = tuple(range(N))
    selected = [root]
    if len(p):
        thresholds = np.arange(1, len(p) + 1) * alpha / len(p)
        # Analytical tests arrive in tree order. Rank their probabilities
        # without changing the node mapping or tie order. NaNs sort last
        # and stay in the denominator, but can never pass the threshold.
        order = np.argsort(p, kind="stable")
        passing = np.flatnonzero(p[order] < thresholds)
        if passing.size:
            selected.extend(PV[i][1] for i in order[:passing[-1] + 1])

    values = {key: value for value, key in PV}
    values[root] = np.nan
    return sorted(selected, key=len, reverse=True), values


def Find_ValidatedCluster(X, Nt=1000, alpha=0.05, ncpu=cpu_count(),
                          dendrogram=None, method='average', metric='pearson',
                          bootstrap='simple', *, random_state=None):
    """Validate a hierarchy for an (objects, observations) data matrix.

    Nt is the number of resamples, or zero for the analytical calculation.
    For the simple bootstrap, random_state can be an integer seed, a NumPy
    Generator or RandomState. None respects np.random.seed as in SVHC 0.42.
    ncpu controls bootstrap workers. Use 1 for a sequential calculation.
    The returned dict contains validated, pvalues and dendrogram.
    """
    X = np.asarray(X)
    if X.ndim != 2 or min(X.shape) < 2:
        raise ValueError("X needs at least two objects and two observations")
    if method not in ('average', 'complete', 'single'):
        raise ValueError("method must be 'average', 'complete' or 'single'")
    if metric not in ('pearson', 'spearman'):
        raise ValueError("metric must be 'pearson' or 'spearman'")
    if bootstrap not in ('simple', 'meboot'):
        raise ValueError("bootstrap must be 'simple' or 'meboot'")
    if not isinstance(Nt, (int, np.integer)) or Nt < 0:
        raise ValueError("Nt must be a nonnegative integer")
    missing = np.isnan(X).any()
    if missing and bootstrap == 'meboot':
        raise ValueError("meboot does not accept NaN")
    if bootstrap == 'meboot' and random_state is not None:
        raise ValueError("random_state is supported for the simple bootstrap only")

    if dendrogram is None or Nt == 0:
        distance = 1.0 - correlation(X, metric, missing)
        if dendrogram is None:
            if not np.isfinite(distance).all():
                raise ValueError("undefined correlation: check constant rows or missing data")
            dendrogram = dist(distance, method)

    if Nt == 0:
        pv = analytic_pvalues(distance, X.shape[1], dendrogram)
    else:
        pv = bootstrap_pvalues(X, dendrogram, Nt, ncpu, method, metric,
                               bootstrap, missing, random_state)
    validated, pvalues = FDR([(p, tuple(sorted(k))) for p, k in pv],
                             alpha, X.shape[0])
    return {'validated': validated, 'pvalues': pvalues, 'dendrogram': dendrogram}
