"""Resampling and linkage comparisons on a fixed SVHC hierarchy."""

from collections import deque
from concurrent.futures import ThreadPoolExecutor
from multiprocessing import cpu_count

import numpy as np

try:
    from ._kernels import average_counts
except ImportError:  # Source checkouts and machines without a C compiler.
    average_counts = None


def correlation(x, metric, missing):
    if missing:
        import pandas as pd
        return pd.DataFrame(x.T).corr(method=metric).to_numpy()
    if metric == "spearman":
        from scipy.stats import rankdata
        # The hypothesis tests in scipy.stats.spearmanr are unused here.
        x = rankdata(x, axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.corrcoef(x)


class _PairwisePearson:
    """Pairwise-complete Pearson correlations for resampled, incomplete data."""

    def __init__(self, x):
        x = np.asarray(x, dtype=np.float64)
        self.mask = np.isfinite(x).astype(float)
        means = np.nanmean(x, axis=1, keepdims=True)
        self.x = np.where(self.mask, x - means, 0)
        self.squared = self.x ** 2

    def distance(self, sel):
        # The sufficient statistics for each pair must use only columns
        # observed in both rows. A single row-wise normalization is invalid.
        weights = np.bincount(sel, minlength=self.x.shape[1])
        valid = self.mask * weights
        overlap = self.mask @ valid.T
        if overlap.min() < 2:
            return None
        sums = self.x @ valid.T
        squares = self.squared @ valid.T
        variance = squares - sums * sums / overlap
        if (variance <= 1e-10 * squares).any():
            return None
        covariance = self.x @ (self.x * weights).T
        covariance -= sums * sums.T / overlap
        covariance /= np.sqrt(variance * variance.T)
        return 1 - covariance


def _postorder(dendrogram):
    """Visit the larger subtree first, without a Python recursion limit."""
    stack = [(max(dendrogram, key=len), False)]
    while stack:
        key, visited = stack.pop()
        if visited:
            yield key
            continue
        stack.append((key, True))
        a, b = dendrogram[key]
        if not len(a) or not len(b) or len(a) + len(b) != len(key):
            raise ValueError("invalid dendrogram split")
        if len(a) < len(b):
            a, b = b, a
        if len(b) > 1:
            stack.append((tuple(b), False))
        if len(a) > 1:
            stack.append((tuple(a), False))


class _Tree:
    """Compile the public tuple-keyed dendrogram once per call."""

    def __init__(self, dendrogram, n):
        keys = list(_postorder(dendrogram))
        self.groups = [(np.asarray(a), np.asarray(b)) for a, b in
                       (dendrogram[k] for k in keys)]
        index = {k: i for i, k in enumerate(keys)}
        self.keys = []
        comparisons = []
        for parent, children in dendrogram.items():
            for child in children:
                if len(child) > 1:
                    key = tuple(child)
                    self.keys.append(key)
                    comparisons.append((index[parent], index[key]))
        self.comparisons = np.asarray(comparisons, dtype=np.intp).reshape(-1, 2)

        # A merge may overwrite its left child: a subtree has only one parent.
        slots = {(i,): i for i in range(n)}
        merges = []
        for key, (a, b) in zip(keys, self.groups):
            if len(a) < len(b):
                a, b = b, a
            left, right = slots.pop(tuple(a)), slots.pop(tuple(b))
            slots[key] = left
            merges.append((left, right, len(a) * len(b), len(a) == 1, len(b) == 1))
        self.merges = np.asarray(merges, dtype=np.intp).reshape(-1, 5)

    def prepare_pairs(self, n):
        # The Cartesian products of the children partition the unordered
        # pairs. Flatten them once, in the memory order of X[a][:, b].
        sizes = self.merges[:, 2]
        self.offsets = np.cumsum(sizes) - sizes
        self.pairs = np.empty(sizes.sum(), dtype=np.intp)
        for start, (a, b) in zip(self.offsets, self.groups):
            block = self.pairs[start:start + len(a) * len(b)]
            np.add(np.asarray(a) * n, np.asarray(b)[:, None],
                   out=block.reshape(len(b), len(a)))

    def matrix_votes(self, distance, method, check_ties=False):
        values = distance.ravel()[self.pairs]
        if method == 'average':
            heights = np.add.reduceat(values, self.offsets) / self.merges[:, 2]
        elif method == 'complete':
            heights = np.maximum.reduceat(values, self.offsets)
        else:
            heights = np.minimum.reduceat(values, self.offsets)
        parent, child = self.comparisons.T
        gap = heights[child] - heights[parent]
        if check_ties and (np.any(np.abs(gap) <= 1e-10) or not np.isfinite(gap).all()):
            return None
        if method == "average" and np.any(np.abs(gap) <= 1e-10):
            return self.reference_votes(distance)
        return gap > 0

    def reference_votes(self, distance):
        # Preserve the strict 0.42 comparison in the presence of roundoff
        # or a constant resampled series.
        heights = np.array([distance[a][:, b].mean() for a, b in self.groups])
        parent, child = self.comparisons.T
        return heights[parent] < heights[child]


def _numpy_average(x, samples, tree, metric):
    """Vectorize across a bounded batch of replicates, with no N x N matrix."""
    z = np.take(x, samples, axis=1)
    if metric == "spearman":
        from scipy.stats import rankdata
        z = rankdata(z, axis=-1)
    means = z.mean(axis=2)
    z -= means[:, :, None]
    norms = np.sqrt(np.einsum("ijk,ijk->ij", z, z))
    unstable = np.any(norms <= 1e-8 * np.abs(means) * np.sqrt(z.shape[2]), axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        z /= norms[:, :, None]
    heights = np.empty((len(samples), len(tree.merges)))
    for i, (left, right, size) in enumerate(tree.merges[:, :3]):
        heights[:, i] = np.einsum("ij,ij->i", z[left], z[right]) / size
        z[left] += z[right]
    parent, child = tree.comparisons.T
    gap = heights[:, parent] - heights[:, child]
    retry = unstable | np.any(~np.isfinite(gap) | (np.abs(gap) <= 1e-10), axis=1)
    return (gap[~retry] > 0).sum(axis=0), retry


def _batches(rng, nt, width, batch):
    for start in range(0, nt, batch):
        size = min(nt - start, batch)
        if rng is None:  # MEBOOT generates its own samples.
            yield range(size)
        else:
            yield np.asarray(rng.choice(width, size=(size, width)), dtype=np.intp)


def _accumulate(worker, batches, workers, size):
    counts = np.zeros(size, dtype=np.int64)
    if workers == 1:
        for batch in batches:
            counts += worker(batch)
    else:
        # Draw on the calling thread, in order, and bound outstanding work.
        with ThreadPoolExecutor(max_workers=workers) as pool:
            pending = deque()
            for batch in batches:
                pending.append(pool.submit(worker, batch))
                if len(pending) >= 2 * workers:
                    counts += pending.popleft().result()
            for future in pending:
                counts += future.result()
    return counts


def bootstrap_pvalues(x, dendrogram, nt, ncpu, method, metric, bootstrap,
                      missing, random_state):
    n, width = x.shape
    tree = _Tree(dendrogram, n)
    if not tree.keys:
        return []
    if ncpu == 0:
        raise ValueError("ncpu cannot be zero")
    workers = 1 if ncpu is None else ncpu
    if workers < 0:
        workers = max(1, cpu_count() + 1 + workers)
    workers = min(nt, workers)
    batch = min(128, (nt + workers - 1) // workers,
                max(1, 2**20 // (width * workers)))

    if bootstrap == "meboot":
        from meboot import MEBOOT
        sampler = MEBOOT(x)
        rng = None
    elif random_state is None:
        rng = np.random
    elif isinstance(random_state, (int, np.integer)):
        rng = np.random.RandomState(random_state)
    else:
        rng = random_state

    if method == "average" and not missing and bootstrap == "simple":
        data = np.ascontiguousarray(x, dtype=np.float64)
        if average_counts is not None:
            order, ties = None, False
            if metric == "spearman":
                order = np.argsort(x, axis=1)
                ordered = np.take_along_axis(x, order, axis=1)
                ties = np.any(ordered[:, 1:] == ordered[:, :-1])
                del ordered
        else:
            batch = min(batch, max(1, 2**24 // data.nbytes))

        def worker(samples):
            if average_counts is None:
                counts, retry = _numpy_average(data, samples, tree, metric)
            else:
                counts, retry = average_counts(data, samples, tree.merges,
                                               tree.comparisons, order, ties)
            for i in np.flatnonzero(retry):
                distance = 1.0 - correlation(x[:, samples[i]], metric, False)
                counts += tree.reference_votes(distance)
            return counts
    else:
        tree.prepare_pairs(n)
        pairwise = None
        if missing and metric == "pearson":
            # Use pandas for data with a large offset relative to its spread.
            if np.all(np.abs(np.nanmean(x, axis=1)) <= 1e4 * np.nanstd(x, axis=1)):
                pairwise = _PairwisePearson(x)

        def worker(samples):
            counts = np.zeros(len(tree.keys), dtype=np.int64)
            for sel in samples:
                votes = None
                if pairwise is not None:
                    distance = pairwise.distance(sel)
                    if distance is not None:
                        votes = tree.matrix_votes(distance, method, check_ties=True)
                if votes is None:
                    xb = sampler.bootstrap() if rng is None else x[:, sel]
                    distance = 1.0 - correlation(xb, metric, missing)
                    votes = tree.matrix_votes(distance, method)
                counts += votes
            return counts

    batches = _batches(rng, nt, width, batch)
    counts = _accumulate(worker, batches, workers, len(tree.keys))
    return sorted(zip(counts / nt, tree.keys))
