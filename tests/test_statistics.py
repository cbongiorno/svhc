"""Small, direct references independent of the optimized reductions."""

from concurrent.futures import ThreadPoolExecutor
from itertools import permutations, product

import numpy as np
import pandas as pd
import pytest
from scipy.special import ndtr
from scipy.stats import spearmanr

import svhc
from svhc import _bootstrap
from svhc.main import FDR, dist


def data(kind):
    rng = np.random.RandomState(20)
    x = rng.randn(11, 37)
    x[1:4] += x[0]
    if kind == "ties":
        x = np.round(x)
    if kind == "missing":
        x[rng.rand(*x.shape) < 0.13] = np.nan
    if kind == "duplicate":
        x[:3] = x[4]
    return x


def reference_corr(x, metric):
    if np.isnan(x).any():
        return pd.DataFrame(x.T).corr(method=metric).values
    if metric == "spearman":
        return spearmanr(x.T)[0]
    return np.corrcoef(x)


def reference_bootstrap(x, tree, nt, seed, method, metric):
    """0.42 algorithm: full matrix, individual node reductions, strict test."""
    draws = np.random.RandomState(seed).choice(range(x.shape[1]), size=(nt, x.shape[1]))
    reduce = {"average": np.mean, "single": np.min, "complete": np.max}[method]
    parent = {tuple(c): p for p in tree for c in tree[p] if len(c) > 1}
    counts = dict.fromkeys(parent, 0)
    for draw in draws:
        distance = 1 - reference_corr(x[:, draw], metric)
        height = {k: reduce(distance[a][:, b]) for k, (a, b) in tree.items()}
        for child, p in parent.items():
            counts[child] += height[p] < height[child]
    pv = sorted((v / nt, k) for k, v in counts.items())
    return [(v, tuple(sorted(k))) for v, k in pv]


def reference_analytical(r, nobs, tree):
    """Sum the covariance over all pairs of edges in each contrast."""
    def cov(first, second):
        a, b = first
        c, d = second
        x, y = r[a, b], r[c, d]
        u, v, w, z = r[a, c], r[a, d], r[b, c], r[b, d]
        return (u*z + v*w - y*(u*w + v*z) - x*(w*z + u*v)
                + x*y*(u*u + v*v + w*w + z*z)/2) / nobs

    result = []
    for a, b in tree.values():
        for child in (a, b):
            if len(child) < 2:
                continue
            inside = list(product(*tree[tuple(child)]))
            outside = list(product(a, b))
            edges = inside + outside
            weights = [1/len(inside)] * len(inside) + [-1/len(outside)] * len(outside)
            mean = sum(c*r[e] for c, e in zip(weights, edges))
            var = sum(c*d*cov(e, f) for c, e in zip(weights, edges)
                      for d, f in zip(weights, edges))
            result.append((ndtr(-mean / np.sqrt(var)), tuple(sorted(child))))
    return result


def assert_result(actual, expected, n, atol=0):
    # Compute expected decisions independently of the library's FDR code.
    root = tuple(range(n))
    ranked = sorted(expected, key=lambda pair: pair[0] if np.isfinite(pair[0]) else np.inf)
    k = max((i for i, (p, _) in enumerate(ranked, 1)
             if p < i * 0.05 / len(ranked)), default=0)
    validated = [root] + [group for _, group in ranked[:k]]
    pv = {group: value for value, group in expected}
    pv[root] = np.nan
    assert actual["validated"] == sorted(validated, key=len, reverse=True)
    assert list(actual["pvalues"]) == list(pv)
    np.testing.assert_allclose(list(actual["pvalues"].values()), list(pv.values()),
                               rtol=0, atol=atol, equal_nan=True)


@pytest.mark.parametrize("kind", ["normal", "ties", "missing", "duplicate"])
@pytest.mark.parametrize("method", ["average", "single", "complete"])
@pytest.mark.parametrize("metric", ["pearson", "spearman"])
def test_resamples(kind, method, metric):
    x = data(kind)
    original = x.copy()
    tree = dist(1 - reference_corr(x, metric), method)
    result = svhc.Find_ValidatedCluster(x, Nt=17, ncpu=3, metric=metric,
                                        method=method, random_state=4)
    assert list(result["dendrogram"]) == list(tree)
    assert_result(result, reference_bootstrap(x, tree, 17, 4, method, metric), len(x))
    np.testing.assert_array_equal(x, original)


@pytest.mark.parametrize("method", ["average", "single", "complete"])
@pytest.mark.parametrize("metric", ["pearson", "spearman"])
@pytest.mark.parametrize("kind", ["normal", "missing"])
def test_analytical(kind, metric, method):
    x = data(kind)
    corr = reference_corr(x, metric)
    actual = svhc.Find_ValidatedCluster(x, Nt=0, method=method, metric=metric)
    expected = reference_analytical(corr, x.shape[1], actual["dendrogram"])
    assert_result(actual, expected, len(x), 2e-12)


@pytest.mark.parametrize("metric", ["pearson", "spearman"])
def test_numpy_and_supplied_tree(monkeypatch, metric):
    x = data("ties").astype(np.float32)[:, ::-1]
    tree = dist(1 - np.corrcoef(x), 'complete')
    tree = dict(reversed(list(tree.items())))
    expected = reference_bootstrap(x, tree, 29, 55, 'average', metric)
    monkeypatch.setattr(_bootstrap, 'average_counts', None)
    actual = svhc.Find_ValidatedCluster(x, Nt=29, ncpu=2, dendrogram=tree,
                                        metric=metric, random_state=55)
    assert actual["dendrogram"] is tree
    assert_result(actual, expected, len(x))


def test_legacy_rng_and_thread_invariance():
    x = data("normal")
    np.random.seed(123)
    legacy = svhc.Find_ValidatedCluster(x, Nt=301, ncpu=1)
    after = np.random.rand()
    np.random.seed(123)
    np.random.choice(range(x.shape[1]), size=(301, x.shape[1]))
    assert np.random.rand() == after
    parallel = svhc.Find_ValidatedCluster(x, Nt=301, ncpu=4, random_state=123)
    assert legacy['pvalues'] == parallel['pvalues']
    assert legacy['validated'] == parallel['validated']


def test_calls_do_not_share_data_or_trees():
    def run(i):
        x = data("normal")[:7+i]
        return svhc.Find_ValidatedCluster(x, Nt=71, ncpu=2,
                                          random_state=np.random.default_rng(i))["pvalues"]
    with ThreadPoolExecutor(max_workers=4) as pool:
        parallel = list(pool.map(run, range(4)))
    assert parallel == list(map(run, range(4)))


def test_tiny_sample_with_constant_resamples():
    x = np.array([[0, 0, 1, 0], [1, 2, 0, 3], [3, 0, 2, 1], [1, 2, 1, 1]])
    with np.errstate(invalid="ignore", divide="ignore"):
        result = svhc.Find_ValidatedCluster(x, Nt=53, ncpu=1, random_state=6)
        expected = reference_bootstrap(x, result["dendrogram"], 53, 6, "average", "pearson")
    assert_result(result, expected, len(x))


def test_meboot(monkeypatch):
    import meboot
    x = data("normal")
    tree = dist(1 - np.corrcoef(x), "average")
    draws = iter(np.random.RandomState(5).choice(x.shape[1], size=(9, x.shape[1])))
    monkeypatch.setattr(meboot.MEBOOT, "bootstrap", lambda self: x[:, next(draws)])
    actual = svhc.Find_ValidatedCluster(x, Nt=9, ncpu=1, bootstrap="meboot")
    assert_result(actual, reference_bootstrap(x, tree, 9, 5, "average", "pearson"), len(x))


def test_fdr_boundary_and_root():
    pv = [(0.01, (0, 1)), (0.05, (1, 2))]
    assert FDR(pv, 0.05, 3)[0] == [(0, 1, 2), (0, 1)]
    for nt in (0, 4):
        actual = svhc.Find_ValidatedCluster(data('normal')[:2], Nt=nt)
        assert actual['validated'] == [(0, 1)]
        assert np.isnan(actual['pvalues'][(0, 1)])


@pytest.mark.parametrize("kwargs", [dict(Nt=-1), dict(ncpu=0), dict(method="invalid"),
                                    dict(metric="invalid"), dict(bootstrap="invalid")])
def test_bad_options(kwargs):
    with pytest.raises(ValueError):
        svhc.Find_ValidatedCluster(data("normal"), **kwargs)


@pytest.mark.parametrize("native", [True, False])
def test_large_offsets_use_reference_arithmetic(native, monkeypatch):
    x = data("normal") + 1e15
    if not native:
        monkeypatch.setattr(_bootstrap, 'average_counts', None)
    result = svhc.Find_ValidatedCluster(x, Nt=31, ncpu=2, random_state=9)
    expected = reference_bootstrap(x, result["dendrogram"], 31, 9, "average", "pearson")
    assert_result(result, expected, len(x))


def test_almost_identical_series_keep_finite_analytical_variances():
    rng = np.random.RandomState(12)
    x = rng.randn(1, 100) + 1e-5 * rng.randn(16, 100)
    actual = svhc.Find_ValidatedCluster(x, Nt=0)
    # The smallest p-value is about 0.018, above 0.05 / 14 at rank 1.
    assert actual["validated"] == [tuple(range(16))]
    assert actual["pvalues"][(5, 11)] == pytest.approx(0.018155, abs=1e-4)
    assert all(np.isfinite(p) for k, p in actual["pvalues"].items() if len(k) < 16)


def test_duplicate_series_preserve_one_ulp_roundoff():
    from svhc._analytic import analytic_pvalues
    tree = {(0, 1): (np.array([0]), np.array([1])),
            (0, 1, 2): (np.array([0, 1]), np.array([2]))}
    # Identical rows can have correlations one step below one in corrcoef.
    distance = np.full((3, 3), 1.0 - np.nextafter(1., 0.))
    assert analytic_pvalues(distance, 50, tree) == [(0.5, (0, 1))]
    assert np.isnan(analytic_pvalues(np.zeros((3, 3)), 50, tree)[0][0])


def test_fdr_ranks_probabilities_without_reassigning_them():
    # 0.024 passes at rank two. 0.041 must fail at rank three even if
    # the corresponding node happens to come last in the dendrogram.
    pairs = [(0.8, (0, 1)), (0.024, (2, 3)), (0.02, (4, 5)), (0.041, (6, 7))]
    root = tuple(range(8))
    for sequence in permutations(pairs):
        groups, values = FDR(sequence, 0.05, 8)
        assert groups == [root, (4, 5), (2, 3)]
        assert all(values[key] == p for p, key in pairs)
        assert np.isnan(values[root])


def test_fdr_undefined_contrasts_do_not_inflate_ranks():
    # The undefined test stays in the family but cannot increase the
    # rank of 0.03. At rank one its threshold is 0.025.
    groups, values = FDR([(np.nan, (0, 1)), (0.03, (2, 3))], 0.05, 4)
    assert groups == [tuple(range(4))]
    assert np.isnan(values[(0, 1)])


def test_analytical_selection_is_independent_of_tree_order():
    x = np.random.RandomState(1).randn(11, 37)
    x[1:4] += x[0]
    tree = dist(1 - np.corrcoef(x), 'average')
    for ordered in (tree, dict(reversed(list(tree.items())))):
        result = svhc.Find_ValidatedCluster(x, Nt=0, dendrogram=ordered)
        assert result["validated"] == [tuple(range(len(x)))]


def test_analytical_recovers_example_factor_groups():
    from importlib.resources import files
    np.random.seed(42)
    loadings = np.loadtxt(files("svhc") / "example" / "pattern_example.dat")
    x, groups = svhc.CREATE_DATA(loadings, T=500)
    result = svhc.Find_ValidatedCluster(x, Nt=0)
    assert set(result["validated"]) == set(map(tuple, groups))
