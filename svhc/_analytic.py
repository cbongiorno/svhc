"""Analytical variance of the difference of two mean correlations."""

import numpy as np
from scipy.special import ndtr


def _edge_variance(r, a, b, parent):
    """0.42 edge arithmetic for small, nearly singular contrasts.

    The trace identity uses symmetry and a unit diagonal. Even a one-ulp
    departure from these identities can matter for duplicated series.
    Preserve the original orientation and separate variance terms here.
    """
    def edges(left, right):
        return np.repeat(left, len(right)), np.tile(right, len(left))

    def cov(i, j, k, l):
        x, y = r[i, j], r[k, l]
        u, v, w, z = r[i, k], r[i, l], r[j, k], r[j, l]
        return 0.5 * (
            (u - x*r[k, j]) * (z - w*y)
            + (v - u*y) * (w - r[j, i]*u)
            + (u - v*r[l, k]) * (z - r[j, i]*v)
            + (v - x*z) * (w - z*r[l, k])
        )

    def within(i, j):
        m, n = np.tril_indices(len(i), -1)
        diagonal = np.square(1 - r[i, j]**2).sum()
        off_diagonal = cov(i[m], j[m], i[n], j[n]).sum()
        return (diagonal + 2 * off_diagonal) / len(i)**2

    i, j = edges(a, b)
    k, l = edges(*parent)
    between = cov(k[:, None], l[:, None], i, j).mean()
    return within(i, j) + within(k, l) - 2 * between


def _contrast(corr, a, b, other, child_first):
    """Mean difference and its asymptotic variance times sample size.

    Each column of U averages one group: A, B, AB or C (the sibling).
    Write W = U V.T for the symmetric off-diagonal weights of the
    contrast, D = diag(diag(R W)), S = W - D. The covariance formula
    for sample correlations in SVHC 0.42 sums to tr((R S)^2) / 2.
    The rank-four factorization of W avoids enumerating all pairs
    of edges, keeping the cost quadratic in the parent cluster size.
    """
    ids = np.concatenate((a, b, other))
    r = corr[np.ix_(ids, ids)]
    i, j = len(a), len(a) + len(b)
    u = np.zeros((len(ids), 4))
    u[:i, 0] = 1.0 / i
    u[i:j, 1] = 1.0 / len(b)
    u[:j, 2] = 1.0 / j
    u[j:, 3] = 1.0 / len(other)
    v = u[:, [1, 0, 3, 2]]
    v[:, 2:] *= -1

    # einsum avoids launching a threaded BLAS operation per small node.
    ru = np.einsum("ij,jk->ik", r, u)
    # Form R S before contracting: expanding the trace into three
    # large terms loses precision when correlations approach 1 or -1.
    rs = np.einsum("ik,jk->ij", ru, v)
    # Keep the original child orientation and Fortran-order reductions,
    # particularly when subtracting two nearly equal correlations.
    between = r[:j, j:] if child_first else r[j:, :j]
    mean = np.asfortranarray(r[:i, i:j]).mean() - np.asfortranarray(between).mean()
    r *= np.diag(rs)
    rs -= r
    variance = np.einsum("ij,ji", rs, rs) / 2
    if variance < 1e-8:
        # Cap the direct calculation at 512 edges so its temporary pair
        # arrays remain bounded even on a large, nearly singular tree.
        if len(a) * len(b) + j * len(other) <= 512:
            parent = (ids[:j], other) if child_first else (other, ids[:j])
            variance = _edge_variance(corr, a, b, parent)
    return mean, variance


def analytic_pvalues(distance, nobs, dendrogram):
    corr = 1.0 - distance
    keys, contrasts = [], []
    for left, right in dendrogram.values():
        for child, sibling in ((left, right), (right, left)):
            if len(child) > 1:
                key = tuple(child)
                keys.append(key)
                contrasts.append(_contrast(corr, *dendrogram[key], sibling, child is left))

    # Keep the node mapping in tree order. FDR ranks both kinds of tests.
    if not keys:
        return []
    mean, variance = np.asarray(contrasts).T
    with np.errstate(invalid="ignore", divide="ignore"):
        scale = np.sqrt(variance / nobs)
        p = np.where(scale > 0, ndtr(-mean / scale), np.nan)
    return list(zip(p, keys))
