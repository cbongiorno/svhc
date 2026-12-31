"""Generate synthetic series from a factor loading matrix."""

import numpy as np


def _gs(X, row_vecs=True, norm=True):
    """Classical Gram-Schmidt, keeping the signs of the original factors."""
    y = np.array(X if row_vecs else X.T, dtype=float, copy=True)
    lengths = np.empty(len(y))
    for i, row in enumerate(y):
        if i:
            coefficients = (row @ y[:i].T) / lengths[:i]
            row -= coefficients @ y[:i]
        lengths[i] = row @ row
    if norm:
        y /= np.sqrt(lengths)[:, None]
    return y if row_vecs else y.T


def CREATE_DATA(P, T=1000, noise=0., com_ortho=True):
    """Return an (objects, T) simulation and the positive factor memberships."""
    from scipy.stats import zscore

    n, k = P.shape
    idiosyncratic = np.sqrt(1 - (P ** 2).sum(axis=1))
    factors = np.random.normal(size=(k + n, T))
    if com_ortho:
        factors[:k] = _gs(factors[:k])
    factors /= np.linalg.norm(factors, axis=1, keepdims=True)

    # The last n columns of the original loading matrix are diagonal.
    x = P @ factors[:k] + idiosyncratic[:, None] * factors[k:]
    groups = [np.flatnonzero(column) for column in (P > 0).T]
    x = zscore(x, axis=1)
    # Keep the same random stream as 0.42, including when noise is zero.
    x = (1.0 - noise) * x + noise * np.random.normal(size=x.shape)
    return x, groups
