# cython: language_level=3, cdivision=True
"""Optional native kernel for the ordinary bootstrap with average linkage."""

import cython
import numpy as np
from libc.math cimport fabs, isfinite, sqrt
from libc.stdint cimport int64_t
from libc.string cimport memset


@cython.boundscheck(False)
@cython.wraparound(False)
cdef void _ranks(const double* x, const Py_ssize_t* order,
                 const double* mass, double* row, Py_ssize_t t) noexcept nogil:
    """Centered midranks. Sorting is shared, but ranks change on each draw."""
    cdef Py_ssize_t first = 0, end, j
    cdef double before = -0.5 * t, group, rank
    while first < t:
        end = first + 1
        group = mass[order[first]]
        while end < t and x[order[end]] == x[order[first]]:
            group += mass[order[end]]
            end += 1
        rank = before + 0.5 * group
        for j in range(first, end):
            row[order[j]] = rank
        before += group
        first = end


cdef inline bint _normalize(double* row, const double* root_mass,
                            Py_ssize_t size, double mean) noexcept nogil:
    # Independent lanes allow vectorization without fast-math reassociation.
    cdef Py_ssize_t j, lane, stop = size - size % 4
    cdef double scale, value, norm
    cdef double partial[4]
    for lane in range(4):
        partial[lane] = 0
    for j in range(0, stop, 4):
        for lane in range(4):
            value = (row[j + lane] - mean) * root_mass[j + lane]
            row[j + lane] = value
            partial[lane] += value * value
    norm = (partial[0] + partial[1]) + (partial[2] + partial[3])
    for j in range(stop, size):
        value = (row[j] - mean) * root_mass[j]
        row[j] = value
        norm += value * value
    # Match the original operation order on almost constant draws. A
    # weighted mean may round differently when offsets dwarf the signal.
    if norm <= 1e-16 * size * mean * mean or not isfinite(norm):
        return False
    scale = 1.0 / sqrt(norm)
    for j in range(size):
        row[j] *= scale
    return True


cdef inline double _merge(double* left, const double* right,
                          Py_ssize_t size) noexcept nogil:
    cdef Py_ssize_t j, lane, stop = size - size % 4
    cdef double dot
    cdef double partial[4]
    for lane in range(4):
        partial[lane] = 0
    for j in range(0, stop, 4):
        for lane in range(4):
            partial[lane] += left[j + lane] * right[j + lane]
            left[j + lane] += right[j + lane]
    dot = (partial[0] + partial[1]) + (partial[2] + partial[3])
    for j in range(stop, size):
        dot += left[j] * right[j]
        left[j] += right[j]
    return dot


@cython.boundscheck(False)
@cython.wraparound(False)
cdef bint _replicate(const double[:, ::1] x, const Py_ssize_t* sample,
                     const Py_ssize_t[:, ::1] merges,
                     const Py_ssize_t[:, ::1] comparisons,
                     const Py_ssize_t[:, ::1] order, bint ties, double[:, ::1] z,
                     double* mass, double* root_mass, Py_ssize_t* active,
                     double* heights, int64_t* counts) noexcept nogil:
    cdef Py_ssize_t i, j, k, size = 0, t = x.shape[1]
    cdef double mean, gap, sum_cubes = 0, scale, before
    cdef double *row
    cdef double *right
    cdef Py_ssize_t top = 0, child, leaf

    # A column sampled m times contributes m identical terms to every
    # scalar product. Multiply both factors by sqrt(m) instead of copying.
    memset(mass, 0, t * sizeof(double))
    for j in range(t):
        mass[sample[j]] += 1
    if order is None:
        for j in range(t):
            if mass[j]:
                active[size] = j
                root_mass[size] = sqrt(mass[j])
                size += 1
    else:
        size = t
        if not ties:
            # With distinct original values all rows share the tie groups
            # introduced by resampling. Their squared rank norm is
            # (T**3 - sum(multiplicity**3)) / 12 for every permutation.
            for j in range(t):
                sum_cubes += mass[j] * mass[j] * mass[j]
            scale = <double>t * t * t - sum_cubes
            if scale <= 0:
                return False
            for j in range(t):
                root_mass[j] = sqrt(12 * mass[j] / scale)
        else:
            for j in range(t):
                root_mass[j] = sqrt(mass[j])

    # Postorder, larger child first: only a logarithmic number of
    # subtree sums need to be live, even on a very unbalanced tree.
    for i in range(merges.shape[0]):
        for child in range(2):
            if not merges[i, 3 + child]:
                continue  # This child is already on the stack.
            leaf = merges[i, child]
            row = &z[top, 0]
            top += 1
            mean = 0
            if order is None:
                for j in range(size):
                    k = active[j]
                    row[j] = x[leaf, k]
                    mean += row[j] * mass[k]
                mean /= t
            elif not ties:
                before = -0.5 * t
                for j in range(t):
                    k = order[leaf, j]
                    row[k] = (before + 0.5 * mass[k]) * root_mass[k]
                    before += mass[k]
                continue
            else:
                _ranks(&x[leaf, 0], &order[leaf, 0], mass, row, t)
            if not _normalize(row, root_mass, size, mean):
                return False

        # The dot product of two subtree sums totals their pairwise
        # correlations. Replace the two sums by their union.
        top -= 1
        row = &z[top - 1, 0]
        right = &z[top, 0]
        heights[i] = _merge(row, right, size) / merges[i, 2]

    for i in range(comparisons.shape[0]):
        gap = heights[comparisons[i, 0]] - heights[comparisons[i, 1]]
        if fabs(gap) <= 1e-10 or not isfinite(gap):
            return False
    for i in range(comparisons.shape[0]):
        counts[i] += heights[comparisons[i, 0]] > heights[comparisons[i, 1]]
    return True


def average_counts(const double[:, ::1] x not None,
                   const Py_ssize_t[:, ::1] samples not None,
                   const Py_ssize_t[:, ::1] merges not None,
                   const Py_ssize_t[:, ::1] comparisons not None,
                   const Py_ssize_t[:, ::1] order, bint ties):
    """Count inversions over a batch. Flag ambiguous replicates for NumPy."""
    cdef Py_ssize_t n = x.shape[0], t = x.shape[1], i
    cdef Py_ssize_t m = merges.shape[0], p = comparisons.shape[0]
    # Check all indirect indices before entering the unchecked loops.
    if (t < 2 or n < 2 or samples.shape[1] != t or not samples.shape[0]
            or m == 0 or merges.shape[1] != 5 or p == 0 or comparisons.shape[1] != 2
            or np.min(samples) < 0 or np.max(samples) >= t
            or np.min(merges) < 0 or np.max(merges[:, :2]) >= n
            or np.min(comparisons) < 0 or np.max(comparisons) >= m):
        raise ValueError("invalid bootstrap indices")
    if order is not None and (order.shape[0] != n or order.shape[1] != t
                              or np.min(order) < 0 or np.max(order) >= t):
        raise ValueError("invalid rank indices")

    depth = np.cumsum(np.count_nonzero(merges[:, 3:], axis=1) - 1)
    if depth.min() < 1 or depth[-1] != 1:
        raise ValueError("invalid postorder traversal")
    cdef double[:, ::1] z = np.empty((depth.max() + 1, t))
    cdef double[::1] mass = np.empty(t)
    cdef double[::1] root_mass = np.empty(t)
    cdef Py_ssize_t[::1] active = np.empty(t, dtype=np.intp)
    cdef double[::1] heights = np.empty(m)
    result = np.zeros(p, dtype=np.int64)
    retry = np.empty(samples.shape[0], dtype=np.uint8)
    cdef int64_t[::1] counts = result
    cdef unsigned char[::1] flags = retry

    with nogil, cython.boundscheck(False):
        for i in range(samples.shape[0]):
            flags[i] = not _replicate(x, &samples[i, 0], merges, comparisons,
                                      order, ties, z, &mass[0], &root_mass[0],
                                      &active[0], &heights[0], &counts[0])
    return result, retry
