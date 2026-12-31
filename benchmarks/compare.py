"""Time complete calls, using exactly the same data and draws in both versions."""

import argparse
import importlib.util
import json
from pathlib import Path
import statistics
import time

import numpy as np
import pandas as pd

import svhc
from svhc import _bootstrap


def load_reference(directory):
    path = directory / "svhc" / "main.py"
    spec = importlib.util.spec_from_file_location("svhc_042", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def measure(find, x, params, repetitions):
    times = []
    for _ in range(repetitions):
        np.random.seed(42)
        start = time.perf_counter()
        result = find(x, **params)
        times.append(time.perf_counter() - start)
    return result, times


def peak_bytes(find, x, params):
    """Trace allocations in a separate call, outside the timed section."""
    import tracemalloc
    np.random.seed(42)
    tracemalloc.start()
    try:
        find(x, **params)
        return tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()


def check(old, new, nt, reference_fdr):
    if nt:
        expected = old["validated"]
    else:
        # Only the analytical 0.42 path fed unsorted tests to FDR.
        # Apply the *reference* implementation to the same tests by rank.
        n = len(old["dendrogram"]) + 1
        root = tuple(range(n))
        tests = [(p, k) for k, p in old["pvalues"].items() if k != root]
        tests.sort(key=lambda pair: pair[0] if np.isfinite(pair[0]) else np.inf)
        expected, _ = reference_fdr(tests, 0.05, n)
    assert expected == new["validated"], "different validated clusters"
    assert list(old["dendrogram"]) == list(new["dendrogram"])
    for k, parts in old["dendrogram"].items():
        for a, b in zip(parts, new["dendrogram"][k]):
            np.testing.assert_array_equal(a, b)
    assert old["pvalues"].keys() == new["pvalues"].keys()
    p = np.array(list(old["pvalues"].values()))
    q = np.array([new["pvalues"][k] for k in old["pvalues"]])
    np.testing.assert_allclose(p, q, atol=0 if nt else 1e-10, rtol=0, equal_nan=True)
    return float(np.nanmax(abs(p - q)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, help="Unpacked svhc-0.42 directory")
    parser.add_argument("--data", type=Path, help="Headerless TSV, objects in columns")
    parser.add_argument("--objects", type=int, default=100)
    parser.add_argument("--observations", type=int, default=500)
    parser.add_argument("--nt", type=int, default=1000)
    parser.add_argument("--ncpu", type=int, default=1)
    parser.add_argument("--metric", default="pearson")
    parser.add_argument("--method", default="average")
    parser.add_argument("--missing", type=float, default=0.0)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--numpy", action="store_true", help="Disable the native kernel")
    parser.add_argument("--memory", action="store_true", help="Also measure peak allocations")
    args = parser.parse_args()
    if args.repeat < 1:
        parser.error("--repeat must be positive")
    if args.data and args.missing:
        parser.error("--missing only applies to simulated inputs")
    if args.numpy:
        _bootstrap.average_counts = None
    if args.data:
        x = pd.read_csv(args.data, sep="\t", header=None).values.T
    else:
        rng = np.random.RandomState(9)
        x = rng.normal(size=(args.objects, args.observations))
        if args.missing:
            x[rng.random_sample(x.shape) < args.missing] = np.nan

    params = dict(Nt=args.nt, ncpu=args.ncpu, metric=args.metric, method=args.method)
    report = dict(shape=x.shape, **params, missing=args.missing,
                  native=_bootstrap.average_counts is not None, seed=42)
    if args.reference:
        reference = load_reference(args.reference)
        old, before = measure(reference.Find_ValidatedCluster, x, params, args.repeat)
        report["before_s"] = before
        if args.nt == 0:
            report["legacy_validated"] = len(old["validated"])
    result, after = measure(svhc.Find_ValidatedCluster, x, params, args.repeat)
    report.update(after_s=after, validated=len(result["validated"]))
    if args.reference:
        report["max_abs_error"] = check(old, result, args.nt, reference.FDR)
        report["speedup"] = statistics.median(before) / statistics.median(after)
    if args.memory:
        if args.reference:
            report["before_peak_bytes"] = peak_bytes(reference.Find_ValidatedCluster, x, params)
        report["after_peak_bytes"] = peak_bytes(svhc.Find_ValidatedCluster, x, params)
    print(json.dumps(report))


if __name__ == "__main__":
    main()
