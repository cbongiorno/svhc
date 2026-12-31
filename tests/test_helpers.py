import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pytest

import svhc
from svhc import _bootstrap


ROOT = Path(__file__).resolve().parents[1]


@pytest.mark.parametrize('method,reduce', [('average', np.mean), ('complete', np.min),
                                           ('single', np.max)])
def test_filter_submatrices(method, reduce):
    r = np.random.default_rng(42).normal(size=(9, 9))
    clusters = [(5, 2), (3, 5, 2), (7, 0), tuple(range(9))]
    ref = np.eye(9)
    assigned = np.eye(9, dtype=bool)
    for group in sorted(clusters, key=len):
        mask = np.isin(np.arange(9), group)
        selected = np.outer(mask, mask) & ~assigned
        ref[selected] = reduce(r[selected])
        assigned |= selected
    np.testing.assert_array_equal(svhc.FiltMatrix(r, clusters, method), ref)


@pytest.mark.parametrize('orthogonal', [True, False])
def test_benchmark(orthogonal):
    p = np.loadtxt(ROOT / "svhc/example/pattern_example.dat")
    np.random.seed(42)
    x, groups = svhc.CREATE_DATA(p, T=128, com_ortho=orthogonal)
    assert x.shape == (len(p), 128)
    np.testing.assert_allclose(x.mean(axis=1), 0, atol=1e-14)
    np.testing.assert_allclose(x.std(axis=1), 1)
    for i, group in enumerate(groups):
        np.testing.assert_array_equal(group, np.flatnonzero(p[:, i] > 0))


def test_unbalanced_tree_beyond_recursion_limit():
    x = np.random.default_rng(11).normal(size=(1050, 20))
    tree = {tuple(range(i + 1)): (np.arange(i), np.array([i]))
            for i in range(1, len(x))}
    res = svhc.Find_ValidatedCluster(x, Nt=2, ncpu=1, dendrogram=tree, random_state=1)
    assert len(res["pvalues"]) == len(x) - 1


@pytest.mark.skipif(_bootstrap.average_counts is None, reason='optional native kernel')
def test_kernel_rejects_bad_indices_and_stack():
    x = np.ones((3, 2))
    draws = np.array([[0, 1]], dtype=np.intp)
    merges = np.array([[0, 1, 1, 1, 1], [0, 2, 2, 0, 1]], dtype=np.intp)
    comparisons = np.array([[1, 0]], dtype=np.intp)
    with pytest.raises(ValueError):
        _bootstrap.average_counts(x, draws + 1, merges, comparisons, None, False)
    merges[0, 3] = 0
    with pytest.raises(ValueError):
        _bootstrap.average_counts(x, draws, merges, comparisons, None, False)


def test_cli(tmp_path):
    env = dict(os.environ, PYTHONPATH=str(ROOT), MPLBACKEND="Agg",
               MPLCONFIGDIR=str(tmp_path))
    def run(command, *args):
        subprocess.run([sys.executable, ROOT / "bin" / command, *args],
                       cwd=tmp_path, env=env, check=True)

    pattern = np.array([[.2, .5], [.2, .3], [.2, 0], [.2, 0], [.2, .5]])
    np.savetxt(tmp_path / "pattern.tsv", pattern, delimiter="\t")
    run('svhc_benchmark', 'pattern.tsv', '50', 'input')
    name = 'input_dataSeries_benchmark.dat'
    run('svhc', name, '21', 'out', '--ncpu', '2', '--seed', '18')
    data = np.loadtxt(tmp_path / name).T
    expected = svhc.Find_ValidatedCluster(data, Nt=21, random_state=18, ncpu=1)
    actual = (tmp_path / 'out_Validated_Cluster.dat').read_text().splitlines()
    assert [tuple(map(int, row.split(','))) for row in actual] == expected['validated']
    assert sorted(np.loadtxt(tmp_path / 'out_ordering.dat')) == list(range(len(data)))
    run('svhc_plot', name, 'out_Validated_Cluster.dat', 'out_dendrogram.dat', 'plot')
    assert (tmp_path / "plot.pdf").read_bytes().startswith(b"%PDF")
