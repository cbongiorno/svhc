"""Statistically Validated Hierarchical Clustering."""

from .main import Find_ValidatedCluster
from .Benchmark import CREATE_DATA
from .metric import FiltMatrix

__all__ = ["Find_ValidatedCluster", "CREATE_DATA", "FiltMatrix", "DendroAndCorrDist"]


def __getattr__(name):
    # Clustering itself has no dependency on plotting or a display.
    if name == "DendroAndCorrDist":
        from .plots import DendroAndCorrDist
        return DendroAndCorrDist
    raise AttributeError(name)
