import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from vec_depth.depth import normalise, recover_counts, thin_counts, thin_to_depth


def cells(n=40, g=60, mean=3.0, seed=0):
    c = np.random.default_rng(seed).poisson(mean, size=(n, g))
    c[:, 0] = 1                                   # every cell has at least one single count
    return c


def test_counts_and_depth_are_recovered_exactly():
    c = cells()
    got, depth = recover_counts(normalise(c))
    assert np.array_equal(got, c) and np.array_equal(depth, c.sum(1))


def test_non_count_matrix_is_refused():
    X = normalise(cells()) * 0.9                  # rescaled after normalisation
    with pytest.raises(ValueError):
        recover_counts(X)


def test_thinning_lowers_depth_by_the_factor_and_is_deterministic():
    c = cells(n=200, mean=20.0)
    t = thin_counts(c, 0.25, seed=1)
    assert (t <= c).all() and abs(t.sum() / c.sum() - 0.25) < 0.01
    assert np.array_equal(t, thin_counts(c, 0.25, seed=1))
    with pytest.raises(ValueError):
        thin_counts(c, 1.5)


def test_thin_to_depth_reaches_the_target_and_never_deepens():
    c = cells(n=200, mean=20.0); X = normalise(c)
    _, d = recover_counts(thin_to_depth(X, 300.0))
    assert abs(np.median(d) - 300.0) < 15
    assert np.array_equal(thin_to_depth(X, 1e9), X)
