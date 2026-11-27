"""Recover counts and measurement depth from log1p-normalised cells, and thin cells to a lower depth.

The released matrices are log1p(count / depth * scale). Because counts are integers, the smallest non-zero
value of a cell is almost always one count (the code also handles cells whose smallest count is 2 to 8), so depth (total counts of the cell on this gene panel) and every integer count
can be read back exactly. Thinning then removes counts at random (binomial), which is what a shallower
measurement of the same cell would look like. Depth can only be lowered this way, never raised.
"""
from __future__ import annotations
import numpy as np


def recover_counts(X: np.ndarray, tol: float = 0.05) -> tuple[np.ndarray, np.ndarray]:
    """Return (integer counts, depth per cell) for cells x genes log1p-normalised X.

    Raises ValueError when the values are not integer multiples of a per-cell unit, i.e. the matrix was not
    produced by log1p(count / depth * scale) (for example it was scaled, smoothed or averaged)."""
    lin = np.expm1(np.asarray(X, np.float64))
    counts = np.zeros(lin.shape, np.int64); depth = np.zeros(lin.shape[0])
    for i, row in enumerate(lin):
        nz = row > 1e-9
        if not nz.any():
            continue
        for k in range(1, 9):                      # the smallest value is usually 1 count, but may be 2, 3, ...
            c = row[nz] / row[nz].min() * k
            if np.abs(c - np.round(c)).max() <= tol * k:
                break
        else:
            raise ValueError(f"cell {i}: values are not integer counts times one unit; cannot recover counts")
        counts[i, nz] = np.round(c).astype(np.int64); depth[i] = counts[i].sum()
    return counts, depth


def normalise(counts: np.ndarray, scale: float = 1e4) -> np.ndarray:
    tot = counts.sum(1, keepdims=True).astype(np.float64)
    return np.log1p(np.divide(counts * scale, tot, out=np.zeros(counts.shape), where=tot > 0)).astype(np.float32)


def thin_counts(counts: np.ndarray, factor: float | np.ndarray, seed: int = 0) -> np.ndarray:
    """Keep each count with probability `factor` (a number, or one value per cell), 0 < factor <= 1."""
    f = np.broadcast_to(np.asarray(factor, np.float64).reshape(-1, 1), (counts.shape[0], 1))
    if (f <= 0).any() or (f > 1).any():
        raise ValueError("factor must be in (0, 1]: thinning can only lower depth")
    return np.random.default_rng(seed).binomial(counts, f)


def thin_to_depth(X: np.ndarray, target_median_depth: float, seed: int = 0, scale: float = 1e4) -> np.ndarray:
    """Thin log1p-normalised cells so their median depth becomes target_median_depth, and renormalise."""
    counts, depth = recover_counts(X)
    factor = target_median_depth / np.median(depth[depth > 0])
    if factor >= 1:
        return np.asarray(X, np.float32).copy()
    return normalise(thin_counts(counts, factor, seed), scale)
