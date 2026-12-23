"""Distance matrices for the tests."""

import numpy as np
from scipy.sparse import coo_matrix


def lengths(points):
    return np.linalg.norm(points[:, None] - points[None], axis=2)


def symmetric(d):
    """The matrix with the upper triangle of `d` on both sides."""
    d = np.triu(d, 1)
    return d + d.T


def sphere(n, rng, dim=3, noise=0.0):
    x = rng.normal(size=(n, dim))
    return x / np.linalg.norm(x, axis=1)[:, None] + rng.normal(0, noise, (n, dim))


def torus(n, rng, noise=0.0):
    a, b = rng.uniform(0, 2 * np.pi, (2, n))
    x = np.c_[np.cos(a), np.sin(a), np.cos(b), np.sin(b)]
    return x + rng.normal(0, noise, x.shape)


def cloud(n, rng, dim=3):
    return rng.random((n, dim))


def cyclic(n, period):
    """Points on a cycle, every one of them several times."""
    step = np.abs(np.subtract.outer(np.arange(n), np.arange(n))) % period
    return np.minimum(step, period - step).astype(float)


def missing(d, rng, share):
    d = d.copy()
    d[rng.random(d.shape) < share] = np.inf
    return symmetric(np.where(np.eye(len(d), dtype=bool), 0, d))


KINDS = {
    "all lengths differ": lambda n, rng: symmetric(rng.random((n, n))),
    "few lengths": lambda n, rng: symmetric(rng.integers(1, 6, (n, n)).astype(float)),
    "some equal lengths": lambda n, rng: symmetric(
        rng.integers(1, n * n // 3 + 2, (n, n)).astype(float)
    ),
    "circle": lambda n, rng: lengths(sphere(n, rng, 2, 0.05)),
    "sphere": lambda n, rng: lengths(sphere(n, rng, 3, 0.02)),
    "torus": lambda n, rng: lengths(torus(n, rng, 0.05)),
    "rounded sphere": lambda n, rng: np.round(lengths(sphere(n, rng)) * 12),
    "grid with double points": lambda n, rng: lengths(
        rng.integers(0, 3, (n, 3)).astype(float)
    ),
    "cycle": lambda n, rng: cyclic(n, max(3, n // 2)),
    "missing pairs": lambda n, rng: missing(rng.random((n, n)), rng, 0.25),
    "equal lengths and missing pairs": lambda n, rng: missing(
        rng.integers(1, 9, (n, n)).astype(float), rng, 0.2
    ),
}


def facets(simplex):
    """The simplex without one of its vertices, with the sign in the boundary."""
    return [(simplex[:k] + simplex[k + 1 :], (-1) ** k) for k in range(len(simplex))]


def upper_entries(d, keep=None):
    """The finite pairs above the diagonal, or those `keep` picks, as a sparse
    matrix."""
    keep = np.isfinite(d) if keep is None else keep
    i, j = np.nonzero(np.triu(keep, 1))
    return coo_matrix((d[i, j], (i, j)), shape=d.shape)


def everything(result):
    """All that a call returned, bit for bit and in its order."""
    bars = [(b.shape, b.dtype.str, b.tobytes()) for b in result["dgms"]]
    cocycles = [
        [(c.shape, c.dtype.str, c.tobytes()) for c in of_dim] for of_dim in result["cocycles"]
    ]
    return bars, cocycles, result["num_edges"]


def as_sets(result):
    """The bars of every dimension in an order of their own, as float32."""
    return [
        sorted(map(tuple, np.asarray(bars, dtype=np.float32).tolist())) for bars in result["dgms"]
    ]
