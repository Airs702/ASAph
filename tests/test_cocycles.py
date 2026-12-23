"""What a representative cocycle has to be, checked on the complex itself."""

import itertools

import numpy as np
import pytest

from edgewise import ripser
from inputs import KINDS, facets, lengths, sphere, torus


def rank(a, prime):
    """The rank of an integer matrix modulo a prime."""
    a = a % prime
    found = 0
    for column in range(a.shape[1]):
        candidates = np.nonzero(a[found:, column])[0]
        if not len(candidates):
            continue
        pivot = found + candidates[0]
        a[[found, pivot]] = a[[pivot, found]]
        a[found] = a[found] * pow(int(a[found, column]), -1, prime) % prime
        others = np.arange(len(a)) != found
        a[others] = (a[others] - np.outer(a[others, column], a[found])) % prime
        found += 1
        if found == len(a):
            break
    return found


def complex_at(d, t, dim):
    """The simplices of this dimension that are there at t."""
    return [
        s
        for s in itertools.combinations(range(len(d)), dim + 1)
        if all(d[i, j] <= t for i, j in itertools.combinations(s, 2))
    ]


def as_values(cocycle, prime):
    """The value on every simplex, its vertices in rising order."""
    values = {}
    for *vertices, x in cocycle.tolist():
        swaps = sum(a > b for a, b in itertools.combinations(vertices, 2))
        simplex = tuple(sorted(vertices))
        assert len(set(vertices)) == len(vertices) and simplex not in values
        assert 0 < x < prime
        values[simplex] = x * (-1) ** swaps % prime
    return values


def coboundary(values, simplex, prime):
    return sum(sign * values.get(face, 0) for face, sign in facets(simplex)) % prime


@pytest.mark.parametrize("prime", [2, 3, 47])
@pytest.mark.parametrize("kind", KINDS)
def test_cocycles_are_a_basis_as_long_as_their_bars_last(kind, prime):
    rng = np.random.default_rng(5)
    checked = 0
    for n in (7, 9, 10):
        d = KINDS[kind](n, rng).astype(np.float32).astype(float)
        got = ripser(d, maxdim=2, coeff=prime, distance_matrix=True, do_cocycles=True)
        for dim in (1, 2):
            bars, cocycles = got["dgms"][dim], got["cocycles"][dim]
            assert len(bars) == len(cocycles)
            cocycles = [as_values(c, prime) for c in cocycles]
            for (birth, death), values in zip(bars, cocycles):
                # nothing before the birth, something at the birth
                size = {s: max(d[i, j] for i, j in itertools.combinations(s, 2)) for s in values}
                assert min(size.values()) == birth
                for s in itertools.combinations(range(n), dim + 2):
                    length = max(d[i, j] for i, j in itertools.combinations(s, 2))
                    if length < death:
                        assert coboundary(values, s, prime) == 0
                checked += 1
            # at every birth: those alive are independent modulo coboundaries
            for t in np.unique(bars[:, 0]):
                alive = [c for (b, e), c in zip(bars, cocycles) if b <= t < e]
                here = complex_at(d, t, dim)
                below = {face: k for k, face in enumerate(complex_at(d, t, dim - 1))}
                exact = np.zeros((len(below), len(here)), dtype=np.int64)
                for column, s in enumerate(here):
                    for face, sign in facets(s):
                        exact[below[face], column] = sign
                classes = np.array([[c.get(s, 0) for s in here] for c in alive])
                together = np.concatenate([exact, classes])
                assert rank(together, prime) == rank(exact, prime) + len(alive)
    assert checked or kind == "grid with double points"


def test_they_agree_with_ripser_py():
    """Bar by bar the same simplices and coefficients, in dimension 1 and 2.
    The vertices of a triangle come in the opposite order."""

    def coefficients(cocycle):
        return {tuple(sorted(vertices)): x for *vertices, x in cocycle.tolist()}

    reference = pytest.importorskip("ripser").ripser
    rng = np.random.default_rng(6)
    seen = 0
    for x in (sphere(60, rng, 2, 0.1), sphere(70, rng), torus(90, rng, 0.05)):
        d = lengths(x).astype(np.float32)
        how = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
        want, got = reference(d, **how), ripser(d, **how)
        for dim in (1, 2):
            np.testing.assert_array_equal(got["dgms"][dim], want["dgms"][dim])
            for a, b in zip(got["cocycles"][dim], want["cocycles"][dim]):
                assert coefficients(a) == coefficients(b)
                seen += 1
    assert seen > 50


def test_none_unless_asked_for():
    d = lengths(sphere(40, np.random.default_rng(7), 2))
    without = ripser(d, distance_matrix=True, maxdim=2)
    assert without["cocycles"] == [[], [], []] and len(without["dgms"][1])
