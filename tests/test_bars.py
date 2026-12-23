"""The bars against a reduction written out here, and against ripser.py."""

import itertools

import numpy as np
import pytest

from edgewise import ripser
from inputs import KINDS, as_sets, cloud, facets, lengths, sphere, torus, upper_entries


def textbook(d, maxdim, prime, thresh):
    """The bars from the boundary matrix of the whole complex, column by column
    with dictionaries: slow, and nothing in common with the engine."""
    n = len(d)
    simplices = []
    for size in range(1, maxdim + 3):
        for s in itertools.combinations(range(n), size):
            length = max((d[i, j] for i, j in itertools.combinations(s, 2)), default=0.0)
            if length <= thresh and np.isfinite(length):
                simplices.append((length, size, s))
    simplices.sort()
    place = {s: k for k, (_, _, s) in enumerate(simplices)}
    reduced, bars, dies = {}, [[] for _ in range(maxdim + 2)], set()
    for k, (length, size, s) in enumerate(simplices):
        column = {}
        if size > 1:
            column = {place[face]: sign % prime for face, sign in facets(s)}
        while column:
            low = max(column)
            if low not in reduced:
                break
            other = reduced[low]
            factor = column[low] * pow(other[low], -1, prime)
            for row, x in other.items():
                value = (column.get(row, 0) - factor * x) % prime
                if value:
                    column[row] = value
                else:
                    column.pop(row, None)
        if column:
            low = max(column)
            reduced[low] = column
            dies |= {low, k}
            if length > simplices[low][0]:
                bars[size - 2].append((simplices[low][0], length))
    for k, (length, size, _) in enumerate(simplices):
        if k not in dies:
            bars[size - 1].append((length, np.inf))
    return [sorted(b) for b in bars[: maxdim + 1]]


@pytest.mark.parametrize("kind", KINDS)
def test_textbook_reduction(kind):
    rng = np.random.default_rng(1)
    for n in (4, 5, 6, 7, 8, 9):
        d = KINDS[kind](n, rng).astype(np.float32).astype(float)
        for prime in (2, 3, 47):
            for thresh in (np.inf, float(np.quantile(d[np.isfinite(d)], 0.7))):
                want = textbook(d, 2, prime, thresh)
                got = ripser(d, maxdim=2, coeff=prime, thresh=thresh, distance_matrix=True)
                assert as_sets(got) == want, (n, prime, thresh)
                x = upper_entries(d)
                got = ripser(x, maxdim=2, coeff=prime, thresh=thresh, distance_matrix=True)
                assert as_sets(got) == want, (n, prime, thresh, "sparse")


def test_dimension_three_against_the_textbook():
    rng = np.random.default_rng(2)
    for n in (6, 8):
        for kind in ("all lengths differ", "few lengths", "missing pairs"):
            d = KINDS[kind](n, rng).astype(np.float32).astype(float)
            got = ripser(d, maxdim=3, coeff=3, distance_matrix=True)
            assert as_sets(got) == textbook(d, 3, 3, np.inf)
    # the boundary of the cross-polytope in four dimensions is a 3-sphere
    d = lengths(np.r_[np.eye(4), -np.eye(4)])
    bars = ripser(d, maxdim=3, distance_matrix=True)["dgms"]
    assert [len(b) for b in bars] == [8, 0, 0, 1]
    np.testing.assert_allclose(bars[3], [[np.sqrt(2), 2]], rtol=1e-6)


def test_known_shapes():
    def longest(points, maxdim):
        dgms = ripser(points, maxdim=maxdim, coeff=47)["dgms"]
        return [np.sort(b[:, 1] - b[:, 0])[::-1] for b in dgms[1:]]

    rng = np.random.default_rng(3)
    # one loop
    (loops,) = longest(sphere(80, rng, 2), 1)
    assert loops[0] > 1 and loops[1:].max(initial=0) < 0.2
    # no loop, one hollow
    loops, hollows = longest(sphere(150, rng, 3), 2)
    assert hollows[0] > 0.6 and hollows[1:].max(initial=0) < 0.3 and loops.max() < 0.5
    # two loops, one hollow
    loops, hollows = longest(torus(400, rng), 2)
    assert loops[1] > 0.8 and loops[2] < loops[1] / 2
    assert hollows[0] > 0.3 and hollows[1:].max(initial=0) < 0.2


@pytest.mark.parametrize("prime", [2, 3, 47])
def test_ripser_py(prime):
    reference = pytest.importorskip("ripser").ripser
    rng = np.random.default_rng(4)
    clouds = [
        cloud(120, rng),
        cloud(60, rng, 6),
        sphere(110, rng),
        torus(130, rng, 0.03),
        np.round(cloud(70, rng) * 5),
    ]
    for x in clouds:
        d = lengths(x).astype(np.float32)
        for thresh in (np.inf, float(np.quantile(d, 0.4))):
            how = dict(maxdim=2, coeff=prime, thresh=thresh, distance_matrix=True)
            want, got = reference(d, **how), ripser(d, **how)
            assert as_sets(got) == as_sets(want)
            assert got["num_edges"] == want["num_edges"]
