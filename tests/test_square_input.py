"""The square-matrix entry must give what the condensed one gives, however
numpy lays the matrix out."""

import numpy as np
import pytest
from scipy.sparse import coo_matrix

from canns_lib import _ripser_core
from canns_lib.ripser import ripser


def _circle(n=40):
    angle = np.random.default_rng(4).uniform(0, 2 * np.pi, n)
    points = np.c_[np.cos(angle), np.sin(angle)]
    return np.linalg.norm(points[:, None] - points[None], axis=2)


def _strided(d):
    big = np.zeros((2 * len(d), 2 * len(d)))
    big[::2, ::2] = d
    return big[::2, ::2]


@pytest.mark.parametrize(
    "layout",
    [
        lambda d: d,
        lambda d: d.astype(np.float32),
        np.asfortranarray,
        _strided,
        lambda d: d.astype(">f8"),
        lambda d: np.triu(d),  # only the upper triangle is read
    ],
)
def test_square_layouts_match_condensed(layout):
    d = _circle()
    condensed = d[np.triu_indices(len(d), 1)].astype(np.float32)
    expected = _ripser_core.ripser_dm(condensed, 2, np.inf, 47, True)
    actual = ripser(
        layout(d), maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True
    )
    assert actual["num_edges"] == expected["num_edges"]
    assert len(actual["dgms"][1]) > 0
    for dim in range(3):
        bars = np.asarray(expected["births_and_deaths_by_dim"][dim]).reshape(-1, 2)
        np.testing.assert_array_equal(actual["dgms"][dim], bars)
        cocycles = expected["flat_cocycles_by_dim"][dim]
        assert len(actual["cocycles"][dim]) == len(cocycles)
        for a, b in zip(actual["cocycles"][dim], cocycles):
            assert a.dtype == np.int64 and a.shape[1] == dim + 2
            assert a.ravel().tolist() == b


def test_nan_and_non_square_are_refused():
    d = _circle(8)
    d[2, 5] = np.nan
    with pytest.raises(ValueError, match="NaN distance found at index 15"):
        ripser(d, distance_matrix=True)
    with pytest.raises(ValueError, match="not square"):
        _ripser_core.ripser_square(np.zeros((3, 4)), 1, 1.0, 2, False)


def _tied_sphere(n=90, levels=6):
    """Many equal lengths, and many of length zero."""
    points = np.random.default_rng(3).normal(size=(n, 3))
    points /= np.linalg.norm(points, axis=1)[:, None]
    d = np.linalg.norm(points[:, None] - points[None], axis=2)
    d = np.round((d + d.T) / 2 * levels) / levels
    np.fill_diagonal(d, 0)
    return np.where(d < 0.4, 0.0, d)


def _sparse(d):
    i, j = np.triu_indices(len(d), 1)
    return coo_matrix((d[i, j], (i, j)), shape=d.shape)


@pytest.mark.parametrize("form", [np.asarray, _sparse])
@pytest.mark.parametrize("zero", [-0.0, -1e-7])
def test_zero_with_a_minus_sign_is_zero(form, zero):
    """-log(1) is -0.0; up to 0.12.0 it could add bars."""
    d = _tied_sphere()
    kwargs = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
    expected = ripser(form(d), **kwargs)
    actual = ripser(form(np.where(d == 0, zero, d)), **kwargs)
    for dim in range(3):
        assert actual["dgms"][dim].tobytes() == expected["dgms"][dim].tobytes()
        assert len(actual["cocycles"][dim]) == len(expected["cocycles"][dim])
        for a, b in zip(actual["cocycles"][dim], expected["cocycles"][dim]):
            np.testing.assert_array_equal(a, b)


def test_negative_lengths_are_refused():
    d = _circle(12)
    d[2, 5] = d[5, 2] = -0.25
    for maxdim in (0, 1, 2):
        with pytest.raises(ValueError, match="-0.25 found between points 2 and 5"):
            ripser(d, maxdim=maxdim, distance_matrix=True)
    with pytest.raises(ValueError, match="Negative length -0.25"):
        ripser(_sparse(d), maxdim=1, distance_matrix=True)


def test_h0_still_takes_negative_values_with_births():
    """Sublevel sets of a series: values on the diagonal, neighbours joined at
    the larger value."""
    x = np.array([-3.0, 1.0, -2.0, 0.5, -1.0])
    i = np.arange(4)
    joined = np.maximum(x[:-1], x[1:])
    rows, cols = np.r_[np.arange(5), i], np.r_[np.arange(5), i + 1]
    series = coo_matrix((np.r_[x, joined], (rows, cols)), shape=(5, 5))
    bars = ripser(series, maxdim=0, distance_matrix=True)["dgms"][0]
    assert sorted(map(tuple, bars)) == [(-3.0, np.inf), (-2.0, 1.0), (-1.0, 0.5)]
