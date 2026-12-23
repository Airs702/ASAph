"""Inputs that gave a wrong answer, a crash or a hang up to 0.12.0."""
import itertools
import multiprocessing
import sys

import numpy as np
import pytest
from scipy.sparse import coo_matrix

from canns_lib.ripser import ripser


def _cloud(n, seed=0, dim=3):
    x = np.random.default_rng(seed).random((n, dim))
    return np.linalg.norm(x[:, None] - x[None], axis=2)


def _upper(d, keep=None):
    i, j = np.nonzero(np.triu(np.ones(d.shape, bool) if keep is None else keep, 1))
    return coo_matrix((d[i, j], (i, j)), shape=d.shape)


@pytest.mark.parametrize("coeff", [191, 211, 251])
@pytest.mark.parametrize("form", [np.asarray, _upper])
def test_large_primes(coeff, form):
    """Products of coefficients overflowed 16 bits. A Rips complex on so few
    points has no torsion, so the bars do not depend on the field."""
    for seed in range(12):
        d = _cloud(40, seed)
        d = np.round(d * 8) / 8 if seed % 2 else d
        want = ripser(form(d), distance_matrix=True, maxdim=2, coeff=2)["dgms"]
        got = ripser(form(d), distance_matrix=True, maxdim=2, coeff=coeff, do_cocycles=True)
        for a, b in zip(got["dgms"], want):
            assert sorted(map(tuple, a)) == sorted(map(tuple, b))
        length = d.astype(np.float32)
        for (birth, death), c in zip(got["dgms"][1], got["cocycles"][1]):
            z = np.zeros(d.shape, int)
            z[c[:, 0], c[:, 1]] = c[:, 2]
            z[c[:, 1], c[:, 0]] = -c[:, 2]
            i, j, k = np.array(list(itertools.combinations(range(len(d)), 3))).T
            alive = np.maximum(np.maximum(length[i, j], length[j, k]), length[i, k]) < death
            assert not ((z[i, j] + z[j, k] + z[k, i])[alive] % coeff).any()


@pytest.mark.parametrize("coeff", [253, 257, 65539, -3, 0])
def test_unsupported_moduli_are_refused(coeff):
    with pytest.raises(ValueError, match="Modulus must be"):
        ripser(_cloud(12), distance_matrix=True, coeff=coeff)


def test_sparse_h2_has_no_bars_born_at_infinity():
    rng = np.random.default_rng(1)
    for _ in range(60):
        d = _cloud(9, rng.integers(1 << 30))
        x = _upper(d, rng.random(d.shape) < 0.6)
        got = ripser(x, distance_matrix=True, maxdim=2)["dgms"]
        full = np.full(d.shape, np.inf)
        full[x.row, x.col] = full[x.col, x.row] = x.data
        np.fill_diagonal(full, 0)
        want = ripser(full, distance_matrix=True, maxdim=2, thresh=float(d.max()))["dgms"]
        for a, b in zip(got, want):
            assert not len(a) or np.isfinite(a[:, 0]).all()
            assert sorted(map(tuple, a)) == sorted(map(tuple, b))


def test_a_pair_with_two_lengths_is_refused():
    pair = ([0, 0, 1], [1, 1, 2])
    with pytest.raises(ValueError, match="twice, with lengths"):
        ripser(coo_matrix(([1.0, 2.0, 1.0], pair), shape=(3, 3)), distance_matrix=True)
    same = ripser(coo_matrix(([1.0, 1.0, 1.0], pair), shape=(3, 3)), distance_matrix=True)
    assert len(same["dgms"][0]) == 3


def test_pairs_below_the_diagonal_only_are_reported():
    d = _cloud(12)
    with pytest.warns(UserWarning, match="66 pairs are given only below the diagonal"):
        ripser(_upper(d).T, distance_matrix=True)


@pytest.mark.filterwarnings("error")
def test_symmetric_sparse_input_gives_no_warning():
    d = _cloud(12)
    a = ripser(coo_matrix(d), distance_matrix=True)["dgms"]
    b = ripser(_upper(d), distance_matrix=True)["dgms"]
    for x, y in zip(a, b):
        np.testing.assert_array_equal(x, y)


def test_meaningless_options_are_refused():
    d = _cloud(12)
    with pytest.raises(ValueError, match="maxdim"):
        ripser(d, distance_matrix=True, maxdim=-5)
    with pytest.raises(ValueError, match="thresh"):
        ripser(d, distance_matrix=True, thresh=np.nan)
    with pytest.raises(ValueError, match="empty"):
        ripser(np.zeros((0, 0)), distance_matrix=True)


def test_dimension_with_sixteen_vertices():
    d = _cloud(18)
    dgms = ripser(d, distance_matrix=True, maxdim=15)["dgms"]
    assert [len(x) for x in dgms[2:]] == [0] * 14


def _in_child(x):
    return [len(d) for d in ripser(x, maxdim=2)["dgms"]]


@pytest.mark.skipif(sys.platform != "linux", reason="fork is only safe with NumPy on Linux")
def test_forked_children_do_not_hang():
    x = np.random.default_rng(0).random((200, 3))
    want = _in_child(x)  # starts the threads of this process
    with multiprocessing.get_context("fork").Pool(2) as pool:
        assert pool.map_async(_in_child, [x] * 4).get(timeout=60) == [want] * 4
