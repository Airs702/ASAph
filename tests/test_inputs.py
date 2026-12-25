"""What may be given, what is refused, and what comes back."""

import warnings

import numpy as np
import pytest
from scipy.sparse import coo_matrix, csc_matrix, csr_matrix
from scipy.spatial.distance import pdist, squareform

from asaph import _core, ripser
from inputs import as_sets, cloud, everything, lengths, sphere, upper_entries


def circle(n=40):
    return lengths(sphere(n, np.random.default_rng(4), 2))


def strided(d):
    big = np.zeros((2 * len(d), 2 * len(d)))
    big[::2, ::2] = d
    return big[::2, ::2]


@pytest.mark.parametrize(
    "layout",
    [
        lambda d: d,
        lambda d: d.astype(np.float32),
        lambda d: d.tolist(),
        np.asfortranarray,
        strided,
        lambda d: d.astype(">f8"),
        np.triu,  # only the upper triangle is read
        coo_matrix,
        csr_matrix,
        csc_matrix,
        upper_entries,
    ],
)
def test_layouts(layout):
    d = circle()
    condensed = d[np.triu_indices(len(d), 1)].astype(np.float32)
    want = _core.ripser_condensed(condensed, 2, np.inf, 47, True)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        got = ripser(layout(d), maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
    assert len(got["dgms"][1]) > 0
    # a sparse matrix has no enclosing radius: it counts all its edges
    assert everything(got)[:2] == everything(want)[:2]


def test_result():
    x = np.array([[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]])
    r = ripser(x, do_cocycles=True)
    assert list(r) == ["dgms", "cocycles", "num_edges", "dperm2all", "idx_perm", "r_cover"]
    np.testing.assert_array_equal(r["dgms"][0], [[0, 1]] * 3 + [[0, np.inf]])
    np.testing.assert_allclose(r["dgms"][1], [[1, np.sqrt(2)]], rtol=1e-7)
    assert [b.dtype for b in r["dgms"]] == [np.float64] * 2
    assert r["cocycles"][0] == [] and len(r["cocycles"][1]) == 1
    (cocycle,) = r["cocycles"][1]
    assert cocycle.dtype == np.int64 and cocycle.shape == (1, 3) and cocycle[0, 2] == 1
    assert r["num_edges"] == 6 and r["r_cover"] == 0
    np.testing.assert_allclose(r["dperm2all"], lengths(x))
    np.testing.assert_array_equal(r["idx_perm"], np.arange(4))


def test_few_points():
    assert as_sets(ripser(np.zeros((1, 2)), maxdim=2)) == [[(0, np.inf)], [], []]
    assert as_sets(ripser(np.zeros((3, 2)))) == [[(0, np.inf)], []]
    two = ripser(np.array([[0.0], [2.0]]), maxdim=0)
    assert as_sets(two) == [[(0, 2), (0, np.inf)]]
    apart = ripser(coo_matrix((3, 3)), distance_matrix=True)
    assert as_sets(apart) == [[(0, np.inf)] * 3, []] and apart["num_edges"] == 0


def test_points_and_metrics():
    x = cloud(50, np.random.default_rng(8))
    cases = [
        (dict(metric="euclidean"), pdist(x)),
        (dict(metric="cosine"), pdist(x, "cosine")),
        (dict(metric="minkowski", metric_p=3), pdist(x, "minkowski", p=3)),
        (dict(metric="minkowski", metric_p=2), pdist(x)),
    ]
    for how, d in cases:
        got = ripser(x, **how)["dgms"][1]
        want = ripser(squareform(d), distance_matrix=True)["dgms"][1]
        np.testing.assert_allclose(got, want, atol=1e-5)
    assert as_sets(ripser(x, metric="minkowski")) == as_sets(ripser(x))
    for p, error in ((True, TypeError), ("2", TypeError), (0.5, ValueError), (np.inf, ValueError)):
        with pytest.raises(error, match="metric_p"):
            ripser(x, metric="minkowski", metric_p=p)
    with pytest.raises(ValueError, match="only used with"):
        ripser(x, metric_p=3)


def test_threshold():
    d = circle(60).astype(np.float32)
    full = ripser(d, distance_matrix=True)
    for thresh in np.float32([0.3, 1.0, 1.7]):
        cut = ripser(d, distance_matrix=True, thresh=thresh)
        want = [
            sorted((b, e if e <= thresh else np.inf) for b, e in bars if b <= thresh)
            for bars in as_sets(full)
        ]
        assert as_sets(cut) == want
        assert cut["num_edges"] == (d[np.triu_indices(60, 1)] <= thresh).sum()


def test_missing_pairs_are_left_out(monkeypatch, capfd):
    d = circle(50)
    d[d > 1.2] = np.inf
    got = ripser(d, maxdim=2, distance_matrix=True, do_cocycles=True, verbose=True)
    assert "of the pairs are missing" in capfd.readouterr().err
    monkeypatch.setenv("ASAPH_NO_AUTO_SPARSE", "1")
    kept = ripser(d, maxdim=2, distance_matrix=True, do_cocycles=True, verbose=True)
    assert "of the pairs are missing" not in capfd.readouterr().err
    assert as_sets(got) == as_sets(kept) == as_sets(ripser(d, 2, 1.2, distance_matrix=True))
    assert got["num_edges"] == np.isfinite(d[np.triu_indices(50, 1)]).sum()


def tied_sphere(n=90, levels=6):
    """Many equal lengths, and many of length zero."""
    d = np.round(lengths(sphere(n, np.random.default_rng(3))) * levels) / levels
    return np.where(d < 0.4, 0.0, d)


@pytest.mark.parametrize("form", [np.asarray, upper_entries])
@pytest.mark.parametrize("zero", [-0.0, -1e-7])
def test_zero_with_a_minus_sign_is_zero(form, zero):
    """-log(1) is -0.0, and 1 - correlation can be a little less."""
    d = tied_sphere()
    how = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
    want = ripser(form(d), **how)
    got = ripser(form(np.where(d == 0, zero, d)), **how)
    assert everything(got) == everything(want)


@pytest.mark.parametrize("form", [np.asarray, upper_entries])
def test_a_threshold_of_minus_zero_is_zero(form):
    """-log(1) is -0.0. Edges of length zero are up to it."""
    d = form(tied_sphere())
    for maxdim, coeff in ((1, 47), (2, 251), (3, 2)):
        how = dict(maxdim=maxdim, coeff=coeff, distance_matrix=True, do_cocycles=True)
        want = ripser(d, thresh=0.0, **how)
        assert any(len(bars) for bars in want["dgms"][1:])
        assert everything(ripser(d, thresh=-0.0, **how)) == everything(want)


def test_what_is_no_distance_is_refused():
    d = circle(12)
    d[2, 5] = np.nan
    with pytest.raises(ValueError, match="NaN distance found at index 23"):
        ripser(d, distance_matrix=True)
    with pytest.raises(ValueError, match="NaN distance found at sparse matrix index 1"):
        x = coo_matrix(([1.0, np.nan], ([0, 0], [1, 2])), shape=(3, 3))
        ripser(x, distance_matrix=True)
    d[2, 5] = d[5, 2] = -0.25
    for maxdim in (0, 1, 2):
        with pytest.raises(ValueError, match="-0.25 found between points 2 and 5"):
            ripser(d, maxdim=maxdim, distance_matrix=True)
    with pytest.raises(ValueError, match="Negative length -0.25"):
        ripser(upper_entries(d), distance_matrix=True)


def test_h0_takes_births_and_negative_values():
    """Sublevel sets of a series: values on the diagonal, neighbours joined at
    the larger value."""
    x = np.array([-3.0, 1.0, -2.0, 0.5, -1.0])
    i = np.arange(4)
    joined = np.maximum(x[:-1], x[1:])
    entries = (np.r_[np.arange(5), i], np.r_[np.arange(5), i + 1])
    series = coo_matrix((np.r_[x, joined], entries), shape=(5, 5))
    got = ripser(series, maxdim=0, distance_matrix=True)
    assert as_sets(got) == [[(-3.0, np.inf), (-2.0, 1.0), (-1.0, 0.5)]]


def test_a_pair_with_two_lengths_is_refused():
    pair = ([0, 0, 1], [1, 1, 2])
    with pytest.raises(ValueError, match="twice, with lengths"):
        ripser(coo_matrix(([1.0, 2.0, 1.0], pair), shape=(3, 3)), distance_matrix=True)
    same = ripser(coo_matrix(([1.0, 1.0, 1.0], pair), shape=(3, 3)), distance_matrix=True)
    assert len(same["dgms"][0]) == 3


def test_pairs_below_the_diagonal_only_are_reported():
    with pytest.warns(UserWarning, match="66 pairs are given only below the diagonal"):
        ripser(upper_entries(circle(12)).T, distance_matrix=True)


def test_options_that_make_no_sense_are_refused():
    d = circle(12)

    def refused(what, x=d, **options):
        with pytest.raises(ValueError, match=what):
            ripser(x, distance_matrix=True, **options)

    refused("maxdim", maxdim=-5)
    refused("thresh", thresh=np.nan)
    refused("progress_update_interval", progress_update_interval=-1)
    refused("empty", np.zeros((0, 0)))
    refused("not square", np.zeros((3, 4)))
    refused("prime", coeff=4)
    for coeff in (1, 253, 257, 65539, -3, 0):
        refused("Modulus must be", coeff=coeff)
    with pytest.raises(ValueError, match="not square"):
        _core.ripser_square(np.zeros((3, 4)), 1, 1.0, 2, False)
    with pytest.warns(UserWarning, match="n_perm"):
        ripser(d, distance_matrix=True, n_perm=5)
    with pytest.warns(UserWarning, match="taken as points"):
        ripser(d)


def test_highest_dimension():
    d = lengths(cloud(18, np.random.default_rng(9)))
    dgms = ripser(d, distance_matrix=True, maxdim=15)["dgms"]
    assert [len(x) for x in dgms[2:]] == [0] * 14
    with pytest.raises(ValueError, match="at most 15"):
        ripser(d, distance_matrix=True, maxdim=16)
