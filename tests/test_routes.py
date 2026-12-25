"""Every way through the engine gives the same bars and the same cocycles, bit
for bit and in the same order."""

import multiprocessing
import re

import numpy as np
import pytest

from asaph import ripser, ripser_batch
from inputs import KINDS, everything, lengths, torus, upper_entries

COLUMNS = {"ASAPH_ONE_PASS_H1": "0"}
NO_SWEEP = {**COLUMNS, "ASAPH_SWEEP_AT": "1000000000"}
SHORT_QUEUES = {"ASAPH_BUCKET_AT": "2", "ASAPH_BUCKETS": "8"}
# in one dimension, equal lengths taken from their edges and from the column
BOTH_WAYS = "by_edges=[1-9].*by_column=[1-9]"

# switches, and what stderr says of the route they lead to
ROUTES = {
    "H1 in one pass, H2 by columns": ({"ASAPH_ONE_PASS_H2": "0"}, "COLUMNSTATS dim=2"),
    "one pass, equal lengths too": ({"ASAPH_ONE_PASS_H2": "1"}, "STARSTATS"),
    "one pass without shortcuts": ({"ASAPH_STARS_SLOW": "1"}, "STARSTATS"),
    "all columns stored": ({**COLUMNS, "ASAPH_FILTER_APPARENT": "0"}, "COLUMNSTATS dim=1"),
    "no list of edges": ({**COLUMNS, "ASAPH_EDGE_FILTER": "0"}, "COLUMNSTATS dim=1"),
    "looking ahead": (
        {**COLUMNS, "ASAPH_APPARENT": "1", "ASAPH_APPARENT_CHUNK": "7"},
        "COLUMNSTATS dim=1",
    ),
    "looking ahead alone": (
        {**COLUMNS, "ASAPH_APPARENT": "1", "ASAPH_APPARENT_PAR": "0"},
        "COLUMNSTATS dim=1",
    ),
    "sweep at once": ({**COLUMNS, "ASAPH_SWEEP_AT": "0"}, "dim=1 .*" + BOTH_WAYS),
    "sweep at once, split queues": (
        {**COLUMNS, "ASAPH_SWEEP_AT": "0", **SHORT_QUEUES},
        "dim=2 .*" + BOTH_WAYS,
    ),
    "no sweep": (NO_SWEEP, "swept_columns=0"),
    "no sweep, split queues": ({**NO_SWEEP, **SHORT_QUEUES}, "swept_columns=0"),
    "no sweep, split queues, no table": (
        {**NO_SWEEP, **SHORT_QUEUES, "ASAPH_DIAMETER_TABLE": "0"},
        "swept_columns=0",
    ),
    "no sweep, one queue": ({**NO_SWEEP, "ASAPH_BUCKET_QUEUE": "0"}, "swept_columns=0"),
    "lengths compared one by one": (
        {**COLUMNS, "ASAPH_COFACET_EARLY_EXIT": "1"},
        "COLUMNSTATS dim=1",
    ),
    "lengths compared at the end": (
        {**COLUMNS, "ASAPH_COFACET_EARLY_EXIT": "0"},
        "COLUMNSTATS dim=1",
    ),
    "no copy by rows": ({**COLUMNS, "ASAPH_ROW_READS": "0"}, "COLUMNSTATS dim=1"),
}


def inputs(seed, sizes):
    rng = np.random.default_rng(seed)
    for kind, make in KINDS.items():
        for n in sizes:
            d = make(n, rng)
            thresh = [np.inf, float(np.quantile(d[np.isfinite(d)], 0.6))][rng.integers(2)]
            yield f"{kind} {n} {thresh}", d, thresh
            keep = np.isfinite(d) & (rng.random(d.shape) < 0.8)
            if np.triu(keep, 1).any():
                yield f"{kind} {n} {thresh} sparse", upper_entries(d, keep), thresh


@pytest.mark.parametrize("prime", [2, 47, 251])
@pytest.mark.parametrize("route", ROUTES)
def test_routes_agree(route, prime, monkeypatch, capfd):
    switches, sign = ROUTES[route]
    heard = 0
    for name, x, thresh in inputs(11, (9, 30)):
        for maxdim in (1, 2):
            for do_cocycles in (True, False):
                how = dict(maxdim=maxdim, coeff=prime, thresh=thresh, do_cocycles=do_cocycles)
                with monkeypatch.context() as m:
                    m.setenv("ASAPH_ONE_PASS_H1", "0")
                    want = everything(ripser(x, distance_matrix=True, **how))
                with monkeypatch.context() as m:
                    m.setenv("ASAPH_STATS", "1")
                    for switch, value in switches.items():
                        m.setenv(switch, value)
                    got = everything(ripser(x, distance_matrix=True, **how))
                assert got == want, (name, how)
                heard += bool(re.search(sign, capfd.readouterr().err))
    # large primes always go by columns, and are not swept
    assert heard or (prime == 251 and (sign == "STARSTATS" or BOTH_WAYS in sign))


def test_reading_and_sorting_on_threads_change_nothing(monkeypatch):
    """The lengths may be read and the edges sorted on several threads: the
    bars and the cocycles are what one thread gives."""
    rng = np.random.default_rng(23)
    for kind, make in KINDS.items():
        # below the size where the threads are used, and for one kind above it:
        # 3000 points have 4.5 million lengths
        sizes = (30, 3000) if kind == "circle" else (30, 400) if kind in ("sphere", "torus") else (30,)
        for n in sizes:
            d = make(n, rng)
            # the large one in dimension 1, so that it stays quick
            how = dict(maxdim=1 if n > 1000 else 2, coeff=47, distance_matrix=True,
                       do_cocycles=True)
            want = everything(ripser(d, **how))
            for threads in ("2", "4"):
                with monkeypatch.context() as m:
                    m.setenv("RAYON_NUM_THREADS", threads)
                    assert everything(ripser(d, **how)) == want, (kind, n, threads)


def test_the_threads_of_the_pass_change_nothing(monkeypatch, capfd):
    """From 2^22 lengths on the groups of equal length are looked at and the
    edges are scattered on several threads: the bars and the cocycles are what
    one thread gives."""
    d = KINDS["circle"](3000, np.random.default_rng(29))
    how = dict(maxdim=1, coeff=47, distance_matrix=True, do_cocycles=True)
    want = everything(ripser(d, **how))
    for threads in ("4", "8"):
        for switches in ({}, {"ASAPH_APPLIES_SEQ": "1"}, {"ASAPH_SCATTER_PLAIN": "1"}):
            with monkeypatch.context() as m:
                m.setenv("RAYON_NUM_THREADS", threads)
                m.setenv("ASAPH_STATS", "1")
                for switch, value in switches.items():
                    m.setenv(switch, value)
                assert everything(ripser(d, **how)) == want, (threads, switches)
                # the pass over the edges is the way taken, so that the
                # switches have something to switch
                assert "PASSSTATS dim=1" in capfd.readouterr().err


def test_few_lengths_are_not_walked_for_every_column(monkeypatch, capfd):
    """Every edge shares its length with thousands here. A column of a few terms
    has to do without them."""
    d = lengths(torus(200, np.random.default_rng(14), 0.1))
    d = np.ceil(d / d.max() * 3)
    how = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
    monkeypatch.setenv("ASAPH_ONE_PASS_H1", "0")
    monkeypatch.setenv("ASAPH_SWEEP_AT", "0")
    monkeypatch.setenv("ASAPH_STATS", "1")
    got = ripser(d, **how)
    swept = re.findall(r"swept_columns=(\d+) swept_edges=(\d+)", capfd.readouterr().err)
    assert len(swept) == 2
    for columns, edges in swept:
        assert int(columns) > 10 and int(edges) < got["num_edges"]
    monkeypatch.setenv("ASAPH_SWEEP_AT", NO_SWEEP["ASAPH_SWEEP_AT"])
    assert everything(ripser(d, **how)) == everything(got)


@pytest.mark.parametrize("prime", [2, 47])
def test_copies_of_a_point_change_no_bar(prime, capfd):
    """Without cocycles only one of the points that lie on one another is taken,
    with cocycles all of them are."""
    rng = np.random.default_rng(15)
    for kind, make in KINDS.items():
        heard = 0
        for n, maxdim in ((20, 1), (12, 2), (5, 3)):
            once = make(n, rng)
            for factor in (1.0, 0.5):
                which = rng.integers(0, n, 4 * n)
                d = once[np.ix_(which, which)]
                # one that is a copy but for one length
                d[0, 1] = d[1, 0] = d[0, 1] * factor
                for thresh in (np.inf, float(np.quantile(d[np.isfinite(d)], 0.7)), -1.0):
                    how = dict(maxdim=maxdim, coeff=prime, thresh=thresh, distance_matrix=True)
                    capfd.readouterr()
                    got = ripser(d, verbose=True, **how)
                    heard += "copies of others" in capfd.readouterr().err
                    want = ripser(d, do_cocycles=True, **how)
                    assert everything(got)[0] == everything(want)[0], (kind, factor, how)
                    assert got["num_edges"] == want["num_edges"]
        assert heard == 12, kind


@pytest.mark.parametrize("prime", [2, 3, 127])
def test_the_default_agrees_with_the_columns(prime, monkeypatch, capfd):
    monkeypatch.setenv("ASAPH_STATS", "1")
    routes = {"STARSTATS": 0, "PASSSTATS dim=1": 0, "COLUMNSTATS": 0}
    for name, x, thresh in inputs(12, (5, 12, 30, 70)):
        for maxdim in (1, 2, 3)[: 3 if x.shape[0] < 30 else 2]:
            how = dict(maxdim=maxdim, coeff=prime, thresh=thresh, do_cocycles=True)
            capfd.readouterr()
            got = ripser(x, distance_matrix=True, **how)
            err = capfd.readouterr().err
            for route in routes:
                routes[route] += route in err
            with monkeypatch.context() as m:
                m.setenv("ASAPH_ONE_PASS_H1", "0")
                want = ripser(x, distance_matrix=True, **how)
            assert everything(got) == everything(want), (name, how)
            # lower dimensions do not depend on how far one goes
            lower = ripser(x, distance_matrix=True, **{**how, "maxdim": maxdim - 1})
            assert everything(lower)[0] == everything(got)[0][:-1]
            assert everything(lower)[1] == everything(got)[1][:-1]
    assert all(routes.values()), routes


@pytest.mark.parametrize(
    "switch, value", [("RAYON_NUM_THREADS", "1"), ("ASAPH_BLOCK_SCAN", "0")]
)
def test_what_is_read_once(switch, value, monkeypatch):
    """The number of threads and the block scan are settled at the first call:
    another process is asked."""
    monkeypatch.setenv("ASAPH_ONE_PASS_H1", "0")
    d = KINDS["torus"](220, np.random.default_rng(13))
    want = _columns(d)
    monkeypatch.setenv(switch, value)
    with multiprocessing.get_context("spawn").Pool(1) as pool:
        assert pool.apply(_columns, (d,)) == want


@pytest.mark.parametrize("prime", [2, 47])
def test_a_batch_gives_the_bytes_of_the_calls_one_after_another(prime):
    """`ripser_batch` prepares every matrix first and runs the passes over the
    edges side by side: the bars and the cocycles are those of the calls one
    after the other."""
    rng = np.random.default_rng(31)
    xs = [make(n, rng) for make in KINDS.values() for n in (9, 30)]
    for maxdim in (1, 2):
        how = dict(maxdim=maxdim, coeff=prime, distance_matrix=True, do_cocycles=True)
        want = [everything(ripser(x, **how)) for x in xs]
        for workers in (1, 4):
            got = ripser_batch(xs, workers=workers, **how)
            assert [everything(g) for g in got] == want, (workers, maxdim)


def test_a_batch_takes_sparse_matrices_and_arguments_of_their_own():
    """A matrix of a batch may be sparse and have arguments that differ from
    those of the others."""
    rng = np.random.default_rng(32)
    d = KINDS["torus"](40, rng)
    keep = np.isfinite(d) & (rng.random(d.shape) < 0.8)
    xs = [upper_entries(d, keep), d, upper_entries(d)]
    own = [{"thresh": 0.8}, {}, {"thresh": 1.1, "do_cocycles": True}]
    how = dict(maxdim=1, coeff=47, distance_matrix=True)
    want = [everything(ripser(x, **{**how, **o})) for x, o in zip(xs, own)]
    got = ripser_batch(xs, workers=2, per_matrix=own, **how)
    assert [everything(g) for g in got] == want


def _columns(d):
    return everything(ripser(d, maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True))
