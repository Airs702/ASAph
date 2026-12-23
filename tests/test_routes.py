"""Every way through the engine gives the same bars and the same cocycles, bit
for bit and in the same order."""

import multiprocessing
import re

import numpy as np
import pytest

from edgewise import ripser
from inputs import KINDS, everything, upper_entries

COLUMNS = {"EDGEWISE_ONE_PASS_H1": "0"}
NO_SWEEP = {**COLUMNS, "EDGEWISE_SWEEP_AT": "1000000000"}
SHORT_QUEUES = {"EDGEWISE_BUCKET_AT": "2", "EDGEWISE_BUCKETS": "8"}

# switches, and what stderr says of the route they lead to
ROUTES = {
    "H1 in one pass, H2 by columns": ({"EDGEWISE_ONE_PASS_H2": "0"}, "COLUMNSTATS dim=2"),
    "one pass, equal lengths too": ({"EDGEWISE_ONE_PASS_H2": "1"}, "STARSTATS"),
    "one pass without shortcuts": ({"EDGEWISE_STARS_SLOW": "1"}, "STARSTATS"),
    "all columns stored": ({**COLUMNS, "EDGEWISE_FILTER_APPARENT": "0"}, "COLUMNSTATS dim=1"),
    "no list of edges": ({**COLUMNS, "EDGEWISE_EDGE_FILTER": "0"}, "COLUMNSTATS dim=1"),
    "looking ahead": (
        {**COLUMNS, "EDGEWISE_APPARENT": "1", "EDGEWISE_APPARENT_CHUNK": "7"},
        "COLUMNSTATS dim=1",
    ),
    "looking ahead alone": (
        {**COLUMNS, "EDGEWISE_APPARENT": "1", "EDGEWISE_APPARENT_PAR": "0"},
        "COLUMNSTATS dim=1",
    ),
    "sweep at once": ({**COLUMNS, "EDGEWISE_SWEEP_AT": "0"}, "swept_columns=[1-9]"),
    "no sweep": (NO_SWEEP, "swept_columns=0"),
    "no sweep, split queues": ({**NO_SWEEP, **SHORT_QUEUES}, "swept_columns=0"),
    "no sweep, split queues, no table": (
        {**NO_SWEEP, **SHORT_QUEUES, "EDGEWISE_DIAMETER_TABLE": "0"},
        "swept_columns=0",
    ),
    "no sweep, one queue": ({**NO_SWEEP, "EDGEWISE_BUCKET_QUEUE": "0"}, "swept_columns=0"),
    "lengths compared one by one": (
        {**COLUMNS, "EDGEWISE_COFACET_EARLY_EXIT": "1"},
        "COLUMNSTATS dim=1",
    ),
    "lengths compared at the end": (
        {**COLUMNS, "EDGEWISE_COFACET_EARLY_EXIT": "0"},
        "COLUMNSTATS dim=1",
    ),
    "no copy by rows": ({**COLUMNS, "EDGEWISE_ROW_READS": "0"}, "COLUMNSTATS dim=1"),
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
                    m.setenv("EDGEWISE_ONE_PASS_H1", "0")
                    want = everything(ripser(x, distance_matrix=True, **how))
                with monkeypatch.context() as m:
                    m.setenv("EDGEWISE_STATS", "1")
                    for switch, value in switches.items():
                        m.setenv(switch, value)
                    got = everything(ripser(x, distance_matrix=True, **how))
                assert got == want, (name, how)
                heard += bool(re.search(sign, capfd.readouterr().err))
    # large primes always go by columns, and are not swept
    assert heard or (prime == 251 and sign in ("STARSTATS", "swept_columns=[1-9]"))


@pytest.mark.parametrize("prime", [2, 3, 127])
def test_the_default_agrees_with_the_columns(prime, monkeypatch, capfd):
    monkeypatch.setenv("EDGEWISE_STATS", "1")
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
                m.setenv("EDGEWISE_ONE_PASS_H1", "0")
                want = ripser(x, distance_matrix=True, **how)
            assert everything(got) == everything(want), (name, how)
            # lower dimensions do not depend on how far one goes
            lower = ripser(x, distance_matrix=True, **{**how, "maxdim": maxdim - 1})
            assert everything(lower)[0] == everything(got)[0][:-1]
            assert everything(lower)[1] == everything(got)[1][:-1]
    assert all(routes.values()), routes


@pytest.mark.parametrize(
    "switch, value", [("RAYON_NUM_THREADS", "1"), ("EDGEWISE_BLOCK_SCAN", "0")]
)
def test_what_is_read_once(switch, value, monkeypatch):
    """The number of threads and the block scan are settled at the first call:
    another process is asked."""
    monkeypatch.setenv("EDGEWISE_ONE_PASS_H1", "0")
    d = KINDS["torus"](220, np.random.default_rng(13))
    want = _columns(d)
    monkeypatch.setenv(switch, value)
    with multiprocessing.get_context("spawn").Pool(1) as pool:
        assert pool.apply(_columns, (d,)) == want


def _columns(d):
    return everything(ripser(d, maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True))
