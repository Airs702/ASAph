"""Calls from several threads and processes, and the reports on progress."""

import multiprocessing
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from threading import Barrier

import numpy as np
import pytest

from asaph import _core, ripser, ripser_batch
from inputs import KINDS, everything, upper_entries

FORMS = {"dense": np.asarray, "sparse": upper_entries}
COLUMNS = "ASAPH_ONE_PASS_H1"


def compute(d):
    return everything(ripser(d, maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True))


@pytest.mark.parametrize("columns", [False, True])
@pytest.mark.parametrize("form", FORMS)
def test_calls_at_the_same_time(form, columns, monkeypatch):
    if columns:
        monkeypatch.setenv(COLUMNS, "0")
    rng = np.random.default_rng(21)
    inputs = [FORMS[form](KINDS[kind](90, rng)) for kind in ("sphere", "torus", "rounded sphere")]
    want = [compute(x) for x in inputs]
    gate = Barrier(6)

    def one(k):
        gate.wait()
        return compute(inputs[k % 3])

    with ThreadPoolExecutor(6) as pool:
        got = list(pool.map(one, range(6)))
    assert got == want * 2


def allow_no_threads():
    import resource

    resource.setrlimit(resource.RLIMIT_NPROC, (0, 0))


@pytest.mark.skipif(sys.platform != "linux", reason="fork is only safe with NumPy on Linux")
@pytest.mark.parametrize("prepare", [None, allow_no_threads])
def test_forked_children_do_not_hang(prepare, monkeypatch):
    monkeypatch.setenv(COLUMNS, "0")
    d = KINDS["sphere"](200, np.random.default_rng(22))
    want = compute(d)  # starts the threads of this process
    with multiprocessing.get_context("fork").Pool(2, prepare) as pool:
        assert pool.map_async(compute, [d] * 4).get(timeout=60) == [want] * 4


def alone_and_batched(d):
    """What a single call and a batch of two copies of `d` give, for a forked
    child to compute."""
    how = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
    alone = everything(ripser(d, **how))
    return alone, [everything(g) for g in ripser_batch([d, d], workers=1, **how)]


@pytest.mark.skipif(sys.platform != "linux", reason="fork is only safe with NumPy on Linux")
def test_a_batch_works_where_no_thread_can_be_started():
    """A child that may not start a thread computes a batch as it computes a
    single call."""
    d = KINDS["sphere"](60, np.random.default_rng(30))
    with multiprocessing.get_context("fork").Pool(1, allow_no_threads) as pool:
        alone, batched = pool.apply_async(alone_and_batched, (d,)).get(timeout=60)
    assert batched == [alone, alone]


def allow_one_more_thread():
    """`RLIMIT_NPROC` one above the tasks the real UID has now: the system
    starts one more thread for this process, and no second one."""
    import os
    import resource

    uid = os.getuid()
    tasks = 0
    for name in os.listdir("/proc"):
        if not name.isdigit():
            continue
        try:
            with open(f"/proc/{name}/status") as status:
                fields = dict(
                    line.split(":", 1) for line in status.read().splitlines() if ":" in line
                )
            if int(fields["Uid"].split()[0]) == uid:
                tasks += int(fields["Threads"])
        except (OSError, KeyError, ValueError, IndexError):
            # a process that ends while it is read
            continue
    # Another process of the same user that starts a thread meanwhile takes the
    # slot: the batch is computed all the same, on the calling thread.
    resource.setrlimit(resource.RLIMIT_NPROC, (tasks + 1, tasks + 1))


def alone_and_batched_where_one_more_thread(d, how, send):
    """What a single call and a batch of two copies of `d` give, for a forked
    child that may start one more thread."""
    allow_one_more_thread()
    alone = everything(ripser(d, **how))
    send.send((alone, [everything(g) for g in ripser_batch([d, d], workers=1, **how)]))


@pytest.mark.skipif(sys.platform != "linux", reason="fork is only safe with NumPy on Linux")
def test_a_batch_works_where_only_one_more_thread_can_be_started():
    """A child that may start one more thread computes a batch as it computes a
    single call. The worker that takes the last thread cannot build the pool of
    its item; where it computes the item all the same, its columns wait for the
    threads of a pool that a forked child does not have."""
    x = np.random.default_rng(39).normal(size=(60, 3))
    d = np.linalg.norm(x[:, None, :] - x[None, :, :], axis=2)
    # A prime above 127: the column reduction, which asks the threads of the
    # process for its columns.
    how = dict(maxdim=2, coeff=131, distance_matrix=True)
    ripser(d, **how)  # starts the threads of this process
    context = multiprocessing.get_context("fork")
    mine, theirs = context.Pipe()
    # A process, not a pool: a pool starts threads in the parent after its fork,
    # which the child would not count.
    process = context.Process(
        target=alone_and_batched_where_one_more_thread, args=(d, how, theirs)
    )
    process.start()
    theirs.close()
    try:
        finished = False
        for _ in range(600):
            if mine.poll(0.1):
                finished = True
                break
            if not process.is_alive():
                # what it sent before it ended
                finished = mine.poll(1)
                break
        assert finished, f"the batch did not finish in 60 s (child: {process.exitcode})"
        alone, batched = mine.recv()
    finally:
        process.join(timeout=5)
        if process.is_alive():
            process.terminate()
            process.join()
    assert batched == [alone, alone]


ONE_PASS = """
import numpy as np
from asaph import ripser

def threads():
    return next(line for line in open("/proc/self/status") if line.startswith("Threads"))

d = np.abs(np.subtract.outer(*[np.random.default_rng(27).random(60)] * 2))
before = threads()
ripser(d, maxdim=2, distance_matrix=True)
assert threads() == before, (before, threads())
"""


@pytest.mark.skipif(sys.platform != "linux", reason="reads /proc")
def test_one_pass_starts_no_threads(monkeypatch):
    monkeypatch.delenv("RAYON_NUM_THREADS", raising=False)
    subprocess.run([sys.executable, "-c", ONE_PASS], check=True)


@pytest.mark.parametrize("columns", [False, True])
@pytest.mark.parametrize("fails", [False, True])
def test_callback(columns, fails, monkeypatch):
    if columns:
        monkeypatch.setenv(COLUMNS, "0")
    d = KINDS["sphere"](60, np.random.default_rng(23))
    events = []

    def tell(done, total, what):
        events.append((done, total, what))
        if fails:
            raise RuntimeError("from the callback")

    want = _core.ripser_square(d, 2, np.inf, 47, True)
    got = _core.ripser_square(
        d, 2, np.inf, 47, True, progress_callback=tell, progress_update_interval=0.0
    )
    assert everything(got) == everything(want)
    assert len(events) > 2 and all(0 <= done <= total for done, total, _ in events)
    assert events[-1][0] == events[-1][1] and events[-1][2].startswith("Completed")


def test_dimensions_without_work_are_not_reported():
    triangle = np.ones((3, 3)) - np.eye(3)
    events = []

    def tell(*event):
        events.append(event)

    _core.ripser_square(triangle, 3, np.inf, 47, False, progress_callback=tell)
    assert events and all(total > 0 for _, total, _ in events)


def test_progress_bar(capfd):
    pytest.importorskip("tqdm")
    d = KINDS["sphere"](60, np.random.default_rng(24))
    want = ripser(d, maxdim=2, distance_matrix=True)
    got = ripser(
        d, maxdim=2, distance_matrix=True, progress_bar=True, progress_update_interval=0.0
    )
    assert everything(got) == everything(want)
    assert "100%" in capfd.readouterr().err


def test_a_refused_call_leaves_nothing_behind():
    d = KINDS["sphere"](40, np.random.default_rng(25))
    want = compute(d)
    with ThreadPoolExecutor(2) as pool:
        with pytest.raises(ValueError, match="prime"):
            pool.submit(ripser, d, 2, np.inf, 4, True).result()
        assert pool.submit(compute, d).result() == want
def test_a_batch_beside_single_calls():
    """A batch has pools of its own: calls beside it give what they give
    alone."""
    rng = np.random.default_rng(26)
    xs = [KINDS[kind](90, rng) for kind in ("sphere", "torus", "rounded sphere")]
    want = [compute(x) for x in xs]
    gate = Barrier(4)

    def one_batch():
        gate.wait()
        how = dict(maxdim=2, coeff=47, distance_matrix=True, do_cocycles=True)
        return [everything(g) for g in ripser_batch(xs, **how)]

    def one_call(k):
        gate.wait()
        return compute(xs[k])

    with ThreadPoolExecutor(4) as pool:
        batched = pool.submit(one_batch)
        calls = [pool.submit(one_call, k) for k in range(3)]
        assert batched.result() == want
        assert [call.result() for call in calls] == want


def test_a_batch_reports_every_matrix():
    """Every matrix of a batch reports its own progress."""
    rng = np.random.default_rng(27)
    xs = [KINDS["sphere"](60, rng) for _ in range(3)]
    seen = []

    def tell(job, done, total, what):
        seen.append((job, done, total))

    settings = [(2, np.inf, 47, True, False)] * 3
    got = _core.ripser_batch(xs, settings, tell, 0.0, 2)
    assert [everything(g) for g in got] == [compute(x) for x in xs]
    assert {job for job, _, _ in seen} == {0, 1, 2}
    for job in range(3):
        last = [event for event in seen if event[0] == job][-1]
        assert last[1] == last[2]


def test_progress_bars_of_a_batch(capfd):
    pytest.importorskip("tqdm")
    rng = np.random.default_rng(28)
    xs = [KINDS["sphere"](60, rng) for _ in range(3)]
    how = dict(maxdim=2, coeff=47, distance_matrix=True)
    want = [everything(ripser(x, **how)) for x in xs]
    got = ripser_batch(xs, progress_bar=True, progress_update_interval=0.0, **how)
    assert [everything(g) for g in got] == want
    # tqdm writes the last state of a bar twice
    assert capfd.readouterr().err.count("100%") >= 3


def test_a_refused_matrix_is_named_and_the_others_are_computed():
    d = KINDS["sphere"](40, np.random.default_rng(29))
    want = compute(d)
    with pytest.raises(ValueError, match="1 of 3 matrices failed: matrix 1: .*prime"):
        ripser_batch(
            [d, d, d],
            maxdim=2,
            coeff=47,
            distance_matrix=True,
            per_matrix=[{}, {"coeff": 4}, {}],
        )
    assert compute(d) == want


def test_a_matrix_that_cannot_be_read_is_named():
    """A matrix that is refused while it is converted or copied is named."""
    d = KINDS["sphere"](40, np.random.default_rng(33))
    bad = d.copy()
    bad[0, 1] = np.nan
    with pytest.raises(ValueError, match="matrix 1: NaN distance found at index 0"):
        ripser_batch([d, bad], distance_matrix=True)
    with pytest.raises(ValueError, match="matrix 1: Distance matrix is not square"):
        ripser_batch([d, np.ones((3, 4))], distance_matrix=True)
    with pytest.raises(TypeError, match="matrix 1: per_matrix takes"):
        ripser_batch([d, d], distance_matrix=True, per_matrix=[{}, {"distance_matrix": True}])
