# Derived from canns-lib 0.12.0 (Copyright 2025 Sichao He), changed.
# Licensed under the Apache License, Version 2.0: see LICENSE and NOTICE.
"""Persistent cohomology of Vietoris-Rips filtrations.

`ripser` takes the arguments of the function of that name in ripser.py and
returns a dictionary of the same form, so it can be used in its place.
`ripser_batch` does that for a list of matrices at once.
"""

import os
import sys
import warnings
from numbers import Real

import numpy as np
from scipy import sparse

try:
    from . import _core
except ImportError as error:
    raise ImportError(
        "the compiled part of asaph is missing: build it with 'maturin develop --release'"
    ) from error

__all__ = ["ripser", "ripser_batch"]
__version__ = _core.__version__


def ripser(
    X,
    maxdim=1,
    thresh=np.inf,
    coeff=2,
    distance_matrix=False,
    do_cocycles=False,
    metric="euclidean",
    n_perm=None,
    verbose=False,
    progress_bar=False,
    progress_update_interval=3.0,
    *,
    metric_p=2.0,
):
    """Bars, and on request cocycles, of the Vietoris-Rips filtration of X.

    Parameters
    ----------
    X : array (n_samples, n_features), or a distance matrix, dense or sparse
        Of a distance matrix only the entries above the diagonal are read, and
        of a sparse one the diagonal too: the births of the points. A pair that
        a sparse matrix does not list, or lists at distance infinity, is never
        joined. In a dense matrix pairs at distance infinity are left out if
        they are 5 % of all or more. If there are fewer, every point has one
        and thresh is infinite, they come in as the last edges, which changes
        no bar but takes longer. A negative distance is refused, unless it is a
        rounding error of zero or a sparse matrix is taken with maxdim=0.
        Distances are compared as float32.
    maxdim : int
        The highest dimension wanted.
    thresh : float
        Longer edges are left out. A bar that is still open there has death
        infinity.
    coeff : int
        Coefficients are taken modulo this prime, at most 251.
    distance_matrix : bool
        X is a distance matrix, not points.
    do_cocycles : bool
        Give a representative cocycle for every bar from dimension 1 on.
    metric : str or callable
        How to measure points; see `sklearn.metrics.pairwise_distances`.
    n_perm : int
        Not implemented: ignored with a warning.
    verbose : bool
        Say on stderr what is being done.
    progress_bar : bool
        Show a progress bar, if tqdm is installed.
    progress_update_interval : float
        Seconds between two updates of the bar.
    metric_p : float
        The exponent for metric="minkowski", at least 1.

    Returns
    -------
    dict
        dgms : for every dimension an array of rows (birth, death)
        cocycles : for every dimension a list of arrays, one per bar, with a
            row (vertices of a simplex, coefficient) per simplex
        num_edges : the number of edges up to the threshold
        dperm2all : the distance matrix
        idx_perm, r_cover : all points, and 0, as without `n_perm` in ripser.py
    """
    metric, metric_options = _metric(metric, metric_p)
    if not isinstance(X, np.ndarray) and not sparse.issparse(X):
        X = np.array(X)
    if n_perm is not None:
        warnings.warn("n_perm is not implemented and is ignored")

    dm, thresh = _distance_matrix(X, distance_matrix, metric, metric_options, thresh, verbose)
    n = dm.shape[0]

    progress = _ProgressBar() if progress_bar else None
    options = (
        maxdim,
        thresh,
        coeff,
        do_cocycles,
        verbose,
        progress,
        progress_update_interval,
    )
    try:
        if sparse.issparse(dm):
            result = _core.ripser_sparse(*_entries(dm), n, *options)
        else:
            # float64 is read as it is, anything else goes through float32
            dtype = np.float64 if dm.dtype == np.float64 else np.float32
            result = _core.ripser_square(np.require(dm, dtype, "A"), *options)
    finally:
        if progress is not None:
            progress.close()
    return {
        **result,
        "dperm2all": dm,
        "idx_perm": np.arange(n),
        "r_cover": 0.0,
    }


def _distance_matrix(X, distance_matrix, metric, metric_options, thresh, verbose):
    """The distance matrix to compute with, and the threshold that goes with it."""
    if not distance_matrix:
        if X.ndim == 2 and X.shape[0] == X.shape[1] and metric != "precomputed":
            warnings.warn("X is square, but its rows are taken as points: distance_matrix is False")
        dm = _pairwise_distances(X, metric=metric, **metric_options)
    elif X.shape[0] == X.shape[1]:
        dm = X
    else:
        raise ValueError("Distance matrix is not square")
    if thresh == np.inf and not sparse.issparse(dm):
        thresh = _leave_out_missing_pairs(dm, verbose)
    return dm, thresh


def ripser_batch(
    Xs,
    maxdim=1,
    thresh=np.inf,
    coeff=2,
    distance_matrix=False,
    do_cocycles=False,
    metric="euclidean",
    n_perm=None,
    verbose=False,
    progress_bar=False,
    progress_update_interval=3.0,
    *,
    metric_p=2.0,
    workers=None,
    per_matrix=None,
):
    """What `ripser` gives for every X in Xs, in the order of Xs.

    Every matrix is read, cleaned and sorted first, on all the cores; the passes
    over the edges follow, one matrix on one thread each. The bars and the
    cocycles are those of the calls one after the other.

    Parameters
    ----------
    Xs : list
        What `ripser` takes, once for every matrix.
    maxdim, thresh, coeff, distance_matrix, do_cocycles, metric, n_perm, verbose
        As in `ripser`, for every matrix.
    progress_bar : bool
        Show a progress bar for every matrix, if tqdm is installed.
    progress_update_interval : float
        Seconds between two updates of a bar.
    metric_p : float
        The exponent for metric="minkowski", at least 1.
    workers : int
        How many matrices are computed at the same time; the cores by default.
    per_matrix : list of dict
        For every matrix, the arguments that differ from those above: `maxdim`,
        `thresh`, `coeff`, `do_cocycles` and `verbose`. The others are taken
        once for the whole batch.

    Returns
    -------
    list of dict
        What `ripser` returns, once for every X.

    Raises
    ------
    ValueError
        Where a matrix is refused, as in `ripser`, with the matrix named
        (`matrix 1: ...`). A matrix that cannot be copied is refused before any
        other is computed; one that the batch refuses does not stop the others,
        and the message names every matrix that was.
    TypeError
        Where `per_matrix` gives a matrix an argument that is not one of the
        five above.
    """
    Xs = list(Xs)
    metric, metric_options = _metric(metric, metric_p)
    if n_perm is not None:
        warnings.warn("n_perm is not implemented and is ignored")
    shared = dict(maxdim=maxdim, thresh=thresh, coeff=coeff, do_cocycles=do_cocycles, verbose=verbose)
    own = [{}] * len(Xs) if per_matrix is None else list(per_matrix)
    if len(own) != len(Xs):
        raise ValueError("per_matrix needs one entry for every matrix")
    jobs, settings, matrices = [], [], []
    for index, (X, overrides) in enumerate(zip(Xs, own)):
        unknown = set(overrides) - set(shared)
        if unknown:
            raise TypeError(
                f"matrix {index}: per_matrix takes {sorted(shared)}, not {sorted(unknown)}"
            )
        how = {**shared, **overrides}
        try:
            if not isinstance(X, np.ndarray) and not sparse.issparse(X):
                X = np.array(X)
            dm, how["thresh"] = _distance_matrix(
                X, distance_matrix, metric, metric_options, how["thresh"], how["verbose"]
            )
            if sparse.issparse(dm):
                jobs.append((*_entries(dm), dm.shape[0]))
            else:
                # float64 is read as it is, anything else goes through float32
                dtype = np.float64 if dm.dtype == np.float64 else np.float32
                jobs.append(np.require(dm, dtype, "A"))
        except ValueError as error:
            raise ValueError(f"matrix {index}: {error}") from error
        except TypeError as error:
            raise TypeError(f"matrix {index}: {error}") from error
        settings.append(tuple(how[name] for name in shared))
        matrices.append(dm)
    bars = [_ProgressBar(k) if progress_bar else None for k in range(len(jobs))]

    def tell(job, done, total, what):
        bars[job](done, total, what)

    try:
        results = _core.ripser_batch(
            jobs, settings, tell if progress_bar else None, progress_update_interval, workers or 0
        )
    finally:
        for bar in bars:
            if bar is not None:
                bar.close()
    return [
        {**result, "dperm2all": dm, "idx_perm": np.arange(dm.shape[0]), "r_cover": 0.0}
        for result, dm in zip(results, matrices)
    ]


def _metric(metric, p):
    """The metric and its options for sklearn."""
    if isinstance(p, (bool, np.bool_)) or not isinstance(p, Real):
        raise TypeError("metric_p must be a real number")
    if not np.isfinite(p) or p < 1:
        raise ValueError("metric_p must be finite and >= 1")
    if metric != "minkowski":
        if p != 2:
            raise ValueError("metric_p is only used with metric='minkowski'")
        return metric, {}
    # sklearn computes the two in different precisions
    return ("euclidean", {}) if p == 2 else (metric, {"p": float(p)})


def _pairwise_distances(*args, **kwargs):
    # imported here because it takes a second, and distance matrices do not
    # need it
    from sklearn.metrics.pairwise import pairwise_distances

    return pairwise_distances(*args, **kwargs)


# A matrix with a smaller share of missing pairs is taken as it is.
_MISSING = 0.05


def _leave_out_missing_pairs(dm, verbose):
    """A finite threshold for a matrix in which many pairs are at distance
    infinity, an infinite one for others.

    With an infinite threshold such pairs enter the filtration, at its very
    end, and every simplex on them does too. A bar that ends there has death
    infinity, as it has without them: the bars are the same.
    """
    n = dm.shape[0]
    switch = os.environ.get("ASAPH_NO_AUTO_SPARSE", "")
    if n < 2 or switch in ("1", "true", "True", "yes"):
        return np.inf
    finite = np.isfinite(dm)
    np.fill_diagonal(finite, False)
    pairs = int(finite.sum())
    missing = 1.0 - pairs / (n * (n - 1))
    if not pairs or missing < _MISSING:
        return np.inf
    thresh = float(dm[finite].max()) * 2.0 + 1.0
    if verbose:
        print(
            f"asaph: {missing:.1%} of the pairs are missing and are left out "
            f"by the threshold {thresh:.7g}",
            file=sys.stderr,
        )
    return thresh


def _entries(dm):
    """Rows, columns and values of a sparse matrix."""
    coo = dm.tocoo()
    row, col = coo.row, coo.col
    below = row > col
    if below.any():
        n = dm.shape[0]
        above = row[~below].astype(np.int64) * n + col[~below]
        mirrored = col[below].astype(np.int64) * n + row[below]
        lost = int(np.isin(mirrored, above, invert=True).sum())
        if lost:
            warnings.warn(
                f"{lost} pairs are given only below the diagonal of the sparse matrix "
                "and are ignored; give every pair above it (row < col)"
            )
    return row.astype(np.int32), col.astype(np.int32), coo.data.astype(np.float32)


class _ProgressBar:
    """Shows with tqdm, where it is installed, what the engine reports."""

    def __init__(self, position=None):
        self.bar = None
        self.position = position
        try:
            from tqdm import tqdm
        except ImportError:
            tqdm = None
        self.tqdm = tqdm

    def __call__(self, done, total, what):
        if self.tqdm is None:
            return
        if self.bar is not None and self.bar.total != total:
            self.close()
        if self.bar is None:
            if done > 0:
                return
            # a line of its own, where several matrices report at once
            place = {} if self.position is None else {"position": self.position}
            self.bar = self.tqdm(total=total, unit="step", **place)
        self.bar.n = done
        self.bar.set_description(what)
        if done >= total:
            self.close()

    def close(self):
        if self.bar is not None:
            self.bar.close()
            self.bar = None
