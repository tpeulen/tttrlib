# SPDX-License-Identifier: MIT
"""The burst likelihood against a closed formula and against plain matrix exponentials.

Model: Gopich, Kim, Chung, J. Chem. Phys. 159 (2023). The comparison builds the
operators of the model as dense matrices and uses only `scipy.linalg.expm`, an
integer matrix power and a linear solve: no eigenvectors anywhere.
"""
import numpy as np
import pytest
from scipy.linalg import expm

import tttrlib


def _model(states, colours, cells, qmax, gap, least, times, colour, offsets):
    ml = tttrlib.BurstML()
    ml.set_n_states(states)
    ml.set_n_colours(colours)
    ml.set_jmax(cells)
    ml.set_qmax(qmax)
    ml.set_t_th(gap)
    ml.set_n_th(least)
    ml.set_burst_data([float(t) for t in times], [int(c) for c in colour],
                      [int(o) for o in offsets])
    return ml


def _reference(n0, tau, k, f, eff, bg, cells, qmax, gap, least,
               times, colour, offsets, signal=None, dark=None):
    states, colours = len(n0), len(bg)
    n0, bg, eff = np.asarray(n0), np.asarray(bg), np.atleast_2d(eff)
    p, left = [], 1.0
    for share in f:
        p.append(left * share)
        left -= p[-1]
    p = np.array(p + [left])

    h = qmax / cells
    edge = h * np.arange(1, cells + 1)
    centre = edge - h / 2
    diffusion = np.zeros((cells, cells))
    for j in range(cells):
        if j > 0:
            diffusion[j - 1, j] = edge[j - 1] ** 2 / (centre[j] * h) ** 2
        if j < cells - 1:
            diffusion[j + 1, j] = edge[j] ** 2 / (centre[j] * h) ** 2
    diffusion -= np.diag(diffusion.sum(axis=0))
    exchange = np.zeros((states, states))
    for i, rate in enumerate(k):
        both = p[i] + p[i + 1]
        exchange[i + 1, i] = rate * p[i + 1] / both
        exchange[i, i + 1] = rate * p[i] / both
    exchange -= np.diag(exchange.sum(axis=0))

    bright = n0[:, None] * np.exp(-2 * centre ** 2)
    molecule = [e[:, None] * bright for e in eff]
    molecule.append(bright - sum(molecule))
    total = (bright + bg.sum()).ravel()
    evolve = (np.kron(np.diag(1 / np.asarray(tau)), diffusion)
              + np.kron(exchange, np.eye(cells)) - np.diag(total))
    size = states * cells

    wait = expm(evolve * gap)
    double = np.zeros((2 * size, 2 * size))
    double[:size, :size], double[:size, size:] = evolve, np.eye(size)
    another = np.diag(total) @ expm(double * gap)[:size, size:]
    begin = wait @ np.outer(p, centre ** 2).ravel()
    norm = np.abs(wait @ np.linalg.matrix_power(another, least - 1)
                  @ np.linalg.solve(np.eye(size) - another, total * begin)).sum()

    result = 0.0
    for a, b in zip(offsets[:-1], offsets[1:]):
        if b - a < 2:
            continue
        y, log_scale = begin, 0.0
        for m in range(a, b):
            if m > a:
                y = expm(evolve * (times[m] - times[m - 1])) @ y
            c = colour[m]
            if signal is None:
                rate = molecule[c] + bg[c]
            else:
                rate = molecule[c] * signal[m][:, None] + bg[c] * dark[m]
            y = rate.ravel() * y
            log_scale += np.log(y.sum())
            y = y / y.sum()
        result += np.log(np.abs(wait @ y).sum()) + log_scale - np.log(norm)
    return result


def _photons(rng, colours, sizes, mean_wait):
    times, offsets = [], [0]
    for n in sizes:
        times.append(np.cumsum(rng.exponential(mean_wait, n)))
        offsets.append(offsets[-1] + n)
    colour = rng.integers(0, colours, offsets[-1])
    return np.concatenate(times), colour, offsets


CASES = {
    "1 state, 2 colours": dict(n0=[80.0], tau=[0.7], k=[], f=[], eff=[[0.3]], bg=[1.5, 0.6]),
    "2 states, 2 colours": dict(n0=[150.0, 90.0], tau=[0.8, 2.5], k=[0.9], f=[0.35],
                                eff=[[0.85, 0.25]], bg=[2.5, 0.8]),
    "2 states, 3 colours": dict(n0=[120.0, 60.0], tau=[1.2, 0.6], k=[3.0], f=[0.7],
                                eff=[[0.5, 0.1], [0.2, 0.3]], bg=[1.0, 0.5, 2.0]),
    "3 states, 2 colours": dict(n0=[100.0, 140.0, 70.0], tau=[1.0, 1.0, 3.0], k=[0.5, 6.0],
                                f=[0.2, 0.6], eff=[[0.9, 0.5, 0.1]], bg=[0.7, 1.9]),
    "3 states, 3 colours": dict(n0=[100.0, 140.0, 70.0], tau=[1.0, 2.0, 0.5], k=[2.0, 0.1],
                                f=[0.5, 0.5], eff=[[0.6, 0.3, 0.1], [0.1, 0.4, 0.2]],
                                bg=[0.7, 1.9, 0.0]),
}


@pytest.mark.parametrize("marks", [False, True], ids=["colours", "micro times"])
@pytest.mark.parametrize("name", CASES)
def test_likelihood_equals_matrix_exponentials(name, marks):
    case = CASES[name]
    states, colours = len(case["n0"]), len(case["bg"])
    rng = np.random.default_rng(5)
    times, colour, offsets = _photons(rng, colours, [14, 9, 1, 22], 0.02)
    grid = dict(cells=7, qmax=2.5, gap=0.15, least=8)
    ml = _model(states, colours, grid["cells"], grid["qmax"], grid["gap"], grid["least"],
                times, colour, offsets)
    extra = {}
    if marks:
        extra = dict(signal=rng.uniform(0.01, 0.3, (len(times), states)),
                     dark=rng.uniform(0.01, 0.1, len(times)))
        ml.set_microtime_emissions(extra["signal"].ravel().tolist(), extra["dark"].tolist())
    params = (case["n0"] + case["tau"] + case["k"] + case["f"]
              + [e for row in case["eff"] for e in row] + case["bg"])
    expected = _reference(**case, **grid, times=times, colour=colour, offsets=offsets, **extra)
    assert -ml.neg_log_likelihood(params) == pytest.approx(expected, rel=1e-9)


@pytest.mark.parametrize("least", [2, 7.5, 40])
def test_one_state_in_one_cell_is_a_poisson_process(least):
    # A constant rate N: the photon factors, no photon for the gap at the end,
    # and the chance of a burst with enough photons.
    n0, eff, bg, qmax, gap = 60.0, 0.7, np.array([1.0, 2.0]), 1.0, 0.05
    times, colour = np.array([0.0, 0.01, 0.04, 0.05, 0.09]), np.array([0, 1, 0, 0, 1])
    bright = n0 * np.exp(-2 * (qmax / 2) ** 2)
    rate = np.array([eff, 1 - eff]) * bright + bg
    total = rate.sum()
    expected = (np.log(rate[colour]).sum() - total * (times[-1] - times[0]) - total * gap
                - np.log(total) - (least - 1) * np.log(-np.expm1(-total * gap)))
    ml = _model(1, 2, 1, qmax, gap, least, times, colour, [0, 5])
    value = -ml.neg_log_likelihood([n0, 0.8, eff, *bg])
    assert value == pytest.approx(expected, rel=1e-11)


def test_identical_states_are_one_state():
    rng = np.random.default_rng(2)
    times, colour, offsets = _photons(rng, 2, [40, 35], 0.01)
    one = _model(1, 2, 20, 4.0, 0.3, 30, times, colour, offsets)
    two = _model(2, 2, 20, 4.0, 0.3, 30, times, colour, offsets)
    a = one.neg_log_likelihood([150.0, 1.1, 0.4, 2.0, 1.0])
    b = two.neg_log_likelihood([150.0, 150.0, 1.1, 1.1, 0.7, 0.3, 0.4, 0.4, 2.0, 1.0])
    empty = two.neg_log_likelihood([150.0, 99.0, 1.1, 0.4, 0.7, 1.0, 0.4, 0.9, 2.0, 1.0])
    assert b == pytest.approx(a, rel=1e-10)
    assert empty == pytest.approx(a, rel=1e-10)


def test_long_bursts_do_not_underflow():
    rng = np.random.default_rng(3)
    times, colour, offsets = _photons(rng, 2, [6000], 0.02)
    ml = _model(2, 2, 10, 4.0, 0.3, 30, times, colour, offsets)
    good = [150.0, 90.0, 0.8, 2.5, 0.9, 0.35, 0.6, 0.4, 2.5, 0.8]
    assert np.isfinite(ml.neg_log_likelihood(good))


def test_impossible_photons_and_bad_arguments():
    ml = _model(1, 2, 5, 2.0, 0.1, 2, [0.0, 0.01, 0.02], [0, 1, 0], [0, 3])
    never = [50.0, 1.0, 0.0, 0.0, 0.0]      # colour 0 cannot occur
    value = ml.neg_log_likelihood(never)
    assert np.isfinite(value)
    ml.set_microtime_emissions([1.0] * 3, [1.0] * 3)
    assert ml.neg_log_likelihood(never) == np.inf
    assert ml.neg_log_likelihood([0.0, 1.0, 0.5, 1.0, 1.0]) == np.inf
    assert ml.neg_log_likelihood([50.0, -1.0, 0.5, 1.0, 1.0]) == np.inf
    ml.set_n_states(2)
    with pytest.raises(ValueError):
        ml.neg_log_likelihood([50.0, 50.0, 1.0, 1.0, 1.0, 0.5, 0.5, 0.5, 1.0, 1.0])
    ml.clear_microtime_emissions()
    with pytest.raises(ValueError):
        ml.neg_log_likelihood([50.0, 1.0, 0.5, 1.0, 1.0])
