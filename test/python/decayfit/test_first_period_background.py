"""A background pattern over a time axis that is longer than the excitation period.

When no photon lies after the first period, the fit leaves those channels out. The part
of the background pattern that is kept then gets the sum of the whole pattern: the fit
is that of a pattern which is 0 after the first period.
"""
import numpy as np
import pytest
import tttrlib

DT, P, N = 0.1, 128, 256                  # 128 channels per period, an axis of 256
PERIOD = P * DT
TAU, GAMMA = 2.0, 0.05


def fitted(pattern, name="fit23", seed=1, photons=6000):
    t = np.arange(N) * DT
    one = np.exp(-0.5 * ((t - 1.0) / 0.15) ** 2)
    one[P:] = 0.0
    irf = np.tile(one, 2)
    setup = tttrlib.setup_vector(name, dt=DT, period=PERIOD, g_factor=1.0, l1=0.0, l2=0.0,
                                 convolution_stop=P - 1, soft_bifl_scatter_flag=False)
    fit = tttrlib.DecayFit2(name, setup, irf.tolist())
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(irf.tolist())
    in_period = np.tile(np.r_[np.ones(P), np.zeros(N - P)], 2) / (2 * P)
    problem.background = tttrlib.VectorDouble(in_period.tolist())
    truth = [TAU, GAMMA, 0.0, 1.0]
    curve = np.asarray(fit.model_curve(truth, problem))
    curve[np.tile(np.arange(N) >= P, 2)] = 0.0
    counts = np.random.default_rng(seed).multinomial(photons, curve / curve.sum()).astype(float)
    problem.data = tttrlib.VectorDouble(counts.tolist())
    problem.background = tttrlib.VectorDouble(np.asarray(pattern, dtype=float).tolist())
    free = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, 0, -1, -1]))
    return fit.fit([1.5, 0.1, 0.0, 1.0], free, problem)


WHOLE = np.ones(2 * N) / (2 * N)                                    # sum 1 over the whole axis
IN_PERIOD = np.tile(np.r_[np.ones(P), np.zeros(N - P)], 2) / (2 * P)  # sum 1 within the period


@pytest.mark.parametrize("seed", [1, 2, 3])
def test_a_pattern_over_the_whole_axis_fits_like_one_within_the_period(seed):
    whole, within = fitted(WHOLE, seed=seed), fitted(IN_PERIOD, seed=seed)
    assert list(whole.parameters) == pytest.approx(list(within.parameters), rel=1e-9)
    assert whole.objective == pytest.approx(within.objective, rel=1e-9)


def test_lifetime_and_background_of_the_simulation_come_back():
    out = [fitted(WHOLE, seed=seed) for seed in range(1, 21)]
    lifetimes = np.array([o.parameters[0] for o in out])
    shares = np.array([o.parameters[1] for o in out])
    assert lifetimes.mean() == pytest.approx(TAU, abs=3.0 * lifetimes.std() / np.sqrt(20) + 0.01)
    assert shares.mean() == pytest.approx(GAMMA, abs=3.0 * shares.std() / np.sqrt(20) + 0.005)
    assert shares.min() > 0.0
