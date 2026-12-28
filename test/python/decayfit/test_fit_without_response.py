"""A response whose only light is in channel 0 means "no response" to every fit.

The periodic kernels integrate with the trapezoid rule and count channel 0 of the
response fully in channel 0 of the decay, half after it. Without a response the first
channel came out twice too high, and the lifetimes 2 to 8 % too long at 256 channels.

References: the counts of a periodic decay in a channel, integrated by hand, and the
convolution written out as a sum over all pulses.
"""
import numpy as np
import pytest
import tttrlib

TAU, R0, RHO = 4.0, 0.3, 1.5
FAST = 1.0 / (1.0 / TAU + 1.0 / RHO)


def decay(spectrum, n, period):
    """Light of a periodic decay in each of `n` channels, a pulse at the start of channel 0."""
    dt, i = period / n, np.arange(n)
    return sum(a * tau * (1.0 - np.exp(-dt / tau)) * np.exp(-i * dt / tau) / (1.0 - np.exp(-period / tau))
               for a, tau in np.reshape(spectrum, (-1, 2)))


def convolved(irf, spectrum, period):
    """The same behind a response that is dark in channel 0 (trapezoid rule, all pulses)."""
    n, dt = len(irf), period / len(irf)
    lag = np.arange(-n + 1, n) * dt
    out = np.zeros(n)
    for a, tau in np.reshape(spectrum, (-1, 2)):
        one = np.where(lag > 0, np.exp(-np.abs(lag) / tau), np.where(lag == 0, 0.5, 0.0))
        one = one + np.exp(-(lag + period) / tau) / (1.0 - np.exp(-period / tau))
        out += a * dt * np.array([irf @ one[n - 1 + i - np.arange(n)] for i in range(n)])
    return out


def pulse(n):
    irf = np.zeros(n)
    irf[0] = 1.0
    return irf


def wide(n, period, at=1.5, width=0.15):
    irf = np.exp(-0.5 * ((np.arange(n) * period / n - at) / width) ** 2)
    irf[irf < 1e-9] = 0.0
    return irf / irf.sum()


def fitted(name, counts, irf, period, start, fixed, background=None, **setup):
    """`counts` and `irf`: channels x bins. Returns the parameters and the model curve."""
    channels, n = counts.shape
    problem = tttrlib.DecayFitProblem(channels, n, period / n)
    problem.data = tttrlib.VectorDouble(counts.ravel().tolist())
    problem.irf = tttrlib.VectorDouble(np.broadcast_to(irf, counts.shape).ravel().tolist())
    if background is None:                    # fit_nexp would fit its share, the others hold it at 0
        background = [] if name == "fit_nexp" else np.full(counts.shape, 1.0 / counts.size)
    problem.background = tttrlib.VectorDouble(np.asarray(background).ravel().tolist())
    if name != "fit_nexp":
        setup.setdefault("soft_bifl_scatter_flag", False)
    fit = tttrlib.DecayFit2(name, tttrlib.setup_vector(name, dt=period / n, period=period, **setup),
                            list(problem.irf))
    outcome = fit.fit(start, tttrlib.DecayFitConstraints(tttrlib.VectorInt32(fixed)), problem)
    return np.array(outcome.parameters), np.asarray(problem.model).reshape(channels, n).copy()


def rounded(curves, photons=1e8):
    curves = np.atleast_2d(curves)
    return np.round(curves * photons / curves.sum())


VV, VH = [1.0, TAU, 2 * R0, FAST], [1.0, TAU, -R0, FAST]
CASES = {
    # light in every detection channel, start, fixed, true values
    "fit23": ([VV, VH], [2.5, 0.0, R0, RHO], [0, -1, -1, -1], {0: TAU}),
    "photonmle": ([VV, VH], [2.5, 0.0, R0, RHO], [0, -1, -1, -1], {0: TAU}),
    "fit23, one channel": ([[1.0, TAU]], [2.5, 0.0, 0.0, 1.0], [0, -1, -1, -1], {0: TAU}),
    "photonmle, one channel": ([[1.0, TAU]], [2.5, 0.0, 0.0, 1.0], [0, -1, -1, -1], {0: TAU}),
    "fit24": ([[0.6, 1.0, 0.4, TAU]] * 2, [0.7, 0.0, 3.0, 0.5, 0.0], [0, -1, 0, 0, -1], {0: 1.0, 2: TAU, 3: 0.4}),
    # one of four lifetimes: with a first channel twice too high 4.1 ns describes 4.0 ns better
    "fit25": ([VV, VH], [4.1, TAU, 1.0, 9.0, 0.0, R0], [0, 0, 0, 0, -1, -1], {0: TAU}),
    "fit_nexp": ([[1.0, TAU]] * 2, [2.5, 1.0], [0, -1], {0: TAU}),
    "fit_nexp, one channel": ([[1.0, TAU]], [2.5, 1.0], [0, -1], {0: TAU}),
}


@pytest.mark.parametrize("n, period", [(256, 12.5), (256, 25.0), (1024, 12.5)])
@pytest.mark.parametrize("case", CASES)
def test_the_lifetime_is_the_simulated_one(case, n, period):
    light, start, fixed, truth = CASES[case]
    name = case.split(",")[0]
    counts = rounded([decay(x, n, period) for x in light])
    setup = dict(n_exponentials=1) if name == "fit_nexp" else {}
    x, model = fitted(name, counts, pulse(n), period, start, fixed, **setup)
    for place, value in truth.items():
        assert x[place] == pytest.approx(value, rel=2e-3)
    np.testing.assert_allclose(model[:, 0], counts[:, 0], rtol=3e-3)


@pytest.mark.parametrize("channels", [1, 2])
def test_two_lifetimes_of_the_n_exponential_fit(channels):
    n, period = 256, 12.5
    counts = rounded([decay([0.6, 1.0, 0.4, TAU], n, period)] * channels)
    x, _ = fitted("fit_nexp", counts, pulse(n), period, [0.7, 3.0, 0.5, 0.5], [0, 0, -1, -1], n_exponentials=2)
    np.testing.assert_allclose(sorted(x[:2]), [1.0, TAU], rtol=4e-3)


@pytest.mark.parametrize("channels", [1, 2])
def test_the_n_exponential_fit_called_directly(channels):
    n, period = 256, 12.5
    counts = rounded([decay([1.0, TAU], n, period)] * channels)
    options = tttrlib.DecayFitNExpOptions()
    options.dt, options.period = period / n, period
    out = tttrlib.DecayFitNExp.fit(counts.ravel().tolist(), pulse(n).tolist(), [], [2.5], [1.0], [0], options)
    assert out.lifetimes[0] == pytest.approx(TAU, rel=1e-3)


@pytest.mark.parametrize("name", ["fit23", "photonmle"])
def test_with_a_free_background_share(name):
    """Two free parameters: the search follows the derivatives of the model."""
    n, period = 256, 12.5
    signal = np.array([decay(VV, n, period), decay(VH, n, period)])
    counts = rounded(0.9 * signal / signal.sum() + 0.1 / signal.size)
    x, model = fitted(name, counts, pulse(n), period, [2.5, 0.02, R0, RHO], [0, 0, -1, -1])
    assert x[0] == pytest.approx(TAU, rel=2e-3)
    assert x[1] == pytest.approx(0.1, abs=1e-3)
    np.testing.assert_allclose(model, counts, rtol=3e-3)


@pytest.mark.parametrize("without", [0, 1], ids=["VV", "VH"])
@pytest.mark.parametrize("name", ["fit23", "photonmle", "fit24"])
def test_one_polarisation_without_a_response(name, without):
    """The other one keeps its convolution, and the two keep their ratio."""
    n, period = 256, 12.5
    spectra = CASES[name][0]
    irf = np.array([wide(n, period), wide(n, period)])
    irf[without] = pulse(n)
    curves = np.array([convolved(irf[p], spectra[p], period) for p in (0, 1)])
    curves[without] = decay(spectra[without], n, period)
    counts = rounded(curves)
    _, start, fixed, truth = CASES[name]
    x, model = fitted(name, counts, irf, period, start, fixed)
    for place, value in truth.items():
        assert x[place] == pytest.approx(value, rel=2e-3)
    np.testing.assert_allclose(model, counts, rtol=3e-3, atol=2.0)


@pytest.mark.parametrize("light", [[1.0, 1.0], [0.0, 1.0]], ids=["channels 0 and 1", "channel 1"])
def test_any_other_response_goes_through_the_kernel(light):
    n, period = 256, 12.5
    irf = np.zeros(n)
    irf[:2] = light
    counts = rounded([decay([0.6, 1.0, 0.4, TAU], n, period)] * 2)
    _, model = fitted("fit24", counts, irf, period, [1.0, 0.0, TAU, 0.4, 0.0], [-1] * 5)
    kernel = np.zeros(n)
    tttrlib.fconv_per_cs(fit=kernel, irf=irf, x=np.array([0.6, 1.0, 0.4, TAU]), period=period, dt=period / n)
    np.testing.assert_allclose(model[0], kernel * counts[0].sum() / kernel.sum(), rtol=1e-12)
