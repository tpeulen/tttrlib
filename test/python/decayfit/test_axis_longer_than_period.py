"""A time axis longer than the excitation period.

Two instruments have one. A counter that times from pulse to pulse (time-tagged
files) has channels that are never filled: 4096 channels of 16 ps, a pulse every
25 ns. A card with a fixed window records what comes after the period: the end of
the decay, and the next pulse when the window reaches it.

Reference for the kernels: the sum over all pulses, written out, without recursion.
Reference for the fits: simulated lifetimes, and the fit of the same data cut after
the period.
"""
import numpy as np
import pytest
import tttrlib

PERIOD = 12.5
DT = 0.05
P = 250                                  # channels per period
AXES = [12.8, 16.4, 25.0, 65.5]          # ns
SPECTRA = [np.array([1.0, 4.0]),         # one species: the scalar kernels
           np.array([0.4, 4.1, 0.3, 1.7, 0.2, 0.6, 0.1, 9.0, 0.5, 2.5])]


def n_channels(axis):
    return int(round(axis / DT))


def response(n, second_pulse, at=1.5, width=0.1):
    """The pulse of the first period; with `second_pulse` those after it, too."""
    t = np.arange(n) * DT
    irf = np.exp(-0.5 * ((t % PERIOD if second_pulse else t) - at) ** 2 / width ** 2)
    irf[irf < 1e-9] = 0.0
    return irf


def all_pulses(irf, spectrum, conv_stop=None):
    """What `irf` and the pulses before the axis send into every channel (trapezoid rule)."""
    n = len(irf)
    irf = irf.copy()
    if conv_stop is not None:
        irf[conv_stop + 1:] = 0.0
    lag = np.arange(n) * DT
    out = np.zeros(n)
    for a, tau in np.reshape(spectrum, (-1, 2)):
        out += a * DT * (np.convolve(irf, np.exp(-lag / tau))[:n] - 0.5 * irf)
        for j in np.flatnonzero(irf[:P]):
            for m in range(1, int(40 * tau / PERIOD) + 3):
                out += a * DT * irf[j] * np.exp(-(lag + m * PERIOD - j * DT) / tau)
    return out


@pytest.mark.parametrize("second_pulse", [False, True])
@pytest.mark.parametrize("spectrum", SPECTRA, ids=["one", "five"])
@pytest.mark.parametrize("axis", AXES)
class TestKernels:

    def test_fconv_per_cs(self, axis, spectrum, second_pulse):
        irf = response(n_channels(axis), second_pulse)
        for conv_stop in (len(irf) - 1, P, P - 1, 60):
            got = np.zeros_like(irf)
            tttrlib.fconv_per_cs(fit=got, irf=irf, x=spectrum, period=PERIOD, conv_stop=conv_stop, dt=DT)
            np.testing.assert_allclose(got, all_pulses(irf, spectrum, conv_stop), rtol=1e-11, atol=1e-13)

    def test_fconv_per(self, axis, spectrum, second_pulse):
        irf = response(n_channels(axis), second_pulse)
        got = np.zeros_like(irf)
        tttrlib.fconv_per(fit=got, irf=irf, x=spectrum, period=PERIOD, dt=DT)
        np.testing.assert_allclose(got, all_pulses(irf, spectrum), rtol=1e-11, atol=1e-13)

    def test_the_first_period_is_that_of_the_short_axis(self, axis, spectrum, second_pulse):
        irf = response(n_channels(axis), second_pulse)
        for kernel in (tttrlib.fconv_per_cs, tttrlib.fconv_per):
            whole, short = np.zeros_like(irf), np.zeros(P)
            kernel(fit=whole, irf=irf, x=spectrum, period=PERIOD, dt=DT)
            kernel(fit=short, irf=irf[:P].copy(), x=spectrum, period=PERIOD, dt=DT)
            np.testing.assert_allclose(whole[:P], short, rtol=1e-12)

    def test_the_jacobian_goes_with_it(self, axis, spectrum, second_pulse):
        irf = response(n_channels(axis), second_pulse)
        n, m = len(irf), len(spectrum)
        fit, jacobian = np.zeros(n), np.zeros((n, m + 1))
        tttrlib.fconv_per_cs_jacobian(fit, jacobian, irf, spectrum, PERIOD, 0.0, dt=DT)
        np.testing.assert_allclose(fit, all_pulses(irf, spectrum), rtol=1e-11, atol=1e-13)
        for k in range(m):
            step = np.zeros(m)
            step[k] = 1e-4 * spectrum[k]
            slope = (all_pulses(irf, spectrum + step) - all_pulses(irf, spectrum - step)) / (2 * step[k])
            np.testing.assert_allclose(jacobian[:, k], slope, rtol=1e-4, atol=1e-7 * np.abs(slope).max())


# ---------------------------------------------------------------------------
# Fits
# ---------------------------------------------------------------------------

MODELS = {
    # name, channels: (light, start, fixed, true lifetimes and where they are)
    ("fit23", 1): ([1.0, 4.0], [2.5, 0.0, 0.0, 1.0], [0, -1, -1, -1], {0: 4.0}),
    ("fit23", 2): (None, [2.5, 0.0, 0.3, 1.5], [0, -1, -1, -1], {0: 4.0}),
    ("fit24", 1): ([0.6, 1.0, 0.4, 4.0], [0.7, 0.0, 3.0, 0.5, 0.0], [0, -1, 0, 0, -1], {0: 1.0, 2: 4.0}),
    ("fit24", 2): ([0.6, 1.0, 0.4, 4.0], [0.7, 0.0, 3.0, 0.5, 0.0], [0, -1, 0, 0, -1], {0: 1.0, 2: 4.0}),
    ("fit_nexp", 1): ([0.6, 1.0, 0.4, 4.0], [0.7, 3.0, 0.5, 0.5], [0, 0, -1, -1], {0: 1.0, 1: 4.0}),
    ("fit_nexp", 2): ([0.6, 1.0, 0.4, 4.0], [0.7, 3.0, 0.5, 0.5], [0, 0, -1, -1], {0: 1.0, 1: 4.0}),
}
KINDS = sorted(MODELS)
IDS = ["%s-%d" % kind for kind in KINDS]


def light(name, channels, irf, photons=1e7):
    """Expected counts, rounded, for `channels` detection channels."""
    if name == "fit23" and channels == 2:                # r0 = 0.3, rho = 1.5 ns
        fast = 1.0 / (1.0 / 4.0 + 1.0 / 1.5)
        curves = [all_pulses(irf, [1.0, 4.0, 0.6, fast]), all_pulses(irf, [1.0, 4.0, -0.3, fast])]
    else:
        curves = [all_pulses(irf, MODELS[name, channels][0])] * channels
    counts = np.array(curves)
    return np.round(counts * photons / counts.sum())


class Fitted:
    """One fit of `counts` (channels x bins) through DecayFit2."""

    def __init__(self, name, counts, irf, **setup):
        channels, n = counts.shape
        problem = tttrlib.DecayFitProblem(channels, n, DT)
        problem.data = tttrlib.VectorDouble(counts.ravel().tolist())
        problem.irf = tttrlib.VectorDouble(np.tile(irf, channels).tolist())
        problem.background = tttrlib.VectorDouble([1.0] * counts.size)      # held at a share of 0
        setup.update(dict(n_exponentials=2) if name == "fit_nexp" else dict(soft_bifl_scatter_flag=False))
        fit = tttrlib.DecayFit2(name, tttrlib.setup_vector(name, dt=DT, period=PERIOD, **setup), list(problem.irf))
        _, start, fixed, places = MODELS[name, channels]
        outcome = fit.fit(start, tttrlib.DecayFitConstraints(tttrlib.VectorInt32(fixed)), problem)
        self.parameters = np.array(outcome.parameters)
        # the components have no names, so a fit may return them in the other order
        self.lifetimes = dict(zip(places, sorted(self.parameters[list(places)])))
        self.results = np.array(outcome.results)
        self.model = np.asarray(problem.model).reshape(channels, n)
        self.score = fit.evaluate(list(outcome.parameters), problem)


@pytest.mark.parametrize("name, channels", KINDS, ids=IDS)
@pytest.mark.parametrize("axis", AXES)
class TestFits:

    def test_channels_that_are_never_filled(self, axis, name, channels):
        """The time-tagged file: the fit is that of the data cut after the period."""
        irf = response(n_channels(axis), second_pulse=False)
        irf[P:] = 0.0
        counts = light(name, channels, irf)
        counts[:, P:] = 0.0
        whole = Fitted(name, counts, irf)
        short = Fitted(name, counts[:, :P], irf[:P])
        for i, tau in MODELS[name, channels][3].items():
            assert whole.lifetimes[i] == pytest.approx(tau, rel=2e-3)
        np.testing.assert_array_equal(whole.parameters, short.parameters)
        np.testing.assert_array_equal(whole.results, short.results)
        assert whole.score == short.score
        np.testing.assert_array_equal(whole.model[:, :P], short.model)
        assert not whole.model[:, P:].any()
        assert whole.model.sum() == pytest.approx(counts.sum(), rel=1e-3)

    @pytest.mark.parametrize("second_pulse", [False, True])
    def test_channels_that_are_filled(self, axis, name, channels, second_pulse):
        """The card with a fixed window: what comes after the period is fitted, too."""
        irf = response(n_channels(axis), second_pulse)
        counts = light(name, channels, irf)
        assert counts[:, P:].any()
        whole = Fitted(name, counts, irf)
        for i, tau in MODELS[name, channels][3].items():
            assert whole.lifetimes[i] == pytest.approx(tau, rel=2e-3)
        np.testing.assert_allclose(whole.model, counts, atol=5e-3 * counts.max())


@pytest.mark.parametrize("axis", AXES)
def test_a_polarisation_resolved_pair_in_the_n_exponential_fit(axis):
    irf = response(n_channels(axis), second_pulse=False)
    curve = all_pulses(irf, MODELS["fit_nexp", 1][0])
    curve[P:] = 0.0
    counts = np.concatenate([np.round(curve * 1e6), np.round(curve * 4e5)])
    n = len(irf)
    whole = tttrlib.FitNExp(dt=DT, irf=irf, period=PERIOD)(counts, [0.7, 3.0], include_model=True)
    cut = np.concatenate([counts[:P], counts[n:n + P]])
    short = tttrlib.FitNExp(dt=DT, irf=irf[:P], period=PERIOD)(cut, [0.7, 3.0], include_model=True)
    np.testing.assert_allclose(sorted(whole["lifetimes"]), [1.0, 4.0], rtol=2e-3)
    np.testing.assert_array_equal(whole["lifetimes"], short["lifetimes"])
    assert whole["negative_log_likelihood"] == short["negative_log_likelihood"]
    model = np.asarray(whole["model"]).reshape(2, n)
    np.testing.assert_array_equal(model[:, :P].ravel(), short["model"])
    assert not model[:, P:].any()


@pytest.mark.parametrize("name", ["fit23", "fit24", "fit_nexp"])
def test_the_channel_in_which_the_period_ends_is_kept(name, monkeypatch):
    """16 ps channels and 12.5 ns are 781.25 channels: channel 781 holds photons."""
    monkeypatch.setitem(globals(), "DT", 0.016)
    monkeypatch.setitem(globals(), "P", 781)
    irf = response(1024, second_pulse=False)
    counts = light(name, 1, irf)
    counts[:, 781] = np.round(0.25 * counts[:, 781])
    counts[:, 782:] = 0.0
    assert counts[0, 781] > 0
    whole = Fitted(name, counts, irf)
    for i, tau in MODELS[name, 1][3].items():
        assert whole.lifetimes[i] == pytest.approx(tau, rel=5e-3)
    assert whole.model[0, 781] > 0 and not whole.model[0, 782:].any()


def test_a_photon_after_the_period_brings_the_whole_axis_back():
    irf = response(n_channels(16.4), second_pulse=False)
    counts = light("fit23", 1, irf)
    counts[:, P:] = 0.0
    counts[0, P + 20] = 1.0
    assert Fitted("fit23", counts, irf).model[0, P:].all()


def test_a_fit_range_that_ends_after_the_period_ends_with_it():
    irf = response(n_channels(16.4), second_pulse=False)
    counts = light("fit23", 1, irf)
    counts[:, P:] = 0.0
    problems = []
    for n, stop in ((len(irf), len(irf) - 3), (P, P)):
        problem = tttrlib.DecayFitProblem(1, n, DT)
        problem.data = tttrlib.VectorDouble(counts[0, :n].tolist())
        problem.irf = tttrlib.VectorDouble(irf[:n].tolist())
        problem.background = tttrlib.VectorDouble([0.0] * n)
        problem.fit_start, problem.fit_stop = 25, stop
        fit = tttrlib.DecayFit2("fit23", tttrlib.setup_vector("fit23", dt=DT, period=PERIOD), list(problem.irf))
        problems.append(fit.fit([2.5, 0.0, 0.0, 1.0], tttrlib.DecayFitConstraints(
            tttrlib.VectorInt32([0, -1, -1, -1])), problem).parameters[0])
        assert problem.n_bins == n and problem.fit_stop == stop
    assert problems[0] == problems[1]
