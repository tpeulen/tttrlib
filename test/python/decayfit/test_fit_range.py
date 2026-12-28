"""`fit_start` and `fit_stop`: only these channels are compared, in every polarisation.

The data are wrong at the beginning (scattered light) and at the end (a second pulse).
The fit of the clean range has to give the simulated values, and what stands outside the
range must not matter at all. Reference for the curves: the convolution written out as a
sum over all pulses.
"""
import json

import numpy as np
import pytest
import tttrlib

PERIOD, N = 12.5, 250
DT = PERIOD / N
START, STOP = 44, 200                       # after the pulse at channel 30; before the end
TAU, R0, RHO = 4.0, 0.3, 1.5
FAST = 1.0 / (1.0 / TAU + 1.0 / RHO)
TWO = [0.6, 1.0, 0.4, TAU]


def response(n=N, at=1.5, width=0.12):
    irf = np.exp(-0.5 * ((np.arange(n) * DT - at) / width) ** 2)
    irf[irf < 1e-9] = 0.0
    return irf / irf.sum()


def decay(spectrum, irf):
    """`irf` and all pulses before it, trapezoid rule; periodic with PERIOD."""
    lag = np.subtract.outer(np.arange(len(irf)), np.arange(len(irf))) * DT
    out = np.zeros(len(irf))
    for a, tau in np.reshape(spectrum, (-1, 2)):
        one = np.where(lag > 0, np.exp(-np.abs(lag) / tau), np.where(lag == 0, 0.5, 0.0))
        out += a * DT * (one + np.exp(-(lag + PERIOD) / tau) / (1.0 - np.exp(-PERIOD / tau))) @ irf
    return out


CASES = {
    # light per detection channel, start, fixed, true values, places compared
    "fit23": ([[1.0, TAU, 2 * R0, FAST], [1.0, TAU, -R0, FAST]], [2.5, 0.0, R0, RHO], [0, -1, -1, -1], {0: TAU}),
    "fit23, one channel": ([[1.0, TAU]], [2.5, 0.0, 0.0, 1.0], [0, -1, -1, -1], {0: TAU}),
    "photonmle": ([[1.0, TAU, 2 * R0, FAST], [1.0, TAU, -R0, FAST]], [2.5, 0.0, R0, RHO], [0, -1, -1, -1], {0: TAU}),
    "photonmle, one channel": ([[1.0, TAU]], [2.5, 0.0, 0.0, 1.0], [0, -1, -1, -1], {0: TAU}),
    "fit24": ([TWO, TWO], [0.7, 0.0, 3.0, 0.5, 0.0], [0, -1, 0, 0, -1], {0: 1.0, 2: TAU, 3: 0.4}),
    "fit24, one channel": ([TWO], [0.7, 0.0, 3.0, 0.5, 0.0], [0, -1, 0, 0, -1], {0: 1.0, 2: TAU, 3: 0.4}),
    "fit25": ([[1.0, TAU, 2 * R0, FAST], [1.0, TAU, -R0, FAST]], [3.9, TAU, 4.1, 2.0, 0.0, R0],
              [0, 0, 0, 0, -1, -1], {0: TAU}),
    "fit_nexp": ([[1.0, TAU]] * 2, [2.5, 1.0], [0, -1], {0: TAU}),
    "fit_nexp, one channel": ([[1.0, TAU]], [2.5, 1.0], [0, -1], {0: TAU}),
}
CLOSE = 3e-3


def light(case, photons=1e8, background=0.0):
    curves = np.array([decay(spectrum, response()) for spectrum in CASES[case][0]])
    curves = (1.0 - background) * curves / curves.sum() + background / curves.size
    return np.round(curves * photons)


def spoiled(counts, start=START, stop=STOP):
    """Scattered light before `start`, a second pulse from `stop` on."""
    bad = counts.copy()
    bad[:, :start] += np.round(3 * counts.max() * response()[:start] / response().max())
    bad[:, stop:] += np.round(0.5 * counts[:, 30:30 + N - stop])
    return bad


class Fitted:
    def __init__(self, case, counts, in_setup=None, in_problem=None, irf=None, background=None,
                 start=None, fixed=None, extra=(), background_count=0.0, **setup):
        name = case.split(",")[0]
        _, usual_start, usual_fixed, _ = CASES[case]
        channels, n = counts.shape
        irf = response(n) if irf is None else irf
        problem = tttrlib.DecayFitProblem(channels, n, DT)
        problem.data = tttrlib.VectorDouble(counts.ravel().tolist())
        problem.irf = tttrlib.VectorDouble(np.broadcast_to(irf, counts.shape).ravel().tolist())
        if background is None:                # fit_nexp would fit its share, the others hold it at 0
            background = [] if name == "fit_nexp" else np.full(counts.shape, 1.0 / counts.size)
        problem.background = tttrlib.VectorDouble(np.asarray(background).ravel().tolist())
        problem.background_count = background_count
        if in_problem is not None:
            problem.fit_start, problem.fit_stop = in_problem
        if in_setup is not None:
            setup.update(fit_start=in_setup[0], fit_stop=in_setup[1])
        if name == "fit_nexp":
            setup["n_exponentials"] = 1
        else:
            setup.setdefault("soft_bifl_scatter_flag", False)
        vector = list(tttrlib.setup_vector(name, dt=DT, period=PERIOD, **setup)) + list(extra)
        self.fit = tttrlib.DecayFit2(name, vector, list(problem.irf))
        self.constraints = tttrlib.DecayFitConstraints(
            tttrlib.VectorInt32(usual_fixed if fixed is None else fixed))
        outcome = self.fit.fit(usual_start if start is None else start, self.constraints, problem)
        self.x, self.results = np.array(outcome.parameters), np.array(outcome.results)
        self.objective = outcome.objective
        self.model = np.asarray(problem.model).reshape(channels, n).copy()
        self.score = self.fit.evaluate(list(outcome.parameters), problem)
        self.model_of_score = np.asarray(problem.model).reshape(channels, n).copy()

    def is_that_of(self, other):
        for mine, others in ((self.x, other.x), (self.results, other.results), (self.objective, other.objective),
                             (self.model, other.model), (self.score, other.score)):
            np.testing.assert_array_equal(mine, others)


def deviance(counts, model, start=START, stop=STOP):
    c, m = counts[:, start:stop], model[:, start:stop]
    return float(np.sum(np.where(c > 0, c * np.log(np.maximum(c, 1) / m), 0.0)))


@pytest.mark.parametrize("case", CASES)
class TestRange:

    def test_the_clean_range_gives_the_truth(self, case):
        bad = spoiled(light(case))
        whole, inside = Fitted(case, bad), Fitted(case, bad, in_setup=(START, STOP))
        for place, value in CASES[case][3].items():
            assert inside.x[place] == pytest.approx(value, rel=CLOSE)
        off = [abs(whole.x[place] / value - 1.0) for place, value in CASES[case][3].items()]
        assert max(off) > 10 * CLOSE or case == "fit25"
        assert inside.objective < 1e-3 * whole.objective

    def test_what_is_outside_does_not_matter(self, case):
        good = light(case)
        zeros = good.copy()
        zeros[:, :START] = zeros[:, STOP:] = 0.0
        reference = Fitted(case, good, in_setup=(START, STOP))
        for counts in (spoiled(good), zeros):
            Fitted(case, counts, in_setup=(START, STOP)).is_that_of(reference)

    def test_setup_and_problem_say_the_same(self, case):
        bad = spoiled(light(case))
        reference = Fitted(case, bad, in_setup=(START, STOP))
        Fitted(case, bad, in_problem=(START, STOP)).is_that_of(reference)
        Fitted(case, bad, in_setup=(START, -1), in_problem=(0, STOP)).is_that_of(reference)
        Fitted(case, bad, in_setup=(3, STOP), in_problem=(START, N + 5)).is_that_of(reference)

    def test_the_whole_axis_is_the_default(self, case):
        noisy = np.random.default_rng(5).poisson(light(case, 2e4)).astype(float)
        reference = Fitted(case, noisy)
        Fitted(case, noisy, in_setup=(0, N)).is_that_of(reference)
        Fitted(case, noisy, in_problem=(-1, N + 7)).is_that_of(reference)

    def test_the_model_is_that_of_the_range(self, case):
        noisy = np.random.default_rng(6).poisson(light(case, 2e5)).astype(float)
        inside = Fitted(case, noisy, in_setup=(START, STOP))
        for model in (inside.model, inside.model_of_score):
            assert not model[:, :START].any() and not model[:, STOP:].any()
            assert model.sum() == pytest.approx(noisy[:, START:STOP].sum(), rel=1e-9)

    def test_no_channel_left(self, case):
        for start, stop in ((80, 80), (90, 80), (N, -1)):
            with pytest.raises((ValueError, RuntimeError), match="fit_start"):
                Fitted(case, light(case, 1e4), in_setup=(start, stop))


@pytest.mark.parametrize("case", ["fit23", "photonmle", "fit24"])
def test_the_goodness_counts_the_fitted_channels(case):
    """2I* of data that follow the model is about 1 per channel and polarisation."""
    noisy = np.random.default_rng(7).poisson(light(case, 1e6)).astype(float)
    inside = Fitted(case, noisy, in_setup=(START, STOP))
    assert inside.objective == pytest.approx(deviance(noisy, inside.model) / (STOP - START), rel=1e-6)
    assert inside.objective == pytest.approx(1.0, abs=0.25)


@pytest.mark.parametrize("objective", ["poisson_mle", "p2s_mle", "neyman_lsq", "gehrels_lsq"])
def test_every_statistic_of_fit23_uses_the_range(objective):
    bad = spoiled(light("fit23", 1e6))
    inside = Fitted("fit23", bad, in_setup=(START, STOP), objective=objective)
    assert inside.x[0] == pytest.approx(TAU, rel=5e-3)
    if objective == "neyman_lsq":
        c, m = bad[:, START:STOP], inside.model[:, START:STOP]
        assert inside.objective == pytest.approx(((m - c) ** 2 / np.maximum(c, 1)).sum() / (2 * (STOP - START)))


@pytest.mark.parametrize("case", ["fit23", "photonmle", "fit23, one channel", "photonmle, one channel"])
def test_the_background_share_is_that_of_the_range(case):
    share = 0.2
    counts = light(case, background=share)
    flat = share * 1e8 / counts.size                     # background photons per channel
    truth = flat * counts.shape[0] * (STOP - START) / counts[:, START:STOP].sum()
    _, start, _, _ = CASES[case]
    x = Fitted(case, spoiled(counts), in_setup=(START, STOP), start=[2.5, 0.1] + start[2:], fixed=[0, 0, -1, -1]).x
    assert x[0] == pytest.approx(TAU, rel=5e-3)
    assert x[1] == pytest.approx(truth, abs=2e-3)
    assert abs(truth - share) > 0.02


def test_the_expected_background_photons_are_those_of_the_range():
    """Soft BIFL with a background rate: `background_count` is given for the whole decay."""
    share, photons = 0.2, 4e4
    counts = light("fit23", photons, background=share)
    inside = Fitted("fit23", counts, in_setup=(START, STOP), start=[2.5, 0.1, R0, RHO], fixed=[0, 0, -1, -1],
                    soft_bifl_scatter_flag=True, background_count=share * photons)
    expected = share * photons * (STOP - START) / N
    assert inside.x[1] * counts[:, START:STOP].sum() == pytest.approx(expected, rel=0.03)


@pytest.mark.parametrize("at, stop", [(5.0, 60), (5.0, 90), (8.0, 190), (11.0, 190), (11.0, 215)])
@pytest.mark.parametrize("case", ["fit23", "fit23, one channel", "photonmle", "photonmle, one channel"])
def test_the_response_after_the_range_still_counts(case, at, stop):
    """A pulse late in the range or after it: the light in the range is the end of the
    decay after the pulse before. PhotonMLE took its start from the mean arrival time as if
    that fell with the lifetime, started at 0.001 ns and stayed there."""
    irf = response(at=at)
    curves = np.array([decay(spectrum, irf) for spectrum in CASES[case][0]])
    counts = np.round(curves * 1e8 / curves.sum())
    inside = Fitted(case, counts, in_setup=(0, stop), irf=irf)
    assert inside.x[0] == pytest.approx(TAU, rel=CLOSE)
    np.testing.assert_allclose(inside.model[:, :stop], counts[:, :stop], rtol=2e-3)


@pytest.mark.parametrize("tau", [0.5, 1.0, 2.0, 4.0])
@pytest.mark.parametrize("case", ["photonmle", "photonmle, one channel"])
def test_a_late_pulse_gives_the_lifetime_from_few_photons(case, tau):
    """10000 photons on the axis, pulse and range anywhere: PhotonMLE finds the optimum of fit23."""
    rng = np.random.default_rng(11)
    channels, compared = len(CASES[case][0]), 0
    for at in (0.5, 1.5, 3.0, 5.0, 8.0, 11.0, 12.2):
        irf = response(at=at)
        curve = np.tile(decay([1.0, tau], irf), (channels, 1))
        counts = rng.poisson(1e4 * curve / curve.sum()).astype(float)
        for start, stop in ((0, 60), (0, 90), (0, 190), (0, 250), (20, 120), (60, 200), (120, 250)):
            if counts[:, start:stop].sum() < 200:
                continue
            mine, other = (Fitted(name + case[9:], counts, in_setup=(start, stop), irf=irf, start=[2.5, 0.0, 0.0, 1.0])
                           for name in ("photonmle", "fit23"))
            assert mine.results[1] == 1.0, (at, start, stop)
            assert mine.score <= other.score + 1e-6, (at, start, stop, mine.x[0], other.x[0])
            compared += 1
    assert compared > 20


@pytest.mark.parametrize("case", ["photonmle", "photonmle, one channel"])
def test_light_that_no_lifetime_explains_gives_no_lifetime(case):
    """All photons in the first channel of a range that ends before the pulse: the shorter the
    lifetime the better, down to one that sends nothing into the range. That is no result."""
    counts = np.zeros((len(CASES[case][0]), N))
    counts[:, 0] = 500.0
    fit = Fitted(case, counts, in_setup=(0, 190), irf=response(at=11.0))
    assert np.isnan(fit.x[0]) and np.isnan(fit.objective) and fit.results[1] == 0.0


@pytest.mark.parametrize("case", ["fit23", "fit23, one channel", "fit24", "fit25", "fit_nexp"])
@pytest.mark.parametrize("stop", [STOP, 300])
def test_with_no_photon_after_the_first_period(case, stop):
    """Time-tagged data on an axis of 1.6 periods, and a range: the two rules together."""
    n = 400
    bad = spoiled(light(case))
    tagged = np.zeros((bad.shape[0], n))
    tagged[:, :N] = bad
    if stop > N:                                          # the end of the first period is good, then
        tagged[:, STOP:N] = light(case)[:, STOP:]
    long_axis = Fitted(case, tagged, in_setup=(START, stop))
    cut = Fitted(case, tagged[:, :N], in_setup=(START, min(stop, N)))
    np.testing.assert_allclose(long_axis.x, cut.x, rtol=1e-12)
    np.testing.assert_allclose(long_axis.model[:, :N], cut.model, rtol=1e-12)
    assert not long_axis.model[:, N:].any()
    for place, value in CASES[case][3].items():
        assert long_axis.x[place] == pytest.approx(value, rel=CLOSE)


def test_two_patterns():
    """fit26: the share of the first pattern among the photons of the range."""
    irf = response()
    slow, fast = np.tile(decay([1.0, 5.0], irf), 2), np.tile(decay([1.0, 1.0], irf), 2)
    slow, fast = slow / slow.sum(), fast / fast.sum()
    counts = np.round(1e7 * (0.3 * slow + 0.7 * fast)).reshape(2, N)
    bad = spoiled(counts)
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.data = tttrlib.VectorDouble(bad.ravel().tolist())
    problem.irf, problem.background = tttrlib.VectorDouble(slow.tolist()), tttrlib.VectorDouble(fast.tolist())
    fit = tttrlib.DecayFit2("fit26", tttrlib.setup_vector("fit26", dt=DT, period=PERIOD, fit_start=START,
                                                          fit_stop=STOP), list(problem.irf))
    x = fit.fit([0.5], tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0])), problem).parameters[0]
    of_slow = 0.3 * slow.reshape(2, N)[:, START:STOP].sum()
    of_fast = 0.7 * fast.reshape(2, N)[:, START:STOP].sum()
    assert x == pytest.approx(of_slow / (of_slow + of_fast), abs=1e-3)
    np.testing.assert_array_equal(problem.irf, slow)
    model = np.asarray(problem.model).reshape(2, N)
    np.testing.assert_allclose(model[:, START:STOP], counts[:, START:STOP], rtol=2e-3, atol=2)
    assert not model[:, :START].any() and not model[:, STOP:].any()


@pytest.mark.parametrize("case", ["fit23", "photonmle"])
def test_a_batch_of_rows_uses_it(case):
    bad = spoiled(light(case, 1e5))
    one = Fitted(case, bad, in_setup=(START, STOP))
    size = bad.size
    problem = tttrlib.DecayFitProblem(2, N, DT)
    problem.irf = tttrlib.VectorDouble(np.tile(response(), 2).tolist())
    problem.background = tttrlib.VectorDouble([1.0 / size] * size)
    out = one.fit.fit_many(problem, np.tile(bad.ravel(), 3).tolist(), 3, size, CASES[case][1], one.constraints)
    np.testing.assert_array_equal(np.asarray(out.parameters).reshape(3, -1), np.tile(one.x, (3, 1)))
    np.testing.assert_array_equal(np.asarray(out.objective), [one.objective] * 3)


def test_the_first_channel_after_the_setup_of_photonmle():
    """Callers that appended the first channel to the setup, before `fit_start` was read."""
    bad = spoiled(light("photonmle"))
    bad[:, STOP:] = light("photonmle")[:, STOP:]
    reference = Fitted("photonmle", bad, in_setup=(START, -1))
    Fitted("photonmle", bad, extra=[float(START), 1.0]).is_that_of(reference)


def test_the_setup_of_the_photon_fit():
    """`PhotonMLE` with a setup vector: the range in it, or by name."""
    counts = spoiled(light("photonmle", 1e4)).astype(int).ravel()
    bins = np.repeat(np.arange(counts.size), counts)
    columns = []
    for in_setup, by_name in (((START, STOP), {}), ((0, -1), dict(fit_start=START, fit_stop=STOP))):
        setup = tttrlib.setup_vector("photonmle", dt=DT, period=PERIOD, soft_bifl_scatter_flag=False,
                                     fit_start=in_setup[0], fit_stop=in_setup[1])
        fit = tttrlib.PhotonMLE(json.dumps(dict(
            convolution_mode="fit23", conditional_window=True, setup=list(setup), n=N, n_threads=1,
            irf=np.tile(response(), 2).tolist(), background=[0.5 / N] * (2 * N), x0=[2.5, 0.0, R0, RHO],
            link=[0, -1, -1, -1], rho_mode="fixed", **by_name)))
        columns.append(fit.fit_photons((bins % N).astype(np.int32), (bins // N).astype(np.int8),
                                       np.array([0, len(bins)], np.int64)).columns())
    assert columns[0]["tau"][0] == columns[1]["tau"][0] == pytest.approx(TAU, rel=0.05)
    assert columns[0]["n_photons"][0] == counts.reshape(2, N)[:, START:STOP].sum()


def test_the_n_exponential_fit_ends_at_fit_stop():
    """With its convolution (no tail_start), called directly."""
    counts = light("fit24, one channel")[0]
    bad = counts.copy()
    bad[STOP:] += counts[30:30 + N - STOP]
    options = tttrlib.DecayFitNExpOptions()
    options.dt, options.period, options.fit_stop = DT, PERIOD, STOP
    out = tttrlib.DecayFitNExp.fit(bad.tolist(), response().tolist(), [], [0.7, 3.0], [0.5, 0.5], [0, 0], options)
    np.testing.assert_allclose(sorted(out.lifetimes), [1.0, TAU], rtol=5e-4)
    model = np.asarray(out.model)
    assert not model[STOP:].any()
    np.testing.assert_allclose(model[:STOP], counts[:STOP], rtol=1e-3, atol=2)
    options.tail_start = STOP
    with pytest.raises((ValueError, RuntimeError), match="fit_stop"):
        tttrlib.DecayFitNExp.fit(bad.tolist(), response().tolist(), [], [2.0], [1.0], [0], options)
