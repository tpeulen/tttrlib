"""TAC code widths from reference-dye decays (ReferenceDecayLinearization).

Synthetic decays seen through known code widths: a periodic mono-exponential with a Gaussian
instrument response and flat background, integrated over each code's true time interval, then
Poisson-sampled. The estimate must recover the widths within their Poisson errors, put missing
codes at exactly zero, and keep the lifetime unbiased once the slow non-linearity is modelled.
"""
import numpy as np
import pytest

import tttrlib

DT, PERIOD = 4.069e-3, 13.596  # ns: nominal code width, laser period
N = int(PERIOD / DT)


def _simulate(w_true, tau=4.0, t_pulse=3.0, irf_sigma=0.08, n_photons=3e8, bg=0.01, seed=0,
              flat=False):
    """Poisson counts per code for widths ``w_true`` (scaled so the codes span one period)."""
    rng = np.random.default_rng(seed)
    edges = np.concatenate([[0.0], np.cumsum(w_true) * DT])
    if flat:
        return rng.poisson(np.diff(np.clip(edges, 0, PERIOD)) / PERIOD * n_photons).astype(float)
    t = np.linspace(0, PERIOD, 200000, endpoint=False)
    h = t[1] - t[0]
    decay = np.exp(-((t - t_pulse) % PERIOD) / tau)
    k = np.arange(-int(6 * irf_sigma / h), int(6 * irf_sigma / h) + 1) * h
    g = np.exp(-0.5 * (k / irf_sigma) ** 2)
    kern = np.roll(np.pad(g / g.sum(), (0, t.size - g.size)), -(g.size // 2))
    dens = np.real(np.fft.ifft(np.fft.fft(decay) * np.fft.fft(kern)))
    dens = (1 - bg) * dens / (dens.sum() * h) + bg / PERIOD
    cdf = np.concatenate([[0.0], np.cumsum(dens) * h])
    mu = np.diff(np.interp(np.clip(edges, 0, PERIOD), np.concatenate([t, [PERIOD]]), cdf))
    return rng.poisson(mu * n_photons).astype(float)


def _norm(w):
    return w / w.mean() * PERIOD / (N * DT)


def _windows(y):
    peak = int(np.argmax(y))
    return (peak + 150, N - 5), (5, peak - 150)


def _estimate(hists, p=1, **kw):
    r = tttrlib.ReferenceDecayLinearization(N, DT, PERIOD)
    for h in hists:
        if h.get("flat"):
            r.add_flat(h["ch"], h["y"], 0, N)
        else:
            (t0, t1), (p0, p1) = _windows(h["y"])
            r.add_decay(h["ch"], h["y"], t0, t1, p0, p1)
    r.set_inl_order(p)
    for name, value in kw.items():
        getattr(r, name)(*value)
    r.compute()
    return r


def _chi2(r, ch, w_true):
    w = np.asarray(r.get_widths(ch))
    s = np.asarray(r.get_width_errors(ch))
    ok = np.asarray(r.get_covered(ch), bool) & (s > 0)
    wt = w_true / w_true.mean()
    return float(np.mean(((w - wt)[ok] / s[ok]) ** 2))


CODES = np.arange(N)
DNL = {
    "ripple": 1 + 0.08 * np.sin(2 * np.pi * CODES / 37.0),
    "every_16th_missing": np.where(CODES % 16 == 7, 0.0, 1.0),
    "random_5_percent": 1 + 0.05 * np.random.default_rng(3).uniform(-1, 1, N),
}


@pytest.mark.parametrize("name", sorted(DNL))
def test_differential_nonlinearity_is_recovered_within_poisson_error(name):
    w_true = _norm(DNL[name])
    r = _estimate([{"ch": 0, "y": _simulate(w_true, seed=11)}], p=0)
    assert _chi2(r, 0, w_true) < 2.0
    # a given code pattern projects onto the lifetime: over four random +-5 % patterns the
    # lifetime scattered by -0.026..+0.007 ns (half that at +-2 %), whatever the photon draw
    assert abs(r.get_lifetime() - 4.0) < 0.03
    w = np.asarray(r.get_widths(0))
    missing = w_true == 0
    assert np.all(w[missing] == 0.0), "a missing ADC code has width zero"
    assert np.all(w[~missing][5:-5] > 0.5)


def test_an_exponential_integral_nonlinearity_needs_the_period_link():
    """Absorbed into the lifetime without the INL term; recovered with it (tail + pre-pulse)."""
    t = CODES * DT
    w_true = _norm(np.exp(-0.04 * t) * (1 + 0.05 * np.random.default_rng(7).uniform(-1, 1, N)))
    y = _simulate(w_true, seed=11)
    plain = _estimate([{"ch": 0, "y": y}], p=0)
    inl = _estimate([{"ch": 0, "y": y}], p=1)
    assert plain.get_lifetime() < 3.1  # 25 % short: the slope went into tau
    assert abs(inl.get_lifetime() - 4.0) < 0.04
    assert _chi2(inl, 0, w_true) < 2.0
    # kappa_1 of exp(-0.04 t) over the range: -0.04 * (N DT / 2)
    assert inl.get_inl_coefficients(0)[0] == pytest.approx(-0.04 * N * DT / 2, rel=0.03)


def test_flat_light_and_a_shared_lifetime_join_the_same_likelihood():
    t = CODES * DT
    w_inl = _norm(np.exp(-0.04 * t))
    w_ok = _norm(DNL["random_5_percent"])
    flat = _estimate([{"ch": 0, "y": _simulate(w_inl, seed=1)},
                      {"ch": 0, "y": _simulate(w_inl, n_photons=5e7, seed=4, flat=True), "flat": True}], p=1)
    assert abs(flat.get_lifetime() - 4.0) < 0.02
    assert flat.get_amplitudes()[1] == 0.0
    two = _estimate([{"ch": 0, "y": _simulate(w_inl, seed=1)}, {"ch": 8, "y": _simulate(w_ok, seed=2)}], p=1)
    assert list(two.get_channels()) == [0, 8]
    assert abs(two.get_lifetime() - 4.0) < 0.04
    assert _chi2(two, 8, w_ok) < 2.5


def test_ntac_fract_is_the_flat_light_lut_format():
    w_true = _norm(DNL["ripple"])
    r = _estimate([{"ch": 0, "y": _simulate(w_true, seed=5)}], p=0)
    f = np.asarray(r.get_ntac_fract(0, 256))
    assert f.shape == (N,) and np.all(np.diff(f) >= 0)
    assert f[-1] == pytest.approx(256.0)


def test_a_widening_tac_end_is_fitted_in_a_free_edge_zone():
    """The last ~300 codes widen (+60 %): fitted with the rest it pulls tau; free, it is recovered."""
    up = 1 + 0.6 * np.exp(-(N - 1 - CODES) / 100.0)
    w_true = _norm(DNL["ripple"] * np.exp(-0.04 * CODES * DT) * up)
    y = _simulate(w_true, seed=13)
    tied = _estimate([{"ch": 0, "y": y}], p=1)
    free = _estimate([{"ch": 0, "y": y}], p=1, set_free_edges=(0, 344))
    assert tied.get_lifetime() < 3.6  # the upturn went into the lifetime and the trend
    assert abs(free.get_lifetime() - 4.0) < 0.03
    assert _chi2(free, 0, w_true) < 2.0
    # the end zone itself: every width from its own counts, within Poisson error
    w = np.asarray(free.get_widths(0))
    truth = w_true / w_true[5:N - 5].mean() * np.mean(w[5:N - 5])
    end = slice(N - 344, N - 5)
    assert np.all(np.abs(w[end] / truth[end] - 1) < 0.05)
    with pytest.raises(ValueError):
        _estimate([{"ch": 0, "y": y}], set_free_edges=(N, 0))  # no core left


def test_between_the_windows_code_to_code_widths_are_estimated_slow_structure_is_left():
    """Under the response peak: random code widths corrected; a slow wave stays in the response.

    A wave slower than the gap window cannot be told from an instrumental ripple in one
    measurement (okf/design/tac-ripple-vs-code-widths.md), so it must not go into the LUT.
    """
    rnd = _norm(DNL["random_5_percent"])
    y = _simulate(rnd, seed=17)
    r = _estimate([{"ch": 0, "y": y}], p=0)
    (t0, _), (_, p1) = _windows(y)
    gap = slice(int(np.argmax(y)) + 10, t0)  # after the peak, before the tail window
    w = np.asarray(r.get_widths(0))
    truth = rnd / rnd.mean()
    assert not np.any(np.asarray(r.get_covered(0), bool)[gap])  # a local fit, not the decay model
    assert np.std(w[gap] / truth[gap] - 1) < 0.015  # was 0.029 (the full +-5 %) with d = 1
    off = _estimate([{"ch": 0, "y": y}], p=0, set_gap_window=(0,))
    assert np.std(np.asarray(off.get_widths(0))[gap] / truth[gap] - 1) > 0.025
    wave = _norm(1 + 0.08 * np.sin(2 * np.pi * CODES / 150.0))
    rw = _estimate([{"ch": 0, "y": _simulate(wave, seed=18)}], p=0)
    ratio = np.asarray(rw.get_widths(0))[gap] / (wave / wave.mean())[gap]
    assert np.std(ratio - 1) > 0.03  # the 150-code wave is not taken into the widths


def test_a_fixed_lifetime_is_used_as_given():
    w_true = _norm(DNL["ripple"])
    r = _estimate([{"ch": 0, "y": _simulate(w_true, seed=5)}], p=0, set_fixed_lifetime=(3.5,))
    assert r.get_lifetime() == 3.5 and r.get_lifetime_error() == 0.0


def test_inconsistent_input_is_refused():
    r = tttrlib.ReferenceDecayLinearization(N, DT, PERIOD)
    with pytest.raises(ValueError):
        r.add_decay(0, np.ones(N - 1), 10, 20)
    with pytest.raises(ValueError):
        r.add_decay(0, np.ones(N), 100, 200, 150, 250)  # pre-pulse overlaps the tail
    with pytest.raises(ValueError):
        r.set_inl_order(4)
    with pytest.raises(ValueError):
        r.compute()  # no decay
    with pytest.raises(ValueError):
        tttrlib.ReferenceDecayLinearization(N, -1.0, PERIOD)


def test_the_time_lut_spans_one_period_and_starts_at_the_range():
    """ntac bins = one laser period; the range's first code starts bin 0; a too-long range throws."""
    n, dt, period, lo, hi = 4096, 2.8e-3, 13.6, 500, 3600
    rng = np.random.default_rng(3)
    t = (np.arange(n) - lo + 0.5) * dt
    lam = np.where((np.arange(n) >= lo) & (np.arange(n) < hi), 2e3 * np.exp(-np.clip(t - 1.0, 0, None) / 4.0) + 20, 0)
    y = rng.poisson(lam).astype(float)
    r = tttrlib.ReferenceDecayLinearization(n, dt, period)
    r.set_range(lo, hi)
    r.add_decay(0, y, lo + 600, hi - 50, -1, -1)
    r.set_inl_order(0)
    r.set_fixed_lifetime(4.0)
    r.compute()
    lut = np.asarray(r.get_time_lut(0, n))
    assert np.all(lut[:lo] == 0)
    bins_per_ns = n / period
    assert lut[hi - 1] == pytest.approx((hi - lo) * dt * bins_per_ns, rel=1e-6)
    assert lut[-1] == lut[hi - 1]
    long = tttrlib.ReferenceDecayLinearization(n, 4.5e-3, period)  # 3100 codes * 4.5 ps > 13.6 ns
    long.set_range(lo, hi)
    long.add_decay(0, y, lo + 600, hi - 50, -1, -1)
    long.set_inl_order(0)
    long.set_fixed_lifetime(4.0)
    long.compute()
    with pytest.raises(Exception):
        long.get_time_lut(0, n)


def test_two_stage_lut_and_linearization_rebuild_the_full_widths():
    """Stage 1 (smooth LUT) + stage 2 (table on its bins) carry the same time axis as the full widths."""
    n, dt, period, lo, hi = 4096, 3.0e-3, 13.6, 400, 3800
    rng = np.random.default_rng(5)
    codes = np.arange(n)
    w_true = np.ones(n)
    w_true[lo:hi] = (1 + 0.05 * rng.standard_normal(hi - lo)) * (1 + 0.04 * np.sin(2 * np.pi * codes[lo:hi] / 300.0))
    w_true[lo:hi] /= w_true[lo:hi].mean()
    t = dt * (np.cumsum(w_true) - 0.5 * w_true - np.cumsum(w_true)[lo - 1])
    lam = np.where((codes >= lo) & (codes < hi), 4e4 * w_true * (np.exp(-np.clip(t - 1.0, 0, None) / 4.0) * (t > 1.0) + 0.02), 0)
    y = rng.poisson(lam).astype(float)
    r = tttrlib.ReferenceDecayLinearization(n, dt, period)
    r.set_range(lo, hi)
    r.add_decay(0, y, lo + 900, hi - 20, -1, -1)
    r.set_inl_order(0)
    r.set_fixed_lifetime(4.0)
    r.set_window(2048)
    r.compute()
    full = np.asarray(r.get_time_lut(0, n))
    smooth = np.asarray(r.get_time_lut(0, n, 128))
    lin = np.asarray(r.get_linearization(0, n, 128, 0))
    assert smooth[hi - 1] == pytest.approx(full[hi - 1], rel=1e-9)  # same span: stage 1 keeps the stretch
    assert smooth[lo] < 2 and np.all(lin[int(smooth[hi - 1]) + 2:] == 1.0)  # range from bin 0, ones after it
    # the table, summed along the stage-1 axis, gives back the full-width position of every code
    cum = np.concatenate([[0.0], np.cumsum(lin)])
    probe = np.arange(lo + 200, hi - 200, 97)
    rebuilt = np.interp(smooth[probe], np.arange(n + 1), cum)
    assert np.max(np.abs(rebuilt - full[probe])) < 3.0
    # and its waves follow the true ones (smoothed table vs smoothed truth on the corrected axis)
    lin_s = np.asarray(r.get_linearization(0, n, 128, 24))
    assert abs(lin_s[int(smooth[lo]) + 50:int(smooth[hi - 1]) - 50].mean() - 1) < 0.01
