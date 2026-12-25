#!/usr/bin/env python3
r"""2CDE known answers: simulated PIE and µs-ALEX bursts whose dynamics are known.

FRET-2CDE and ALEX-2CDE (Tomov et al., Biophys. J. 2012) ask different questions,
and each is only answered by the right photon streams:

* **FRET-2CDE** -- donor vs acceptor *detector*, both under donor excitation
  (PIE: prompt window; µs-ALEX: donor-laser phase). ~10 for a static burst,
  high when E changes within the burst.
* **ALEX-2CDE** -- *all* detectors under donor excitation vs the acceptor
  detector under acceptor excitation (PIE: prompt vs delayed window; µs-ALEX:
  donor- vs acceptor-laser phase). ~0 for a constant Dex/Aex brightness ratio,
  flat under FRET dynamics (the Dex sum D+A does not change with E at gamma=1),
  high when the acceptor blinks.

Bursts: 600 photons in 2 ms, separated by 20 ms (>> tau = 100 µs); donor
detector ch 0, acceptor detector ch 1. PIE at 10 MHz: one macro tick = one
100 ns sync, 32 ps x 3125 micro-time channels, prompt 0-1562 and delayed
1563-3124 (inclusive). µs-ALEX: 12.5 ns ticks, 50 µs alternation period
(4000 ticks), donor laser in the first half, acceptor laser in the second;
flat micro time.

Cases: static (E = 0.5); FRET switching mid-burst (E 0.15 -> 0.85, acceptor
healthy, so acceptor-excitation brightness constant); acceptor blinking
(acceptor dark in the second half: no acceptor emission under either laser,
donor dequenched).

The "ungated" numbers are what a tool got by handing ALEX-2CDE the green vs
red detector without excitation windows (FRET-2CDE's question, asked with the
ALEX formula): the engine refuses that now, so they are computed here with a
NumPy transcription of the same formula. Run this file as a script to print
the medians table.
"""
import numpy as np
import pytest

import tttrlib

TAU_S = 100e-6
N_BURSTS = 200
BURST_S = 2e-3
GAP_S = 20e-3
R_DEX = 200e3   # donor-excitation photons / s (both detectors, gamma = 1)
R_AEX = 100e3   # acceptor-excitation photons / s on the acceptor detector

# PIE
PIE_TICK = 100e-9
PIE_MICRO_RES = 32e-12
PIE_N_MICRO = 3125
PROMPT = (0, 1562)
DELAYED = (1563, 3124)
# µs-ALEX
ALEX_TICK = 12.5e-9
ALEX_PERIOD = 4000          # ticks (50 µs)
DONOR_PHASE = (0.0, 2000.0)
ACCEPTOR_PHASE = (2000.0, 4000.0)

CASES = ("static", "switching", "blinking")


def _segment_rates(case, half):
    """(donor-det Dex, acceptor-det Dex, acceptor-det Aex) rates in a half burst."""
    if case == "static":
        e, bright = 0.5, True
    elif case == "switching":
        e, bright = (0.15, 0.85)[half], True
    else:  # blinking: acceptor dark in the second half, donor dequenched
        e, bright = (0.5, 0.0)[half], half == 0
    return R_DEX * (1 - e), R_DEX * e, (R_AEX if bright else 0.0)


def _photons(rng, case, scheme):
    """Time (s), detector, excitation (0 Dex / 1 Aex) of every photon of one burst."""
    t, det, exc = [], [], []
    for half in (0, 1):
        t0 = half * BURST_S / 2
        rates = _segment_rates(case, half)
        for (d, x), r in zip(((0, 0), (1, 0), (1, 1)), rates):
            if r <= 0:
                continue
            # µs-ALEX: each laser is on half the time, at twice the mean rate
            rate = 2 * r if scheme == "alex" else r
            n = rng.poisson(rate * BURST_S / 2)
            tt = t0 + rng.uniform(0, BURST_S / 2, n)
            if scheme == "alex":
                ph = np.mod(tt / ALEX_TICK, ALEX_PERIOD)
                lo, hi = DONOR_PHASE if x == 0 else ACCEPTOR_PHASE
                tt = tt[(ph >= lo) & (ph < hi)]
            t.append(tt)
            det.append(np.full(tt.size, d))
            exc.append(np.full(tt.size, x))
    t, det, exc = map(np.concatenate, (t, det, exc))
    o = np.argsort(t, kind="stable")
    return t[o], det[o], exc[o]


def simulate(case, scheme="pie", seed=0, n_bursts=N_BURSTS):
    """A TTTR of *n_bursts* bursts of *case*; returns (tttr, macro, micro, det, bounds)."""
    rng = np.random.default_rng(seed)
    tick = PIE_TICK if scheme == "pie" else ALEX_TICK
    macro, micro, det, bounds = [], [], [], []
    n = 0
    for b in range(n_bursts):
        t, d, x = _photons(rng, case, scheme)
        t = t + b * (BURST_S + GAP_S) + GAP_S
        m = np.floor(t / tick).astype(np.int64)
        if scheme == "pie":
            # rise 3 ns into the window, 4 ns decay, kept inside its half of the period
            dec = rng.exponential(4e-9 / PIE_MICRO_RES, t.size) + 3e-9 / PIE_MICRO_RES
            half = PROMPT[1] + 1
            mt = (np.minimum(dec, half - 1) + x * half).astype(np.int64)
        else:
            mt = np.zeros(t.size, np.int64)
        macro.append(m)
        micro.append(mt)
        det.append(d)
        bounds.append((n, n + t.size - 1))
        n += t.size
    macro, micro, det = map(np.concatenate, (macro, micro, det))
    d = tttrlib.TTTR(macro.astype(np.uint64), micro.astype(np.uint16), det.astype(np.int8),
                     np.zeros(macro.size, np.int8))
    d.header.set_macro_time_resolution(tick)
    return d, macro, micro, det, np.asarray(bounds, np.int64)


def _streams(scheme, micro, macro, det):
    """Boolean masks of the defined streams: dex_all, dex_d, dex_a, aex_a."""
    if scheme == "pie":
        dex = (micro >= PROMPT[0]) & (micro <= PROMPT[1])
        aex = (micro >= DELAYED[0]) & (micro <= DELAYED[1])
    else:
        ph = np.mod(macro, ALEX_PERIOD)
        dex = (ph >= DONOR_PHASE[0]) & (ph < DONOR_PHASE[1])
        aex = (ph >= ACCEPTOR_PHASE[0]) & (ph < ACCEPTOR_PHASE[1])
    return dex, dex & (det == 0), dex & (det == 1), aex & (det == 1)


def alex_2cde_numpy(macro, mask_x, mask_y, bounds, tau_ticks):
    """Tomov eq. 10-12 with raw Laplace KDEs, burst-local (gaps >> 5 tau)."""
    out = []
    for s, e in bounds:
        t = macro[s:e + 1].astype(float)
        mx, my = mask_x[s:e + 1], mask_y[s:e + 1]
        if not mx.any() or not my.any():
            out.append(np.nan)
            continue
        k = np.exp(-np.abs(t[:, None] - t[None, :]) / tau_ticks)
        k[np.abs(t[:, None] - t[None, :]) >= 5 * tau_ticks] = 0.0
        kx, ky = k[:, mx].sum(1), k[:, my].sum(1)
        br_x = np.sum(ky[mx] / kx[mx]) / my.sum()
        br_y = np.sum(kx[my] / ky[my]) / mx.sum()
        out.append(100 - 50 * (br_x + br_y))
    return np.asarray(out)


def engine(d, scheme, variant):
    eng = tttrlib.TwoCDE(d)
    if scheme == "pie":
        if variant == "alex":
            eng.set_donor_excitation([0, 1], [PROMPT])
            eng.set_acceptor_excitation([1], [DELAYED])
        else:
            eng.set_donor([0], [PROMPT])
            eng.set_acceptor([1], [PROMPT])
    else:
        eng.set_alternation(ALEX_PERIOD)
        if variant == "alex":
            eng.set_donor_excitation([0, 1], [], [DONOR_PHASE])
            eng.set_acceptor_excitation([1], [], [ACCEPTOR_PHASE])
        else:
            eng.set_donor([0], [], [DONOR_PHASE])
            eng.set_acceptor([1], [], [DONOR_PHASE])
    return eng


def medians(scheme):
    """{case: {"ungated": ..., "alex": ..., "fret": ...}} medians over the bursts."""
    out = {}
    for i, case in enumerate(CASES):
        d, macro, micro, det, bounds = simulate(case, scheme, seed=10 + i)
        tick = PIE_TICK if scheme == "pie" else ALEX_TICK
        row = {"ungated": float(np.nanmedian(
            alex_2cde_numpy(macro, det == 0, det == 1, bounds, TAU_S / tick)))}
        for variant, v in (("alex", tttrlib.TwoCDE.ALEX_2CDE), ("fret", tttrlib.TwoCDE.FRET_2CDE)):
            eng = engine(d, scheme, variant)
            eng.compute(bounds, TAU_S, v, tttrlib.TwoCDE.LAPLACE)
            row[variant] = float(np.nanmedian(eng.two_cde))
        out[case] = row
    return out


@pytest.fixture(scope="module", params=["pie", "alex"])
def table(request):
    return request.param, medians(request.param)


@pytest.mark.slow  # the module fixture simulates 1200 bursts
def test_alex_2cde_static_is_near_zero(table):
    _, m = table
    assert -2.0 < m["static"]["alex"] < 6.0


@pytest.mark.slow  # the module fixture simulates 1200 bursts
def test_alex_2cde_is_flat_under_fret_dynamics(table):
    _, m = table
    assert abs(m["switching"]["alex"] - m["static"]["alex"]) < 3.0


@pytest.mark.slow  # the module fixture simulates 1200 bursts
def test_alex_2cde_flags_acceptor_blinking(table):
    _, m = table
    assert m["blinking"]["alex"] > 15.0
    assert m["blinking"]["alex"] > m["static"]["alex"] + 12.0


@pytest.mark.slow  # the module fixture simulates 1200 bursts
def test_fret_2cde_static_near_ten_and_dynamic_high(table):
    _, m = table
    assert 5.0 < m["static"]["fret"] < 15.0
    assert m["switching"]["fret"] > 30.0


@pytest.mark.slow  # the module fixture simulates 1200 bursts
def test_ungated_detectors_read_fret_dynamics_as_blinking(table):
    """Green vs red detector without excitation windows (what the tool used to
    hand the engine) raises 'ALEX-2CDE' for pure FRET dynamics."""
    _, m = table
    assert m["switching"]["ungated"] > m["switching"]["alex"] + 3.0


def test_defined_streams_match_numpy_transcription():
    d, macro, micro, det, bounds = simulate("blinking", "pie", seed=3, n_bursts=20)
    dex, _, _, aex_a = _streams("pie", micro, macro, det)
    ref = alex_2cde_numpy(macro, dex, aex_a, bounds, TAU_S / PIE_TICK)
    eng = engine(d, "pie", "alex")
    eng.compute(bounds, TAU_S, tttrlib.TwoCDE.ALEX_2CDE, tttrlib.TwoCDE.LAPLACE)
    np.testing.assert_allclose(eng.two_cde, ref, rtol=1e-9, atol=1e-7)


def test_macro_phase_gating_matches_masks():
    """A wrapped phase window and an offset select the same photons as the masks."""
    d, macro, micro, det, bounds = simulate("static", "alex", seed=4, n_bursts=20)
    dex, _, _, aex_a = _streams("alex", micro, macro, det)
    ref = alex_2cde_numpy(macro, dex, aex_a, bounds, TAU_S / ALEX_TICK)
    eng = tttrlib.TwoCDE(d)
    # shift the fold by 700 ticks: donor phase [700, 2700), acceptor wraps [2700, 700)
    eng.set_alternation(ALEX_PERIOD, 700)
    eng.set_donor_excitation([0, 1], [], [(700.0, 2700.0)])
    eng.set_acceptor_excitation([1], [], [(2700.0, 700.0)])
    eng.compute(bounds, TAU_S, tttrlib.TwoCDE.ALEX_2CDE, tttrlib.TwoCDE.LAPLACE)
    np.testing.assert_allclose(eng.two_cde, ref, rtol=1e-9, atol=1e-7)


@pytest.mark.parametrize("setup", [
    # two detectors, no excitation windows (the old tool call)
    lambda e: (e.set_donor_excitation([0]), e.set_acceptor_excitation([1])),
    # only one stream gated
    lambda e: (e.set_donor_excitation([0, 1], [PROMPT]), e.set_acceptor_excitation([1])),
    # overlapping micro-time windows
    lambda e: (e.set_donor_excitation([0, 1], [(0, 2000)]),
               e.set_acceptor_excitation([1], [(1500, 3124)])),
    # phase windows without an alternation period
    lambda e: (e.set_donor_excitation([0, 1], [], [DONOR_PHASE]),
               e.set_acceptor_excitation([1], [], [ACCEPTOR_PHASE])),
])
def test_alex_2cde_refuses_streams_not_separated_by_excitation(setup):
    d, *_, bounds = simulate("static", "pie", seed=5, n_bursts=3)
    eng = tttrlib.TwoCDE(d)
    setup(eng)
    with pytest.raises(ValueError, match="separated by excitation"):
        eng.compute(bounds, TAU_S, tttrlib.TwoCDE.ALEX_2CDE, tttrlib.TwoCDE.LAPLACE)


def test_fret_2cde_runs_ungated():
    d, *_, bounds = simulate("static", "pie", seed=6, n_bursts=5)
    eng = tttrlib.TwoCDE(d)
    eng.set_donor([0])
    eng.set_acceptor([1])
    eng.compute(bounds, TAU_S, tttrlib.TwoCDE.FRET_2CDE, tttrlib.TwoCDE.LAPLACE)
    assert np.isfinite(eng.two_cde).all()


def test_phase_windows_need_a_period_for_any_variant():
    d, *_, bounds = simulate("static", "pie", seed=7, n_bursts=3)
    eng = tttrlib.TwoCDE(d)
    eng.set_donor([0], [], [DONOR_PHASE])
    eng.set_acceptor([1], [], [DONOR_PHASE])
    with pytest.raises(ValueError, match="alternation period"):
        eng.compute(bounds, TAU_S, tttrlib.TwoCDE.FRET_2CDE, tttrlib.TwoCDE.LAPLACE)


@pytest.mark.parametrize("window", [(-1.0, 10.0), (0.0, 4001.0), (1.0, 1.0), (float('nan'), 10.0)])
def test_invalid_phase_windows_are_rejected(window):
    d, *_, bounds = simulate("static", "alex", seed=7, n_bursts=3)
    eng = tttrlib.TwoCDE(d)
    eng.set_alternation(ALEX_PERIOD)
    eng.set_donor([0], [], [window])
    eng.set_acceptor([1], [], [DONOR_PHASE])
    with pytest.raises(ValueError, match="macro-phase window"):
        eng.compute(bounds, TAU_S, tttrlib.TwoCDE.FRET_2CDE, tttrlib.TwoCDE.LAPLACE)


if __name__ == "__main__":
    for scheme in ("pie", "alex"):
        print(f"{scheme}: case        ALEX-2CDE ungated  ALEX-2CDE defined  FRET-2CDE (Dex only)")
        for case, r in medians(scheme).items():
            print(f"     {case:10s}  {r['ungated']:17.1f}  {r['alex']:17.1f}  {r['fret']:20.1f}")


def test_macro_phase_preserves_large_integer_timestamps():
    """Phase gating is unchanged when a recording starts beyond 2**53 ticks."""
    d, macro, micro, det, bounds = simulate("static", "alex", seed=11, n_bursts=3)
    shift = ((2**53 // ALEX_PERIOD) + 1) * ALEX_PERIOD
    shifted = tttrlib.TTTR((macro + shift).astype(np.uint64), micro.astype(np.uint16),
                           det.astype(np.int8), np.zeros(macro.size, np.int8))
    shifted.header.set_macro_time_resolution(ALEX_TICK)
    results = []
    for data in (d, shifted):
        eng = engine(data, "alex", "alex")
        eng.compute(bounds, TAU_S, tttrlib.TwoCDE.ALEX_2CDE, tttrlib.TwoCDE.LAPLACE)
        results.append(eng.two_cde)
    np.testing.assert_allclose(*results, rtol=0, atol=1e-10)


@pytest.mark.parametrize("window", [(-1, 3), (4, 3)])
def test_invalid_micro_windows_are_rejected(window):
    d, *_, bounds = simulate("static", "pie", seed=9, n_bursts=3)
    eng = tttrlib.TwoCDE(d)
    eng.set_donor([0], [window])
    eng.set_acceptor([1], [PROMPT])
    with pytest.raises(ValueError, match="micro-time window"):
        eng.compute(bounds, TAU_S, tttrlib.TwoCDE.FRET_2CDE, tttrlib.TwoCDE.LAPLACE)


@pytest.mark.parametrize("scheme", ["pie", "alex"])
def test_detector_gates_intersect_excitation_windows(scheme):
    d, macro, micro, det, bounds = simulate("blinking", scheme, seed=12, n_bursts=8)
    if scheme == "alex":
        # µs-ALEX phase still permits independent detector micro-time gates.
        micro = (np.arange(len(macro)) % 8).astype(np.int64)
        d = tttrlib.TTTR(macro.astype(np.uint64), micro.astype(np.uint16),
                         det.astype(np.int8), np.zeros(macro.size, np.int8))
        d.header.set_macro_time_resolution(ALEX_TICK)
        gates = {0: (0, 3), 1: (2, 6)}
    else:
        gates = {0: (90, 240), 1: (110, 1700)}
    dex, _, _, aex_a = _streams(scheme, micro, macro, det)
    gate = (((det == 0) & (micro >= gates[0][0]) & (micro <= gates[0][1])) |
            ((det == 1) & (micro >= gates[1][0]) & (micro <= gates[1][1])))
    ref = alex_2cde_numpy(macro, dex & gate, aex_a & gate, bounds,
                           TAU_S / (PIE_TICK if scheme == "pie" else ALEX_TICK))
    eng = engine(d, scheme, "alex")
    eng.set_stream_channel_ranges("donor_excitation", 0, [gates[0]])
    eng.set_stream_channel_ranges("donor_excitation", 1, [gates[1]])
    eng.set_stream_channel_ranges("acceptor_excitation", 1, [gates[1]])
    eng.compute(bounds, TAU_S, tttrlib.TwoCDE.ALEX_2CDE, tttrlib.TwoCDE.LAPLACE)
    np.testing.assert_allclose(eng.two_cde, ref, rtol=1e-9, atol=1e-7, equal_nan=True)


def test_detector_gate_rejects_unknown_channel():
    d, *_, bounds = simulate("static", "pie", seed=13, n_bursts=1)
    eng = engine(d, "pie", "alex")
    with pytest.raises(ValueError, match="unknown stream or channel"):
        eng.set_stream_channel_ranges("donor_excitation", 42, [(0, 100)])
