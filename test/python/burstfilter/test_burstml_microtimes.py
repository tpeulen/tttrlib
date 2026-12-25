"""Micro-time marks must enter state-specific signal/background observations."""
import json

import numpy as np
import pytest

import tttrlib


TIMES = [0.01, 0.018, 0.025, 0.031, 0.6, 0.608, 0.617, 0.63, 0.641]
COLOURS = [0, 1, 0, 0, 1, 0, 1, 0, 1]
OFFSETS = [0, 4, 9]
PARAMS = [150.0, 300.0, 0.8, 2.5, 0.8, 0.4, 0.85, 0.45, 2.5, 0.8]


def model():
    ml = tttrlib.BurstML()
    ml.set_n_states(2)
    ml.set_jmax(8)
    ml.set_n_th(2)
    ml.set_burst_data(TIMES, COLOURS, OFFSETS)
    return ml


def test_unit_microtime_marks_recover_colour_likelihood_and_clear_is_exact():
    ml = model()
    baseline = ml.neg_log_likelihood(PARAMS)
    assert np.isfinite(baseline)
    ml.set_microtime_emissions([1.0] * (len(TIMES) * 2), [1.0] * len(TIMES))
    assert ml.neg_log_likelihood(PARAMS) == pytest.approx(baseline, abs=1e-9)
    ml.clear_microtime_emissions()
    assert ml.neg_log_likelihood(PARAMS) == baseline


def test_uniform_microtime_marks_add_the_observed_log_probabilities():
    ml = model()
    baseline = ml.neg_log_likelihood(PARAMS)
    probability = np.linspace(0.12, 0.85, len(TIMES))
    signal = np.repeat(probability, 2)
    ml.set_microtime_emissions(signal.tolist(), probability.tolist())
    expected = baseline - np.log(probability).sum()
    assert ml.neg_log_likelihood(PARAMS) == pytest.approx(expected, abs=1e-9)


def test_background_marks_do_not_reweight_signal_when_background_rate_is_zero():
    ml = model()
    params = PARAMS[:-2] + [0.0, 0.0]
    baseline = ml.neg_log_likelihood(params)
    ml.set_microtime_emissions([1.0] * (len(TIMES) * 2), [0.03] * len(TIMES))
    assert ml.neg_log_likelihood(params) == pytest.approx(baseline, abs=1e-9)
    # With background present the same marks change the mixture observation.
    assert ml.neg_log_likelihood(PARAMS) != pytest.approx(model().neg_log_likelihood(PARAMS), abs=1e-5)


def test_state_specific_signal_marks_are_not_collapsed_to_one_photon_factor():
    ml = model()
    first = np.tile([0.9, 0.05], len(TIMES))
    second = np.tile([0.05, 0.9], len(TIMES))
    ml.set_microtime_emissions(first.tolist(), [0.3] * len(TIMES))
    a = ml.neg_log_likelihood(PARAMS)
    ml.set_microtime_emissions(second.tolist(), [0.3] * len(TIMES))
    b = ml.neg_log_likelihood(PARAMS)
    assert np.isfinite(a) and np.isfinite(b)
    assert abs(a - b) > 1e-4


def test_photonmle_components_feed_burstml_without_a_second_background_mixture():
    n, dt = 80, 0.08
    bins = np.arange(n, dtype=float)
    irf = np.concatenate([np.exp(-0.5 * ((bins - 12) / 2) ** 2),
                          0.8 * np.exp(-0.5 * ((bins - 14) / 2.5) ** 2)])
    bg = np.concatenate([0.5 + bins / n, 1.2 - 0.5 * bins / n])
    bg /= bg.sum()
    cfg = dict(dt=dt, period=n * dt, n=n, irf=irf.tolist(), background=bg.tolist(),
               g=1.25, l1=0.02, l2=0.03, convolution_mode="fit23",
               fit_start=0, fit_stop=n, coarsen=1)
    photon = tttrlib.PhotonMLE(json.dumps(cfg))
    micro = np.array([13, 18, 22, 30, 41, 16, 24, 45, 60], np.int32)
    pol = np.array([0, 1, 1, 0, 1, 0, 1, 0, 1], np.int8)
    # gamma=0 gives unmixed signal; gamma=1 gives the background pattern alone.
    states = [[1.2, 0.0, 0.38, 0.6], [4.1, 0.0, 0.38, 1.8]]
    signal = np.column_stack([np.exp(photon.photon_log_prob(p, micro, pol, True)) for p in states])
    background = np.exp(photon.photon_log_prob([2.0, 1.0, 0.38, 1.0], micro, pol, True))
    all_micro = np.tile(np.arange(n, dtype=np.int32), 2)
    all_pol = np.repeat(np.arange(2, dtype=np.int8), n)
    for p in states + [[2.0, 1.0, 0.38, 1.0]]:
        assert np.exp(photon.photon_log_prob(p, all_micro, all_pol, True)).sum() == pytest.approx(1.0)
    ml = model()
    ml.set_microtime_emissions(signal.ravel().tolist(), background.tolist())
    actual = ml.neg_log_likelihood(PARAMS)
    assert np.isfinite(actual)
    ml.set_microtime_emissions(signal[:, ::-1].ravel().tolist(), background.tolist())
    assert abs(actual - ml.neg_log_likelihood(PARAMS)) > 1e-4
    no_bg = PARAMS[:-2] + [0.0, 0.0]
    ml.set_microtime_emissions(signal.ravel().tolist(), background.tolist())
    expected = ml.neg_log_likelihood(no_bg)
    ml.set_microtime_emissions(signal.ravel().tolist(), np.zeros_like(background).tolist())
    assert ml.neg_log_likelihood(no_bg) == expected


@pytest.mark.parametrize("signal,background", [
    ([1.0] * 17, [1.0] * 9), ([1.0] * 18, [1.0] * 8),
    ([-1.0] + [1.0] * 17, [1.0] * 9),
    ([np.nan] + [1.0] * 17, [1.0] * 9),
    ([1.0] * 18, [np.inf] + [1.0] * 8),
])
def test_invalid_marks_are_rejected(signal, background):
    with pytest.raises((ValueError, RuntimeError)):
        model().set_microtime_emissions(signal, background)


def test_changing_state_count_requires_new_marks_and_replacing_data_clears_them():
    ml = model()
    baseline = ml.neg_log_likelihood(PARAMS)
    ml.set_microtime_emissions([0.5] * 18, [0.5] * 9)
    ml.set_n_states(3)
    with pytest.raises((ValueError, RuntimeError)):
        ml.neg_log_likelihood([1.0] * 15)
    ml.set_n_states(2)
    ml.set_burst_data(TIMES, COLOURS, OFFSETS)
    assert ml.neg_log_likelihood(PARAMS) == baseline


def test_impossible_marked_sequence_has_zero_likelihood():
    ml = model()
    ml.set_microtime_emissions([0.0] * 18, [0.0] * 9)
    assert ml.neg_log_likelihood(PARAMS) == np.inf
