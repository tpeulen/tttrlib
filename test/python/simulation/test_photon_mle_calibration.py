"""Guard the independent simulator inputs used by the PhotonMLE benchmark."""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pytest


ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "benchmarks" / "photon_mle"))
spec = importlib.util.spec_from_file_location(
    "bench_calibrated_background", ROOT / "benchmarks" / "photon_mle" / "bench_calibrated_background.py"
)
calibration = importlib.util.module_from_spec(spec)
spec.loader.exec_module(calibration)


def test_independent_blank_rate_and_simulated_arrival_times():
    rate = calibration.blank_rate(11, 250.0)
    assert 450 < rate < 550  # two 250/s detector backgrounds, 1000-event blank
    assert calibration.blank_rate(11, 0.0) == 0.0
    micro, pol, labels, _irf, _bg, _dt, _tau, _rho, times = calibration.simulate(11, 250.0, 3000)
    assert len(micro) == len(pol) == len(labels) == len(times)
    assert np.all(np.diff(times) >= 0)
    assert 0 < labels.mean() < 1


def test_fixed_count_duration_likelihood_has_expected_rate_optimum():
    pytest.importorskip("scipy")
    from bench_duration_likelihood import duration_count_nll

    gamma = 20.0 / 99.0
    optimum = duration_count_nll(100, 20.0, gamma)
    assert optimum < duration_count_nll(100, 20.0, gamma * 0.9)
    assert optimum < duration_count_nll(100, 20.0, gamma * 1.1)
    assert duration_count_nll(100, 0.0, 0.0) == 0.0
    assert np.isinf(duration_count_nll(100, 0.0, 0.1))
