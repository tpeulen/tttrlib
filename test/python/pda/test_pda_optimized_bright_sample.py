"""`PDA_OPTIMIZED` for a sample so bright that P(F = 0) is below 1e-15.

Both implementations compute the same model: every event is one species, F photons are
split between the two channels, and the background is added. Reference: the definition
written out.
"""
from math import exp

import numpy as np
import pytest
import tttrlib

NMAX, MEAN = 110, 40.0
AMPLITUDES, PROBABILITIES = [0.6, 0.4], [0.3, 0.85]


def poisson_pf(lam, nmax):
    p = np.zeros(nmax + 1)
    p[0] = exp(-lam)
    for i in range(1, nmax + 1):
        p[i] = p[i - 1] * lam / i
    return p / p.sum()


def pda_of(implementation):
    pf = poisson_pf(MEAN, NMAX)
    assert 0.0 < pf[0] < 1e-15
    pda = tttrlib.Pda(hist2d_nmax=NMAX, hist2d_nmin=0, background_ch1=0.0, background_ch2=0.0,
                      pF=pf.tolist(), implementation=implementation)
    for a, p in zip(AMPLITUDES, PROBABILITIES):
        pda.append(a, p)
    return pda


def mean_photons(s1s2):
    n = np.add.outer(np.arange(s1s2.shape[0]), np.arange(s1s2.shape[1]))
    return float((s1s2 * n).sum() / s1s2.sum())


def test_the_model_holds_the_photons_of_pf():
    s1s2 = pda_of(tttrlib.PDA_OPTIMIZED).s1s2
    assert mean_photons(s1s2) == pytest.approx(MEAN, rel=1e-6)
    assert s1s2.sum() == pytest.approx(1.0, rel=1e-9)


def test_both_implementations_give_the_same_model():
    np.testing.assert_allclose(pda_of(tttrlib.PDA_OPTIMIZED).s1s2, pda_of(tttrlib.PDA_DEFAULT).s1s2,
                               rtol=0, atol=1e-13)


def test_the_histograms_of_the_species_add_up_to_the_histogram():
    pda = pda_of(tttrlib.PDA_OPTIMIZED)
    pda.histogram_function = lambda ch1, ch2: ch2 / (ch1 + ch2) if ch1 + ch2 else 0.0
    kw = dict(x_min=0.005, x_max=0.995, n_bins=50, log_x=False)
    _, y = pda.get_1dhistogram(**kw)
    _, rows = pda.get_1dhistogram_per_species(**kw)
    weighted = sum(a * np.asarray(row) for a, row in zip(AMPLITUDES, rows))
    np.testing.assert_allclose(weighted, y, rtol=0, atol=1e-12)
