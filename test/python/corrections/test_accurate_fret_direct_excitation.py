# SPDX-License-Identifier: BSD-3-Clause
"""delta of acceptor-only bursts that were selected by a cut in S.

S contains I_DA, the counts delta averages: a cut S < c removes the bursts with
many of them. All data here are simulated with a known delta.
"""
import numpy as np
import pytest

import tttrlib
from afret_reference import auto as ref_auto
from afret_reference import populations as ref
from afret_reference import uncertainty as ref_unc
from test_accurate_fret_populations import _alex_bursts

DELTA = 0.05


def _acceptor_only(n, seed, delta=DELTA, alpha=0.07, background=(0.0, 0.0, 0.0)):
    rng = np.random.default_rng(seed)
    tot = rng.uniform(40, 160, n)
    dd = rng.poisson(np.full(n, 0.3 + background[0]))
    da = rng.poisson(delta * tot + 0.3 * alpha + background[1])
    return dd.astype(float), da.astype(float), rng.poisson(tot + background[2]).astype(float)


def _stoichiometry(dd, da, aa, gate):
    return tttrlib.corrected_es(dd, da, aa, **gate)["S"]


@pytest.mark.parametrize("background", [(0.0, 0.0, 0.0), (1.5, 2.0, 3.0)])
@pytest.mark.parametrize("width", [-0.5, 0.0, 1.0, 2.0])
def test_a_cut_at_any_place_gives_the_true_delta(width, background):
    gate = dict(gamma=0.8, alpha=0.07, beta=0.9, delta=0.04, bg_dd=background[0],
                bg_da=background[1], bg_aa=background[2])
    dd, da, aa = _acceptor_only(60000, 1, background=background)
    s = _stoichiometry(dd, da, aa, gate)
    cut = np.mean(s) + width * np.std(s)
    m = s < cut
    got = tttrlib.direct_excitation_below_stoichiometry(dd[m], da[m], aa[m], cut, **gate)
    plain = tttrlib.direct_excitation_from_acceptor_only(
        da[m], aa[m], dd[m], alpha=0.07, bg_dd=background[0], bg_da=background[1],
        bg_aa=background[2])
    assert got == pytest.approx(DELTA, rel=0.015)
    assert plain < 0.985 * DELTA
    assert got == pytest.approx(ref.direct_excitation_below_stoichiometry(
        dd[m], da[m], aa[m], cut, leakage=0.07, **gate), rel=1e-10)


def test_background_taken_off_before_still_scatters():
    """Counts minus a background per burst: delta needs to know what was taken off."""
    rng = np.random.default_rng(3)
    ms = rng.uniform(0.5, 3.0, 60000)
    tot = rng.uniform(40, 160, ms.size)
    b_dd, b_da, b_aa = 0.8 * ms, 1.5 * ms, 1.0 * ms
    dd = rng.poisson(0.3 + b_dd) - b_dd
    da = rng.poisson(DELTA * tot + 0.02 + b_da) - b_da
    aa = rng.poisson(tot + b_aa) - b_aa
    gate = dict(gamma=0.8, alpha=0.07, beta=0.9, delta=0.05)
    s = _stoichiometry(dd, da, aa, gate)
    cut = np.mean(s) + 2 * np.std(s)
    m = s < cut
    removed = dict(removed_da=b_da[m], removed_aa=b_aa[m])
    got = tttrlib.direct_excitation_below_stoichiometry(dd[m], da[m], aa[m], cut, **gate, **removed)
    assert got == pytest.approx(DELTA, rel=0.01)
    assert got == pytest.approx(ref.direct_excitation_below_stoichiometry(
        dd[m], da[m], aa[m], cut, leakage=0.07, **gate, **removed), rel=1e-10)
    assert tttrlib.direct_excitation_below_stoichiometry(dd[m], da[m], aa[m], cut, **gate) < got
    with pytest.raises(ValueError):
        tttrlib.direct_excitation_below_stoichiometry(dd[m], da[m], aa[m], cut, **gate,
                                                      removed_da=[1.0])


def test_auto_calibrate_with_background_taken_off_before():
    dd, da, aa = _alex_bursts(5, n_do=600, n_ao=800, fret=((0.25, 800), (0.7, 800)))
    rng = np.random.default_rng(5)
    ms = rng.uniform(0.5, 3.0, dd.size)
    b_da, b_aa = 1.5 * ms, 1.0 * ms
    da, aa = da + rng.poisson(b_da) - b_da, aa + rng.poisson(b_aa) - b_aa
    draw = ref_unc.draw_like_chisurf(4)
    got = tttrlib.auto_calibrate({"i_dd": dd, "i_da": da, "i_aa": aa, "removed_da": b_da,
                                  "removed_aa": b_aa}, None,
                                 dict(n_bootstrap=15, seed=4, bootstrap_indices=draw))
    want = ref_auto.auto_calibrate(dd, da, aa, n_bootstrap=15, seed=4, bootstrap=ref_unc.bootstrap,
                                   removed=dict(removed_da=b_da, removed_aa=b_aa))
    for key in ("gamma", "alpha", "beta", "delta"):
        assert got["factors"][key] == pytest.approx(want["factors"][key], rel=1e-10)
        assert got["uncertainties"][key] == pytest.approx(want["uncertainties"][key], rel=1e-8)
    without = tttrlib.auto_calibrate({"i_dd": dd, "i_da": da, "i_aa": aa})
    assert got["factors"]["delta"] > without["factors"]["delta"]


def test_without_a_cut_it_is_the_plain_ratio():
    dd, da, aa = _acceptor_only(500, 2)
    plain = tttrlib.direct_excitation_from_acceptor_only(da, aa, dd, alpha=0.07)
    for cut in (np.nan, 1.0):
        assert tttrlib.direct_excitation_below_stoichiometry(dd, da, aa, cut, alpha=0.07) == plain
    # a cut far above the population removes nothing
    far = tttrlib.direct_excitation_below_stoichiometry(dd, da, aa, 0.9, alpha=0.07)
    assert far == pytest.approx(plain, rel=2e-3)


@pytest.mark.slow
def test_auto_calibrate_finds_the_true_delta_with_an_honest_uncertainty():
    """12 measurements with 4000 acceptor-only bursts: the statistical error of delta is 0.7 %
    each, 0.2 % for their mean. The plain ratio of the bursts below the cut is 2-3 % low."""
    delta, pull, plain = [], [], []
    for seed in range(12):
        dd, da, aa = _alex_bursts(seed, n_do=1000, n_ao=4000, fret=((0.25, 1500), (0.7, 1500)))
        got = tttrlib.auto_calibrate({"i_dd": dd, "i_da": da, "i_aa": aa}, None,
                                     dict(n_bootstrap=40, seed=seed))
        m = got["split"]["acceptor_only"]
        plain.append(tttrlib.direct_excitation_from_acceptor_only(
            da[m], aa[m], dd[m], alpha=got["factors"]["alpha"]))
        delta.append(got["factors"]["delta"])
        pull.append((delta[-1] - DELTA) / got["uncertainties"]["delta"])
    assert np.mean(delta) == pytest.approx(DELTA, rel=0.008)
    assert np.mean(plain) < 0.985 * DELTA
    assert np.sqrt(np.mean(np.square(pull))) < 1.5
    assert np.max(np.abs(pull)) < 3.5
