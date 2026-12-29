#!/usr/bin/env python3
"""A model that gives a photon probability 0 cannot have produced the data.

Its log-likelihood is minus infinity.  The photon used to be left out of the sum,
and with it the rest of its burst: such a model looked *better* than the true one,
and the accelerated EM, whose extrapolation sets negative probabilities to 0, took
it for progress.  One simulated species then came out as two to four states.
"""
import unittest

import numpy as np
import pytest

import tttrlib


def _engine(times, streams, n_streams):
    eng = tttrlib.HMM()
    eng.set_bursts([list(map(int, t)) for t in times], [list(map(int, s)) for s in streams], n_streams)
    return eng


def _one_species(seed, n_bursts, burst_len, p):
    """Photons of one species: every colour is drawn from *p*, whatever the time."""
    rng = np.random.default_rng(seed)
    times = [np.cumsum(rng.integers(1, 40, size=burst_len)) for _ in range(n_bursts)]
    streams = [rng.choice(len(p), size=burst_len, p=p) for _ in range(n_bursts)]
    return _engine(times, streams, len(p))


def _known_states(k, seed, n_bursts=100, burst_len=180):
    """*k* states with their own donor/acceptor ratio and slow exchange, three streams."""
    rng = np.random.default_rng(100 * k + seed)
    efficiency = {2: (0.25, 0.75), 3: (0.15, 0.5, 0.85)}[k]
    obs = [[0.6 * (1.0 - e), 0.6 * e, 0.4] for e in efficiency]
    trans = np.full((k, k), 4e-4 / (k - 1))
    np.fill_diagonal(trans, 1.0 - 4e-4)
    true = tttrlib.HmmModel([1.0 / k] * k, trans.ravel().tolist(), np.ravel(obs).tolist())
    times = [np.cumsum(rng.integers(1, 40, size=burst_len)).tolist() for _ in range(n_bursts)]
    return _engine(times, tttrlib.HMM.simulate_bursts(true, times, seed + 1), 3), np.array(obs)


def _reference(eng, model):
    """The log-likelihood from a forward pass written here, burst by burst."""
    trans, obs, prior = (np.asarray(a, float) for a in (model.trans_np, model.obs_np, model.prior_np))
    powers = [np.linalg.matrix_power(trans, int(d)) for d in eng.get_unique_dt()]
    y, slot, offsets = (np.asarray(a) for a in (eng.get_streams(), eng.get_gap_slot(), eng.get_offsets()))
    out = []
    for start, stop in zip(offsets[:-1], offsets[1:]):
        a, total = prior * obs[:, y[start]], 0.0
        for k in range(start, stop):
            if k > start:
                a = (a @ powers[slot[k - 1]] if slot[k - 1] >= 0 else a) * obs[:, y[k]]
            if not a.sum() > 0.0:
                total = -np.inf
                break
            total += np.log(a.sum())
            a = a / a.sum()
        out.append(total)
    return np.array(out)


#: one species: bursts, photons per burst, probability of each stream
SHAPE = (40, 100, (0.3, 0.3, 0.4))
#: seed of the sample, number of states and seed of the start where the accelerated fit went
#: wrong: 1000 to 1400 photons of 4000 left out, log-likelihood 1206 to 1538 above the plain fit's
SAMPLES = ((1, 2, 1), (3, 2, 0), (5, 4, 1))
#: two states: only the second emits stream 1; and one that nobody emits (stream 2)
ZERO_IN_ONE = ([0.5, 0.5], [0.99, 0.01, 0.02, 0.98], [1.0, 0.0, 0.0, 0.4, 0.6, 0.0])


class TestTheLikelihood(unittest.TestCase):
    def test_a_photon_no_state_emits_makes_the_likelihood_minus_infinity(self):
        """Wherever the photon is: first, in the middle, last, or in a coincidence."""
        times = [0, 5, 9, 9, 20]
        good = _engine([times], [[0, 1, 0, 0, 1]], 3)
        model = tttrlib.HmmModel(*ZERO_IN_ONE)
        self.assertTrue(np.isfinite(good.evaluate(model).loglik))
        for place in range(5):
            colours = [0, 1, 0, 0, 1]
            colours[place] = 2
            eng = _engine([times, times], [[0, 1, 0, 0, 1], colours], 3)
            self.assertEqual(eng.evaluate(model).loglik, -np.inf, place)
            for accelerate in (True, False):
                one = eng.optimize(model, 1, 0.0, 1e-12, accelerate)
                self.assertEqual(one.loglik, -np.inf, place)
                self.assertEqual(one.logpost, -np.inf)
                self.assertFalse(one.converged)
                self.assertEqual(one.bic(), np.inf)
                np.testing.assert_array_equal(one.obs_np, model.obs_np)

    def test_coincident_photons_of_two_states_are_impossible(self):
        """Two photons at one time come from one state; no state emits both colours."""
        model = tttrlib.HmmModel([0.5, 0.5], [0.9, 0.1, 0.1, 0.9], [1.0, 0.0, 0.0, 1.0])
        self.assertTrue(np.isfinite(_engine([[0, 4]], [[0, 1]], 2).evaluate(model).loglik))
        self.assertEqual(_engine([[4, 4]], [[0, 1]], 2).evaluate(model).loglik, -np.inf)

    def test_the_statistics_are_those_of_the_bursts_that_are_explained(self):
        model = tttrlib.HmmModel(*ZERO_IN_ONE)
        first, second = ([0, 5, 9, 12], [0, 1, 0, 1]), ([0, 3, 7, 8], [1, 0, 2, 0])
        both = _engine([second[0], first[0]], [second[1], first[1]], 3).evaluate(model)
        alone = _engine([first[0]], [first[1]], 3).evaluate(model)
        np.testing.assert_allclose(both.gamma_obs, alone.gamma_obs, rtol=1e-13)
        np.testing.assert_allclose(both.xi, alone.xi, rtol=1e-13)
        np.testing.assert_allclose(both.prior_counts, alone.prior_counts, rtol=1e-13)

    def test_a_zero_that_another_state_makes_up_for_is_no_obstacle(self):
        eng, _ = _known_states(2, seed=3, n_bursts=20)
        model = tttrlib.HmmModel([0.9, 0.1], [0.99, 0.01, 0.02, 0.98], [0.7, 0.0, 0.3, 0.3, 0.4, 0.3])
        want = _reference(eng, model).sum()
        self.assertTrue(np.isfinite(want))
        self.assertAlmostEqual(eng.evaluate(model).loglik, want, delta=1e-9 * abs(want))
        fit = eng.optimize(model, 300, 1e-9)
        self.assertGreater(fit.loglik, want)
        self.assertEqual(fit.obs_np[0, 1], 0.0)


class TestTheFit(unittest.TestCase):
    def _check(self, eng, fit):
        """The model can produce every burst, and the reported likelihood is its own."""
        want = _reference(eng, fit)
        self.assertTrue(np.all(np.isfinite(want)), f"{np.sum(~np.isfinite(want))} impossible bursts")
        got = eng.optimize(fit, 1, 0.0, 1e-12, False).loglik
        self.assertAlmostEqual(got, want.sum(), delta=1e-9 * abs(want.sum()))
        # fit.loglik is that of the model one step before the last: they differ by that step
        self.assertAlmostEqual(fit.loglik, want.sum(), delta=0.05)
        self.assertEqual(eng.gamma(fit)[1], 0)

    @pytest.mark.slow
    def test_the_accelerated_fit_of_one_species_is_not_better_than_the_plain_one(self):
        """The extrapolated model is rejected and the fit goes on: see SAMPLES."""
        for seed, n_states, start in SAMPLES:
            eng = _one_species(seed, *SHAPE)
            init = tttrlib.HMM.factory_model(n_states, len(SHAPE[2]), 1e-4, start)
            fast = eng.optimize(init, 500, 1e-7, 1e-12, True)
            slow = eng.optimize(init, 500, 1e-7, 1e-12, False)
            self._check(eng, fast)
            self.assertLess(fast.loglik - slow.loglik, 5.0, (seed, n_states, start))

    @pytest.mark.heavy  # 72 fits of up to 500 steps
    def test_one_two_and_three_states_are_found(self):
        """BIC takes the number of states that was simulated: no more, and no fewer."""
        for k in (1, 2, 3):
            for seed in (1, 3):
                if k == 1:
                    eng = _one_species(seed, *SHAPE)
                else:
                    eng, obs = _known_states(k, seed)
                fits = {
                    n: max((eng.optimize(tttrlib.HMM.factory_model(n, 3, 1e-4, r), 500, 1e-7)
                            for r in range(3)), key=lambda m: m.loglik)
                    for n in range(1, 5)
                }
                for fit in fits.values():
                    self._check(eng, fit)
                self.assertEqual(min(fits, key=lambda n: fits[n].bic()), k, (k, seed))
                if k > 1:
                    found = fits[k].obs_np
                    np.testing.assert_allclose(found[np.argsort(found[:, 1])], obs, atol=0.04)

    def test_a_start_that_cannot_explain_a_burst_is_named(self):
        """EM cannot leave a zero again: it says which photon, and does not fit the rest."""
        times = [[0, 5, 9], [0, 5, 9, 14], [3, 5]]
        eng = _engine(times, [[0, 1, 0], [0, 1, 2, 0], [2, 1]], 3)
        for accelerate in (True, False):
            for single in (True, False):
                with self.assertRaises(ValueError) as caught:
                    eng.optimize(tttrlib.HmmModel(*ZERO_IN_ONE), 100, 1e-7, 1e-12, accelerate, single)
                text = str(caught.exception)
                self.assertIn("the start model", text)
                self.assertIn("2 of 3 bursts", text)
                self.assertIn("burst 1 at its photon 2 (stream 2)", text)

    def test_the_micro_time_bin_is_named(self):
        eng = tttrlib.HMM()
        eng.set_bursts_micro([[0, 5, 9]], [[0, 1, 1]], [[3, 0, 2]], 2, 4)
        obs = np.full((1, 8), 1.0 / 7)
        obs[0, 1 * 4 + 2] = 0.0
        with self.assertRaisesRegex(ValueError, r"photon 2 \(stream 1, micro-time bin 2\)"):
            eng.optimize(tttrlib.HmmModel([1.0], [1.0], obs.ravel().tolist()), 10)

    def test_fixed_probabilities_that_exclude_a_photon_are_named(self):
        eng, _ = _known_states(2, seed=1, n_bursts=10)
        fixed = tttrlib.HmmConstraints(2, 3)
        fixed.fix_emission(0, 1, 0.0)
        fixed.fix_emission(1, 1, 0.0)
        for accelerate in (True, False):
            with self.assertRaisesRegex(ValueError, "fixed probabilities"):
                eng.optimize(tttrlib.HMM.factory_model(2, 3, 1e-3, 0), 100, 1e-7, 1e-12,
                             accelerate, False, None, fixed)


class TestTheDecoders(unittest.TestCase):
    #: the second burst holds a photon that the model excludes
    TIMES = [[0, 5, 9, 12], [0, 3, 7, 8, 30], [2, 6, 7]]
    STREAMS = [[0, 1, 0, 1], [1, 0, 2, 0, 1], [1, 1, 0]]

    def setUp(self):
        self.model = tttrlib.HmmModel(*ZERO_IN_ONE)
        self.eng = _engine(self.TIMES, self.STREAMS, 3)
        self.rest = _engine(self.TIMES[::2], self.STREAMS[::2], 3)
        self.explained = np.r_[0:4, 9:12]

    def test_viterbi(self):
        path, icl = self.eng.viterbi_path(self.model)
        rest, icl_rest = self.rest.viterbi_path(self.model)
        self.assertEqual(icl, np.inf)
        self.assertTrue(np.isfinite(icl_rest))
        np.testing.assert_array_equal(path[self.explained], rest)
        self.assertTrue(np.all((path >= 0) & (path < 2)))
        self.assertEqual(path[4], 1)     # stream 1 comes from state 1, here too

    def test_viterbi_takes_no_path_through_a_zero(self):
        """Two switches at 1e-200 cost more than the number that used to stand for log(0)."""
        model = tttrlib.HmmModel([1.0, 0.0], [1.0, 1e-200, 1e-200, 1.0], [1.0, 0.0, 0.0, 1.0])
        path, icl = _engine([[0, 1, 2]], [[0, 1, 0]], 2).viterbi_path(model)
        np.testing.assert_array_equal(path, [0, 1, 0])
        self.assertAlmostEqual(icl, 800.0 * np.log(10.0) + model.n_free() * np.log(3.0), places=6)

    def test_gamma_counts_the_photons_of_the_excluded_burst(self):
        gamma, excluded = self.eng.gamma(self.model)
        self.assertEqual(excluded, 5)
        np.testing.assert_allclose(gamma[self.explained], self.rest.gamma(self.model)[0], rtol=1e-6)
        np.testing.assert_allclose(gamma.sum(axis=1), 1.0, rtol=1e-6)
        self.assertEqual(self.eng.jitter_path(self.model, 3)[1], 5)

    def test_no_path_is_drawn_from_a_model_without_one(self):
        with self.assertRaisesRegex(ValueError, r"1 of 3 bursts.*burst 1 at its photon 2"):
            self.eng.ffbs_paths(self.model, 1, 4)
        self.assertEqual(self.rest.ffbs_paths(self.model, 1, 4).shape, (4, 7))


class TestTheSampler(unittest.TestCase):
    def test_a_start_with_a_zero_is_left_behind(self):
        eng, _ = _known_states(2, seed=2, n_bursts=20)
        start = tttrlib.HmmModel([0.5, 0.5], [0.99, 0.01, 0.01, 0.99], [1.0, 0.0, 0.0, 0.5, 0.0, 0.5])
        self.assertEqual(eng.evaluate(start).loglik, -np.inf)
        post = eng.sample(start, 20, 20, 1, 4)
        self.assertTrue(np.all(np.isfinite(np.asarray(post.loglik))))

    def test_an_emission_that_excludes_a_photon_is_named(self):
        """A photon that comes before the pulse, and no background."""
        eng = tttrlib.HMM()
        eng.set_bursts_micro([[0, 5, 9]], [[0, 0, 0]], [[1, 9, 12]], 1, 16)
        spec = tttrlib.HmmEmissionSpec.uniform(1, 1, 16, 0.5, 2.0)
        spec.t0 = -4.0
        start = tttrlib.HmmModel([1.0], [1.0], spec.build())
        start.n_micro_bins = 16
        self.assertEqual(eng.evaluate(start).loglik, -np.inf)
        with self.assertRaisesRegex(RuntimeError, r"micro-time bin 1\)"):
            eng.sample(start, 5, 5, 1, 1, None, 1, spec)
        with self.assertRaisesRegex(ValueError, "background fraction"):
            eng.optimize(start, 50, 1e-7, 1e-12, False, False, None, None, spec)
        spec.background_fraction = 0.05
        start = tttrlib.HmmModel([1.0], [1.0], spec.build())
        start.n_micro_bins = 16
        self.assertTrue(np.isfinite(eng.optimize(start, 50, 1e-7, 1e-12, False, False, None, None, spec).loglik))


if __name__ == "__main__":
    unittest.main()
