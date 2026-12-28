"""Beal's bound (`HmmVB.loglik_beal`, `HmmVB.elbo`) when photons have the same time.

A photon that follows another at the same macro time has no gap, and the engine marks it with
the gap slot -1.  The forward pass of the bound took that for an index: it read the memory in
front of its table of matrix powers.  The bound came out at any value or at minus infinity, and
data in which every gap is 0 have no table at all: the process crashed.
"""

import os
import subprocess
import sys
import unittest

import numpy as np

import tttrlib


def _tilde(alpha):
    """exp(E[ln p]) of the rows of a Dirichlet posterior."""
    from scipy.special import digamma

    return np.exp(digamma(alpha) - digamma(alpha.sum(-1, keepdims=True)))


def _forward(vb, times, streams):
    """The bound's data term in NumPy: the powers of the sub-stochastic matrix, A^0 = 1."""
    prior = np.asarray(vb.alpha_prior, float)
    n = prior.size
    pi = _tilde(prior)
    trans = _tilde(np.asarray(vb.alpha_trans, float).reshape(n, n))
    obs = _tilde(np.asarray(vb.alpha_obs, float).reshape(n, -1))
    total = 0.0
    for t, s in zip(times, streams):
        a = pi * obs[:, s[0]]
        total += np.log(a.sum())
        a = a / a.sum()
        for k in range(1, len(t)):
            a = (a @ np.linalg.matrix_power(trans, int(t[k] - t[k - 1]))) * obs[:, s[k]]
            total += np.log(a.sum())
            a = a / a.sum()
    return total


class TestBoundWithPhotonsAtOneTime(unittest.TestCase):

    def _fit(self, seed, share):
        """20 bursts of 60 photons; *share* of them have the time of the photon before."""
        rng = np.random.default_rng(seed)
        times = [
            np.cumsum(rng.integers(1, 40, size=60) * (rng.random(60) >= share)).tolist()
            for _ in range(20)
        ]
        true = tttrlib.HmmModel([0.5, 0.5], [0.999, 0.001, 0.002, 0.998], [0.8, 0.2, 0.25, 0.75])
        streams = [list(b) for b in tttrlib.HMM.simulate_bursts(true, times, seed + 1)]
        engine = tttrlib.HMM()
        engine.set_bursts(times, streams, 2)
        start = tttrlib.HmmModel([0.5, 0.5], [0.99, 0.01, 0.01, 0.99], [0.7, 0.3, 0.3, 0.7])
        return tttrlib.fit_vb(engine, start), times, streams

    def test_the_bound_is_the_forward_pass_whatever_the_gaps(self):
        for share in (0.0, 0.01, 0.2):
            for seed in (1, 2, 3):
                vb, times, streams = self._fit(seed, share)
                same = sum(int((np.diff(t) == 0).sum()) for t in times)
                self.assertEqual(same > 0, share > 0)
                self.assertAlmostEqual(vb.loglik_beal, _forward(vb, times, streams), delta=1e-8)
                # two states: the iteration's own value is K (K - 1) / 2 = 1 above the bound
                self.assertAlmostEqual(vb.elbo_normalised - vb.elbo, 1.0, delta=0.05)

    def test_bursts_without_any_gap(self):
        """No gap at all, no table of powers. In a process of its own, because it crashed."""
        code = (
            "import tttrlib\n"
            "e = tttrlib.HMM()\n"
            "e.set_bursts([[5, 5, 5], [9, 9]], [[0, 1, 0], [1, 1]], 2)\n"
            "m = tttrlib.HmmModel([0.5, 0.5], [0.99, 0.01, 0.01, 0.99], [0.7, 0.3, 0.3, 0.7])\n"
            "print(tttrlib.fit_vb(e, m).loglik_beal)\n"
        )
        run = subprocess.run(
            [sys.executable, "-c", code], capture_output=True, text=True, env=dict(os.environ)
        )
        self.assertEqual(run.returncode, 0, run.stderr[-500:])
        value = float(run.stdout.split()[-1])
        self.assertTrue(np.isfinite(value) and -20.0 < value < 0.0, value)


if __name__ == "__main__":
    unittest.main()
