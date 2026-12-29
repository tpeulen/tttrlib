# SPDX-License-Identifier: BSD-3-Clause
"""2I* of the sums VV + 2 VH written out, to compare the library with."""
import math

import numpy as np


def two_istar_p2s(counts, model):
    """2I* of the sums Z = VV + 2 VH from the formula of the manual (doc/fit-guide.rst).

    w is ln sum_k mp^(Z - 2k) ms^k / ((Z - 2k)! k!); the reference has the counts as the
    means. A mean of 0 has the one term that it does not multiply: 0^0 = 1.
    """
    def power(mean, k):
        return 0.0 if k == 0 else k * math.log(mean) if mean > 0 else -math.inf

    def w(z, mp, ms):
        terms = [power(mp, z - 2 * k) + power(ms, k) - math.lgamma(z - 2 * k + 1) - math.lgamma(k + 1)
                 for k in range(z // 2 + 1)]
        top = max(terms)
        return top + math.log(sum(math.exp(t - top) for t in terms))

    (cp, cs), (mp, ms) = np.reshape(counts, (2, -1)), np.reshape(model, (2, -1))
    return 2.0 / cp.size * sum(
        w(int(a + 2 * b), a, b) - w(int(a + 2 * b), p, s) for a, b, p, s in zip(cp, cs, mp, ms))
