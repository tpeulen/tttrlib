"""What a channel collects of an exponential decay, for the references of the decay tests.

A response is a histogram: its light came anywhere within the channel. The decay is
collected over a channel, too. The integral over both, for a decay `exp(-t / tau)`.
"""
import numpy as np


def share(lag, tau, dt):
    """Light of a channel in the channel `lag` channels later (0, or 1 and more; not whole for
    pulses a period ago)."""
    lag, v = np.asarray(lag, dtype=float), dt / tau
    lost = -np.expm1(-v)
    with np.errstate(over="ignore"):
        later = dt * (lost / v) ** 2 * np.exp(-(lag - 1.0) * v)
    return np.where(lag > 0.4, later, np.where(lag == 0, dt * (v - lost) / v**2, 0.0))
