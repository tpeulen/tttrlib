"""
TAC linearization from a reference-dye decay
============================================

A TAC linearization table is normally measured with uncorrelated light (room
light, a lamp): every TAC code then collects photons in proportion to its
width. Older data often have no such measurement, but a decay of a reference
dye (Rh110, fluorescein) recorded with the same TAC settings. This example
obtains the code widths from that decay with
:class:`tttrlib.ReferenceDecayLinearization`.

The decay of one dye is a single exponential, a background and, before the
laser pulse, the tail of the previous pulse. Codes after the instrument
response (the *tail*) and before the rise (the *pre-pulse* window) follow that
law, so their counts divided by the fitted law give the code widths there.
The pre-pulse window is one laser period after the previous pulse, which ties
the slow (integral) non-linearity to the lifetime; without it, a slow
exponential-shaped non-linearity cannot be told apart from a different
lifetime.
"""

import matplotlib.pyplot as plt
import numpy as np

import tttrlib

# %%
# A decay seen through a non-linear TAC
# -------------------------------------
#
# We simulate a 4 ns dye on a TAC with 4.069 ps codes and a 13.596 ns laser
# period. The code widths carry a ripple, every 16th code is missing (an ADC
# without that code) and the widths shrink by 4 % per ns along the TAC.

code_width, period = 4.069e-3, 13.596  # ns
n_codes = int(period / code_width)
codes = np.arange(n_codes)
widths = (1 + 0.08 * np.sin(2 * np.pi * codes / 37.0)) * np.exp(-0.04 * codes * code_width)
widths[codes % 16 == 7] = 0.0
widths *= n_codes / widths.sum()

# expected counts: the decay convolved with an 80 ps response, integrated over each code
t = np.linspace(0, period, 200000, endpoint=False)
h = t[1] - t[0]
decay = np.exp(-((t - 3.0) % period) / 4.0)
irf = np.exp(-0.5 * (np.arange(-1200, 1201) * h / 0.08) ** 2)
density = np.convolve(np.concatenate([decay[-1200:], decay, decay[:1200]]), irf / irf.sum(), "valid")
density = 0.99 * density / (density.sum() * h) + 0.01 / period
cdf = np.concatenate([[0.0], np.cumsum(density) * h])
edges = np.concatenate([[0.0], np.cumsum(widths) * code_width])
expected = np.diff(np.interp(edges, np.concatenate([t, [period]]), cdf)) * 3e8
counts = np.random.default_rng(1).poisson(expected).astype(float)

# %%
# Estimate the code widths
# ------------------------
#
# The tail starts well after the instrument response and the pre-pulse window
# ends before the rise. The order of the slow non-linearity is 1: an
# exponential-shaped trend, fitted through the pre-pulse window.

peak = int(np.argmax(counts))
lin = tttrlib.ReferenceDecayLinearization(n_codes, code_width, period)
lin.add_decay(0, counts, peak + 150, n_codes - 5, 5, peak - 150)
lin.set_inl_order(1)
lin.compute()

estimated = np.array(lin.get_widths(0))
covered = np.array(lin.get_covered(0), bool)
print(f"lifetime {lin.get_lifetime():.3f} ns (simulated 4.000 ns)")
print(f"missing codes found: {np.sum(covered & (estimated == 0))} of {np.sum(covered & (widths == 0))}")

uncorrected = tttrlib.ReferenceDecayLinearization(n_codes, code_width, period)
uncorrected.add_decay(0, counts, peak + 150, n_codes - 5, 5, peak - 150)
uncorrected.set_inl_order(0)
uncorrected.compute()
print(f"without the slow term the lifetime absorbs the trend: {uncorrected.get_lifetime():.3f} ns")

# %%
# Compare with the simulated widths
# ---------------------------------

fig, ax = plt.subplots(3, 1, figsize=(8, 8))
ax[0].semilogy(codes, counts, lw=0.5)
ax[0].axvspan(peak + 150, n_codes - 5, alpha=0.1, label="tail window")
ax[0].axvspan(5, peak - 150, alpha=0.1, color="C1", label="pre-pulse window")
ax[0].set_xlabel("TAC code")
ax[0].set_ylabel("counts")
ax[0].legend(loc="upper right")

zoom = slice(1500, 1660)
ax[1].plot(codes[zoom], (widths / widths.mean())[zoom], "o-", ms=3, lw=0.5, color="0.6", label="simulated")
ax[1].plot(codes[zoom], estimated[zoom], ".", ms=4, label="estimated")
ax[1].set_xlabel("TAC code")
ax[1].set_ylabel("code width")
ax[1].legend(loc="lower right")

trend = np.exp(-0.04 * codes * code_width)
inl = np.array(lin.get_inl(0))
ax[2].plot(codes, trend / trend.mean(), lw=3, color="0.8", label="simulated trend")
ax[2].plot(codes, inl / inl.mean(), label="slow part S (estimated)")
ax[2].set_xlabel("TAC code")
ax[2].set_ylabel("relative width")
ax[2].legend(loc="upper right")
plt.tight_layout()
plt.show()

# %%
# The table for the stochastic re-binning
# ---------------------------------------
#
# ``get_ntac_fract`` gives the cumulative widths scaled to the number of
# output channels, the same table a flat-light calibration produces.

ntac_fract = np.array(lin.get_ntac_fract(0, 4096))
print(ntac_fract[:5], ntac_fract[-1])
