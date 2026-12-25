"""
=====================================
Lifetime and anisotropy of all pixels
=====================================

The pixels of a confocal image hold few photons. A maximum-likelihood fit of the
parallel and the perpendicular decay together (``fit23``) gives a lifetime without
bias from about a hundred photons on. ``tttrlib.fit_image`` fits all pixels in C++.
"""

# %%
import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import tttrlib

DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), "."))

# %%
# The image and the instrument response (a mirror in the same microscope). Channel 1 is
# the parallel detector, channel 0 the perpendicular one.
data = tttrlib.TTTR(str(DATA_ROOT / 'imaging/pq/ht3/crn_clv_img.ht3'))
mirror = tttrlib.TTTR(str(DATA_ROOT / 'imaging/pq/ht3/crn_clv_mirror.ht3'))
channels = [1], [0]

# %%
# Micro-time bins of 128 ps are fine enough for lifetimes of nanoseconds. The header knows
# the time between two laser pulses; only the bins of one period are used.
binning = 128
bin_width = data.header.micro_time_resolution * 1e9 * binning       # ns
period = data.header.macro_time_resolution * 1e9                    # ns
n_bins = int(np.ceil(period / bin_width))

# %%
# One decay per pixel and detector, all frames added. A pixel counts in 8 bit here, so
# check the largest value: more than 255 photons in one bin would overflow.
decays = []
for ch in channels:
    image = tttrlib.CLSMImage(data, channels=ch, fill=True)
    decay = image.get_fluorescence_decay(
        tttr_data=data, micro_time_coarsening=binning, stack_frames=True)
    print("largest count of a bin:", decay.max())
    decays.append(decay[0, ..., :n_bins])
cube = np.concatenate(decays, axis=-1).astype(float)     # (lines, pixels, parallel | perpendicular)

# %%
# The response of each detector has the area 1, so that the G factor alone holds the
# sensitivity of the detectors.
irf = []
for ch in channels:
    h = mirror[mirror.get_selection_by_channel(ch)].get_microtime_histogram(binning)[0]
    h = np.clip(h[:n_bins] - np.median(h[100:n_bins]), 0, None)
    irf.append(h / h.sum())
irf = np.concatenate(irf)

# %%
# Late in the period, long after the pulse, only the constant background is left. It
# reaches both detectors unpolarised: its ratio is an estimate of G (sensitivity of the
# parallel over the perpendicular detector). Calibrate G with a dye that rotates fast when
# you need the anisotropy itself.
total = cube.sum(axis=(0, 1)).reshape(2, n_bins)
level = np.median(total[:, 180:], axis=1)
g_factor = level[0] / level[1]
background = np.repeat(level, n_bins) / (level.sum() * n_bins)       # sums to 1
background_fraction = level.sum() * n_bins / total.sum()
print(f"G = {g_factor:.2f}, background {100 * background_fraction:.0f} %")

# %%
# The model holds the instrument: bin width, laser period, G factor, and the two mixing
# factors of the objective. The start values are lifetime, scatter fraction, fundamental
# anisotropy and rotational correlation time; ``-1`` holds a parameter.
setup = tttrlib.setup_vector(
    'fit23', dt=bin_width, period=period, g_factor=g_factor, l1=0.05, l2=0.05,
    convolution_stop=-1)
fit23 = tttrlib.DecayFit2('fit23', setup, irf.tolist())

problem = tttrlib.DecayFitProblem(2, n_bins, bin_width)
problem.irf = tttrlib.VectorDouble(irf.tolist())
problem.background = tttrlib.VectorDouble(background.tolist())

start = [2.0, background_fraction, 0.38, 1.0]
constraints = tttrlib.DecayFitConstraints(tttrlib.VectorInt32([0, 0, -1, 0]))

result = tttrlib.fit_image(fit23, problem, cube, start, constraints, min_counts=100)
tau = result["parameters"][..., 0]
names = tttrlib.decay_fit_result_names("fit23")
r = result["results"][..., names.index("r_experimental")]
print(f"{result['valid'].sum()} pixels fitted, median lifetime {np.nanmedian(tau):.2f} ns, "
      f"anisotropy {np.nanmedian(r):.2f}")

# %%
# Pixels with fewer photons are ``nan``, not a number from noise.
fig, ax = plt.subplots(ncols=3, figsize=(13, 4))
ax[0].set_title("photons")
fig.colorbar(ax[0].imshow(result["intensity"], cmap="gray", vmax=1000), ax=ax[0])
ax[1].set_title("lifetime (ns)")
fig.colorbar(ax[1].imshow(tau, vmin=1, vmax=3), ax=ax[1])
ax[2].hist2d(tau[result["valid"]], r[result["valid"]], bins=60, range=((1, 3.5), (-0.2, 0.4)))
ax[2].set_xlabel("lifetime (ns)")
ax[2].set_ylabel("anisotropy")
plt.tight_layout()
plt.show()

# %%
# Look at the fit of one bright pixel before you trust the image.
y, x = np.unravel_index(np.argmax(result["intensity"]), result["intensity"].shape)
problem.data = tttrlib.VectorDouble(cube[y, x].tolist())
single = fit23.fit(start, constraints, problem)

fig, ax = plt.subplots()
ax.step(np.arange(2 * n_bins) * bin_width, cube[y, x], where="mid", label="pixel (%d, %d)" % (y, x))
ax.plot(np.arange(2 * n_bins) * bin_width, list(problem.model), label="fit23")
ax.axvline(n_bins * bin_width, color="gray", lw=0.8)
ax.set_yscale("log")
ax.set_ylim(bottom=0.5)
ax.set_xlabel("time (ns), parallel | perpendicular")
ax.set_ylabel("photons")
ax.set_title(f"lifetime {single.parameters[0]:.2f} ns, 2I* {single.objective:.2f}")
ax.legend()
plt.show()
