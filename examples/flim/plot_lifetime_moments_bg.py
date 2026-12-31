"""
=========================================
Mean lifetime images with much background
=========================================
The mean lifetime of a pixel is the mean arrival time of its photons minus that of
the instrument response (method of moments, Isenberg 1973, Biophysical Journal).
Background photons arrive at any time and shift the mean. In this image of a cell with
eGFP more than a third of the photons are background. Without a correction the lifetime
is wrong by several nanoseconds.
"""
import os
from pathlib import Path
import tttrlib
import numpy as np
import pylab as plt

DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), "."))
folder = DATA_ROOT / 'imaging/zeiss/eGFP_bad_background'
data = tttrlib.TTTR(str(folder / 'eGFP_bad_background.ptu'))
irf = tttrlib.TTTR(str(folder / 'IRF.ptu'))
detector = [0]

#%%
# The background is measured where the fluorescence has decayed, here from 30 to 45 ns.
# It is the same at all times of the laser period, which has 5000 channels of 10 ps.
n_channels = 5000
dt = data.header.micro_time_resolution * 1e9  # ns
time = np.arange(n_channels) * dt


def histogram(tttr):
    micro_times = np.asarray(tttr[tttr.get_selection_by_channel(detector)].micro_times)
    return np.bincount(micro_times, minlength=n_channels)[:n_channels]


decay = histogram(data)
background_level = decay[3000:4500].mean()
print("Background: %.0f %% of the photons" % (100 * background_level * n_channels / decay.sum()))

#%%
# An image of these late photons alone shows where the background is: there is more of it in
# the cell than beside it. So we take the background as a fixed part of the photons of a
# pixel, and measure this part in the cell.
image = tttrlib.CLSMImage(data, channels=detector)
intensity = image.intensity.sum(axis=0)
cell = intensity > np.percentile(intensity, 60)
late = tttrlib.CLSMImage(data, channels=detector, micro_time_ranges=[(3000, 4499)])
late = late.intensity.sum(axis=0)
background = np.ones(n_channels)
background_fraction = late[cell].sum() / 1500 * n_channels / intensity[cell].sum()
print("Late photons per pixel: %.1f in the cell, %.1f outside" % (late[cell].mean(), late[~cell].mean()))
print("Background in the cell: %.0f %% of the photons" % (100 * background_fraction))

#%%
# The file of the instrument response has a weak background as well. We take only the
# photons around the pulse.
irf_photons = irf[irf.get_selection_by_channel(detector)]
irf_times = np.asarray(irf_photons.micro_times)
irf_photons = irf_photons[np.flatnonzero((irf_times > 100) & (irf_times < 600))]

#%%
# The image without and with the correction
parameter = dict(
    tttr_data=data, tttr_irf=irf_photons, minimum_number_of_photons=100, stack_frames=True)
tau_raw = image.get_mean_lifetime(**parameter)[0]
tau = image.get_mean_lifetime(
    background=background, background_fraction=background_fraction, **parameter)[0]

print("Median lifetime in the cell: %.2f ns, with the correction %.2f ns"
      % (np.median(tau_raw[cell]), np.median(tau[cell])))

fig, ax = plt.subplots(nrows=2, ncols=2, figsize=(8, 7))
ax[0, 0].semilogy(time, decay, label="eGFP")
ax[0, 0].semilogy(time, histogram(irf), label="instrument response")
ax[0, 0].axhline(decay[3000:4500].mean(), color="k", ls="--", label="background")
ax[0, 0].set_xlabel("micro time / ns")
ax[0, 0].set_ylabel("photons")
ax[0, 0].legend()
ax[0, 1].imshow(intensity, cmap="cividis")
ax[0, 1].set_title("Photons")
shown = ax[1, 0].imshow(np.ma.masked_where(~cell, tau), cmap="viridis", vmin=1, vmax=4)
ax[1, 0].set_title("Mean lifetime / ns, corrected")
fig.colorbar(shown, ax=ax[1, 0])
bins = np.linspace(0, 14, 141)
ax[1, 1].hist(tau_raw[cell], bins=bins, alpha=0.6, label="without correction")
ax[1, 1].hist(tau[cell], bins=bins, alpha=0.6, label="with correction")
ax[1, 1].set_xlabel("mean lifetime / ns")
ax[1, 1].set_ylabel("pixels")
ax[1, 1].legend()
fig.tight_layout()
plt.show()

#%%
# The background shifts the mean strongly, so the lifetimes of single pixels scatter by
# more than a nanosecond. At the edge of the cell the background is a smaller part of the
# photons, 32 % instead of 36 %, and the lifetime comes out too low there. The eGFP itself
# has 2.6 ns everywhere. For such data a fit of the decay is the better choice, see
# :ref:`sphx_glr_auto_examples_flim_plot_mle_lifetime.py`.
# Leave ``background_fraction`` out if every pixel has the same number of background photons,
# and give this number per channel as ``background``.
