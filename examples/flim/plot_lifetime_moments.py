"""
====================
Mean lifetime images
====================
Compute the mean lifetime in a pixel using the method of moments
(Irvin Isenberg, 1973, Biophysical journal).
"""
import os
from pathlib import Path
import tttrlib
import numpy as np
import pylab as plt

DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), "."))
filename = str(DATA_ROOT / 'imaging/pq/ht3/crn_clv_img.ht3')
filename_irf = str(DATA_ROOT / 'imaging/pq/ht3/crn_clv_mirror.ht3')
# two detectors for each colour
channels_green = [0, 1]
channels_red = [4, 5]

data = tttrlib.TTTR(filename)
irf = tttrlib.TTTR(filename_irf)

#%%
# Create a new CLSM Image. This image will be used as a template for the green and red image.
# This avoids passing through the TTTR screen multiple times. The frame line, and pixel locations
# will be copied for the green and red image from this template.
clsm_template = tttrlib.CLSMImage(data)
clsm_green = tttrlib.CLSMImage(
    source=clsm_template,
    channels=channels_green
)
clsm_red = tttrlib.CLSMImage(
    source=clsm_template,
    channels=channels_red
)

mean_tau_green = clsm_green.get_mean_lifetime(
    tttr_irf=irf[irf.get_selection_by_channel(channels_green)],
    tttr_data=data,
    minimum_number_of_photons=20,
    stack_frames=True
)

green = clsm_green.intensity.sum(axis=0)
red = clsm_red.intensity.sum(axis=0)

mask = (green < 20) + (red < 20)
masked_green = np.ma.masked_where(mask, green)
masked_red = np.ma.masked_where(mask, red)
masked_tau = np.ma.masked_where(mask, mean_tau_green.mean(axis=0))
lg_sg_sr = np.ma.log(masked_green / masked_red)

fig, ax = plt.subplots(nrows=2, ncols=2, figsize=(8, 7))
ax[0, 0].set_title('Green intensity')
ax[0, 1].set_title('Red intensity')
ax[1, 0].set_title('Mean green fl. lifetime')
ax[1, 1].set_title('Pixel histogram')
ax[1, 1].set_xlabel('tauG / ns')
ax[1, 1].set_ylabel('log(Sg/Sr)')
ax[0, 0].imshow(green, cmap='cividis')
ax[0, 1].imshow(red, cmap='inferno')
shown = ax[1, 0].imshow(masked_tau, cmap='Spectral', vmin=0, vmax=4)
fig.colorbar(shown, ax=ax[1, 0], label='ns')
ax[1, 1].hist2d(
    x=masked_tau.compressed(),
    y=lg_sg_sr.compressed(),
    range=((0.001, 4), (-1, 3)),
    bins=41
)
plt.show()

