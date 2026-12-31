"""
================================
TTTR writing / Transcode
================================

Save the content of a PTU file in an SPC file

"""
#%%
import os
from pathlib import Path
import tempfile
import tttrlib
import numpy as np
import pylab as plt

#%%
# Use TTTRLIB_DATA if set, otherwise fall back to repository layout
DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), ".")).resolve()
filename_ptu = str(DATA_ROOT / 'pq/ptu/pq_ptu_hh_t3.ptu')
tttr_ptu = tttrlib.TTTR(filename_ptu)

# Note: SPC has limited header support.
filename_spc_1 = str(Path(tempfile.mkdtemp()) / "conv1.spc")
tttr_ptu.write(filename_spc_1)
tttr_spc = tttrlib.TTTR(filename_spc_1, "SPC-130")
print(f"{len(tttr_ptu)} events in the PTU file, {len(tttr_spc)} in the SPC file")

#%%
# The SPC file has 12 bits for the micro time, the PTU file more. Compare the decays.
fig, ax = plt.subplots(figsize=(6.5, 3.8))
for tttr, label in ((tttr_ptu, "PTU"), (tttr_spc, "SPC")):
    photons = tttr.micro_times[tttr.event_types == 0]
    decay = np.bincount(photons)
    ax.semilogy(np.arange(decay.size), np.maximum(decay, 0.5), lw=0.8, label=label)
ax.set_xlabel("micro time channel")
ax.set_ylabel("photons")
ax.legend()
fig.tight_layout()
plt.show()
