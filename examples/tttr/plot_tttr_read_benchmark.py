"""
=======================
Time to read TTTR files
=======================

Reads files of several formats with ``tttrlib`` and, where the package is installed and
can read the format, with ``phconvert``. The time is given per megabyte, so that files of
different size can be compared. The first read of a file also measures the disk; every
file is therefore read once before the clock starts.
"""
import os
import timeit
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

import tttrlib

try:
    from phconvert import pqreader
except ImportError:
    pqreader = None

DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), ".")).resolve()

# Name, file, container type, reader of phconvert. phconvert needs the .set file of a
# Becker & Hickl measurement, which these two test files do not have.
FILES = [
    ("SPC-132", "bh/bh_spc132.spc", "SPC-130", None),
    ("SPC-630, 256 channels", "bh/bh_spc630_256.spc", "SPC-600_256", None),
    ("HT3", "imaging/pq/ht3/pq_ht3_clsm.ht3", "HT3", "load_ht3"),
    ("PTU", "pq/ptu/pq_ptu_hh_t3.ptu", "PTU", "load_ptu"),
]

# %%
# ``timeit.repeat`` gives several times; the smallest is the one least disturbed by other
# programs.
names, own, other = [], [], []
for name, relative, container, reader in FILES:
    path = str(DATA_ROOT / relative)
    megabytes = os.path.getsize(path) / 1e6
    tttrlib.TTTR(path, container)

    seconds = min(timeit.repeat(lambda: tttrlib.TTTR(path, container), number=1, repeat=3))
    own.append(1e3 * seconds / megabytes)
    if pqreader is not None and reader is not None:
        load = getattr(pqreader, reader)
        seconds = min(timeit.repeat(lambda: load(path), number=1, repeat=2))
        other.append(1e3 * seconds / megabytes)
    else:
        other.append(np.nan)
    names.append(name)
    print(f"{name:24s} {megabytes:7.1f} MB   tttrlib {own[-1]:6.2f} ms/MB   "
          f"phconvert {other[-1]:6.2f} ms/MB")

# %%
y = np.arange(len(names))
fig, ax = plt.subplots(figsize=(7, 3.2), layout="constrained")
ax.barh(y - 0.2, own, 0.4, label="tttrlib")
ax.barh(y + 0.2, other, 0.4, label="phconvert")
ax.set_yticks(y, names)
ax.invert_yaxis()
ax.set_xscale("log")
ax.set_xlabel("time to read (ms per MB)")
ax.legend()
plt.show()
