"""
===========
TTTR-Header
===========

A file carries more than photons: the clock, the instrument settings, and for some formats
any number of named tags. :class:`tttrlib.TTTRHeader` reads and edits them. Which formats
have which entries is on the pages in :doc:`/file-formats`.

Accessing header data
=====================
A ``TTTR`` object has the attribute ``header``, a :class:`tttrlib.TTTRHeader`.
"""

import os
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import tttrlib

# Use TTTRLIB_DATA if set, otherwise fall back to repository layout
DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), ".")).resolve()

data = tttrlib.TTTR(str(DATA_ROOT / 'bh/bh_spc132.spc'), 'SPC-130')
# the header can be accesses by the method get_header or as an property
header = data.header


#%%
# The most important attributes of the header are the :py:attr:`micro_time_resolution`
# and :py:attr:`macro_time_resolution`. Becker&Hickl Spc132 files files contain
# only a limited amount of information in the first record (32 bit).
#
# PicoQuant PTU and HT3 files provide more extensive information in their header
# that can be accessed via the :py:attr:`json` attribute of a header object. The
# :py:attr:`json` attribute of a header object is a JSON string. Setting the :py:attr:`json`
# attribute modifies the header / meta data of a TTTR object.

import json
data = tttrlib.TTTR(str(DATA_ROOT / 'pq/ptu/pq_ptu_hh_t3.ptu'), 'PTU')

#%%
# the header can be accesses by the method get_header or as a property

header = data.header
header_json = header.json
header_dict = json.loads(header_json)
print(header_dict)

#%%
# Time calibration data
# =====================
# Essential for the analysis of TTTR data is the time calibration (time resolution)
# of the macro and the micro times in addition to the number of possible micro time
# channels. In many functions the micro and macro time calibration are transparently
# handled, meaning there is no need to worry. The ``macro_time`` and the
# ``micro_time`` TTTR attributes correspond the to raw uncalibrated data.
#
# The macro and micro time resolution is accessed as follows.

macro_time_resolution = data.header.macro_time_resolution
micro_time_resolution = data.header.micro_time_resolution

#%%
# The number of micro time channels can be accessed as displayed below.
# The header can be accesses by the method get_header or as an property.

header = data.get_header()
macro_time_resolution = data.header.macro_time_resolution
# macro_time_resolution = 12.5 ns
micro_time_resolution = data.header.micro_time_resolution
# micro_time_resolution = 4 ps
data.header.number_of_micro_time_channels
# will return 8129
data.get_number_of_micro_time_channels()
# will return 3125


#%%
# Note, the effective number of micro time channels, i.e., the number of micro time
# channels can be smaller than the actual number of micro time channels. For
# instance at a micro time channel resolution of 4 ps and macro time resolution
# of 12.5 ns effectively only 3125 micro time channels will be filled with
# photons.
#
# Creating and writing TTTRHeader
# ===============================
# Each TTTR object has an attribute that is an instance of the TTTRHeader class.
# This instance makes the meta-data contained in the TTTR file accessible.
# TTTRHeader objects can also be created independently of TTTR objects.

header = tttrlib.TTTRHeader()


#%%
# Modifying meta-data
# ===================
# The data containted in a TTTRHeader instance can be accesses as JSON string. The
# `JSON <https://www.json.org>`_ string.

header = tttrlib.TTTRHeader()

#%%
# The JSON string must contain a ``tags`` list. The ``tags`` list is a list of dictionarys
# in which each dictionary corresponds to a meta-data field in the header. For instance,

print(header.json) # '{\n "tags": []\n}'

#%%
# Using the calibration
# =====================
# With the resolution of the micro time, the decay gets a time axis in nanoseconds.

photons = data.micro_times[data.event_types == 0]
decay = np.bincount(photons)
time_ns = np.arange(decay.size) * micro_time_resolution * 1e9

fig, ax = plt.subplots(figsize=(6.5, 3.8))
ax.semilogy(time_ns, np.maximum(decay, 0.5), lw=0.8)
ax.set_xlabel("micro time (ns)")
ax.set_ylabel("photons")
fig.tight_layout()
plt.show()
