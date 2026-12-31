"""
=======================
Working with TTTR files
=======================

To open TTTR files import the ``tttrlib`` library.

"""
import os
from pathlib import Path
import tttrlib

# Use TTTRLIB_DATA if set, otherwise fall back to repository layout
DATA_ROOT = Path(os.environ.get("TTTRLIB_DATA") or next(
    (p / "tttr-data" for p in Path(__file__).resolve().parents
     if (p / "tttr-data").is_dir()), ".")).resolve()

data = tttrlib.TTTR(str(DATA_ROOT / 'bh/bh_spc132.spc'), 'SPC-130')

#%%
# TTTR attributes
# ===============
# For convenience, tttrlib provides a unified way of accessing the TTTR data
# independently of the vendor data format via the class :class:`TTTR`. In memory
# the TTTR data are handled by tttrlib in :class:`TTTR` objects as follows:
#
#     1. Macro time - 64 bit unsigned integer
#     2. Micro time - 16 bit unsigned integer
#     3. Channel number - 8 bit signed integer
#     4. Event type - 8 bit signed integer
#     5. TTTR Header data - dedicated class
#
# TTTR files are handled by creating :class:`TTTR` objects that contain the TTTR
# data of the files. The data contained in the files can be accessed by the methods
# provided by the TTTR class. Opening and accessing the information contained in
# TTTR files is demonstrated by the Python code examples shown below. A TTTR object
# provides getter methods to access the data contained in the associated file.

macro_time = data.get_macro_times()
micro_time = data.get_micro_times()
channel = data.get_routing_channel()
event_type = data.get_event_type()
header = data.get_header()

#%%
# In Python, the getter methods for the macro time, micro time, the channel, and the
# event type return `NumPy <http://www.numpy.org/>`_ arrays. The returned header is
# of the type :class:`TTTRHeader`.
#
# Alternatively, the data can be accesses by corresponding the (write-only) attributes.

macro_time = data.macro_times
micro_time = data.micro_times
channel = data.routing_channels
event_type = data.event_types
header = data.header

#%%
# For a more detailed description on the meaning of these attributes see :ref:`tttr-attributes`.
# A detailed description on the meta data in :class:`TTTRHeader` is given in :ref:`sphx_glr_auto_examples_tttr_plot_tttr_header.py`.
#
# .. _tttr-attributes:
#
# .. table:: Description of the most important TTTR object attributes
#     :widths: auto
#
#     +----------------+----------------------------------------------------------------------------------+
#     | Name           | Description                                                                      |
#     +================+==================================================================================+
#     |Macro time      | Number of macro time clock cycles since the start of the recording               |
#     +----------------+----------------------------------------------------------------------------------+
#     |Micro time      | Number of micro time channels since last macro time (unused in PicoQuant T2 mode)|
#     +----------------+----------------------------------------------------------------------------------+
#     |Channel number  | Channel number (an identifier) of the event                                      |
#     +----------------+----------------------------------------------------------------------------------+
#     |Event type      | Type of the event                                                                |
#     +----------------+----------------------------------------------------------------------------------+
#     |Header          | Contains meta data of TTTR objects                                               |
#     +----------------+----------------------------------------------------------------------------------+
#
# Some manufactures inject special markers that relate to "events" into the TTTR
# stream. Some manufacturers use the same routing channel numbers for markers and
# for photon detection channels. To distinguish photons from markers, ``TTTR``
# objects present for every event an additional event type specifier. The event
# types stored in TTTR objects help to distinguish such events from normal photon
# events. Currently the following events are considered.
#
# .. _event-types:
#
# .. table:: Table of event type identifiers
#     :widths: auto
#
#     +--------------------------+-------------------------+
#     | Event type               | Event type number       |
#     +==========================+=========================+
#     |Photon event              |0                        |
#     +--------------------------+-------------------------+
#     |Special event             |1                        |
#     +--------------------------+-------------------------+
#
# Overflow events that are used in some file formats are implicitly considered
# when reading the files. The precise type of a special event depends often on
# channel number associated to the event. A use case for the decoding of imaging
# data is in :doc:`/clsm-flim-guide`.
#
# .. note::
#     The units of the macro time and the micro time *depend* on the specific
#     instrument settings.
#
#
#
# Some records contain no event but, for instance, the number of overflows since the last record. A file
# can therefore have more records than the ``TTTR`` object has events.

import matplotlib.pyplot as plt
import numpy as np

#%%
# The four arrays of the first 200 events:

fig, axes = plt.subplots(4, 1, figsize=(7, 6), sharex=True)
for ax, values, name in zip(axes, (macro_time, micro_time, channel, event_type),
                            ("macro time", "micro time", "channel", "event type")):
    ax.plot(np.arange(200), values[:200], ".", ms=4)
    ax.set_ylabel(name)
axes[-1].set_xlabel("event")
fig.align_ylabels(axes)
fig.tight_layout()
plt.show()
