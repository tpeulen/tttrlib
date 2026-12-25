.. _tttr_core_guide:

Photon streams: read, select, join, write
=========================================

``TTTR`` holds a photon stream the way the instrument recorded it: macro times, micro
times, routing channels and event types, and the header of the file. Every analysis
starts from it.

.. snippet-setup

   example_data("pq/ptu/pq_ptu_hh_t3.ptu", "measurement.ptu")
   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")
   example_data("bh/bh_spc132_sm_dna/m001.spc", "m001.spc")

Read
----

.. code-block:: python

   import numpy as np
   import tttrlib

   tttr = tttrlib.TTTR("measurement.ptu")

The format is recognised from the content of the file, Becker & Hickl ``.spc`` files
included. Name it only when the recognition fails, for example
``tttrlib.TTTR("m000.spc", "SPC-130")``. :doc:`file-formats` lists all formats and what
each of them can store.

A stream can also come from arrays:

.. code-block:: python

   simulated = tttrlib.TTTR(
       np.array([10, 25, 31], dtype=np.uint64),    # macro times
       np.array([100, 80, 300], dtype=np.uint16),  # micro times
       np.array([0, 1, 0], dtype=np.int8),         # routing channels
       np.zeros(3, dtype=np.int8),                 # event types: 0 is a photon
   )

Units
-----

Times are stored as integers. The header has their units, always in seconds:

.. code-block:: python

   tttr.header.macro_time_resolution                # seconds per macro-time tick
   tttr.header.micro_time_resolution                # seconds per micro-time channel
   seconds = tttr.macro_times * tttr.header.macro_time_resolution

   tttr.header.json                                 # all tags of the file, as JSON

Select
------

A **selection** is an array of photon indices. A **range** is a pair of start and stop
index. Detector channels give selections, bursts and time windows give ranges.

.. code-block:: python

   # detectors
   donor = tttr[tttr.get_selection_by_channel([0])]

   # micro times
   mask = tttrlib.TTTRMask(tttr)
   mask.select_microtime_ranges(tttr, [(100, 900)])
   indices = mask.get_indices(selected=True)

   # windows of at least 1 ms with 30 photons or more: start and stop, stop excluded
   windows = tttr.get_time_window_ranges(1.0e-3, 30).reshape(-1, 2)
   start, stop = windows[0]
   first_window = tttr[start:stop]

.. warning::

   Not all ranges end the same way. Time windows exclude the stop photon; bursts of
   ``burst_search`` **include** the last photon: ``tttr[first:last + 1]``.

A ``TTTRMask`` combines criteria and can be stored as JSON (``mask.to_json()``).
``get_selection_by_count_rate`` selects by the local count rate.

Join
----

.. code-block:: python

   parts = ["m000.spc", "m001.spc"]                 # in the order of the measurement
   data = tttrlib.TTTR(parts[0])
   for part in parts[1:]:
       data.append(tttrlib.TTTR(part))

``append`` moves the macro times of the second stream behind the first, so time goes on
without a jump back. Pass ``shift_macro_time=False`` to keep them as they are. ``a + b``
does the same and returns a new stream.

.. note::

   Sort file names yourself. ``glob`` returns them in any order.

Histograms
----------

.. code-block:: python

   counts, time_axis = donor.get_microtime_histogram(8)     # 8 channels per bin

Write and convert
-----------------

.. code-block:: python

   donor.write("donor.ptu")                         # the format follows the file name
   data.write("all.ptu")                            # Becker & Hickl to PicoQuant

What the target cannot store is lost: a photon count beyond its macro-time range is
handled by overflow records, but micro times with more channels than the format has, or
instrument tags of another vendor, are not. The table in :doc:`file-formats` shows what
survives. Read the new file and compare before you delete the old one.

If something looks wrong
------------------------

No photons in a selection
   ``tttr.get_used_routing_channels()`` lists the channels that occur.

Times are off by a constant factor
   A counter was read as a time. Multiply by the resolution of the header.

An unknown file type
   Pass the type by name. ``tttrlib.TTTR.get_supported_container_names()`` lists them.

Examples
--------

* :doc:`auto_examples/beginner/index`
* :doc:`auto_examples/tttr/index`

Functions: :ref:`api_reference_core`.
