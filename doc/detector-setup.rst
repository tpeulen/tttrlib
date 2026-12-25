.. _detector_setup:

Detectors and excitation windows
================================

Almost every single-molecule analysis needs to know which routing channel is which
detector, and which micro times follow which laser pulse. Write this down once, as a
**detector setup**. The burst pipeline, the live analysis and ChiSurf read the same
one, so they count the same photons.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

The setup
---------

A setup is a dictionary (or the JSON file with the same content):

.. code-block:: python

   setup = {
       "detectors": {
           # routing channels: parallel first, then perpendicular
           "green": {"chs": [0, 8]},
           "red": {"chs": [1, 9]},
       },
       "windows": {
           # micro-time channels [start, stop): stop is not part of the window
           "prompt": [0, 2048],
           "delayed": [2048, 4096],
       },
       "tttr_reading": {
           "macro_time_resolution": 13.5,      # ns
           "micro_time_resolution": 3.2959,    # ps
       },
   }

``detectors``
   One entry per detector. ``chs`` lists routing channels: even positions are the
   parallel and odd positions the perpendicular polarisation. ``ch_p`` and ``ch_s``
   name them explicitly. ``micro_time_ranges`` restricts a detector to one or more
   micro-time gates. ``g_factor``, ``l1`` and ``l2`` are its anisotropy corrections.

``windows``
   Excitation windows, for pulsed-interleaved excitation (PIE). For microsecond
   alternation (ALEX) see :doc:`alex-alternation-fold`.

``tttr_reading``
   The clocks of the measurement the channel numbers belong to.

Read it
-------

.. code-block:: python

   import tttrlib

   tttrlib.setup_detectors(setup)              # {'green': [0, 8], 'red': [1, 9]}
   tttrlib.setup_windows(setup)                # {'prompt': [0, 2048], ...}
   tttrlib.setup_micro_time_resolution(setup)  # seconds
   tttrlib.polarization_channels(setup["detectors"]["green"])   # ([0], [8])

   data = tttrlib.TTTR("m000.spc")
   red = data.get_selection_by_channel(tttrlib.setup_detectors(setup)["red"])
   delayed = tttrlib.micro_time_mask(data.micro_times, [setup["windows"]["delayed"]])
   acceptor_excitation = red[delayed[red]]     # photon indices

Windows travel with their channel width
---------------------------------------

A window ``[0, 2048)`` is 6.7 ns long on a card with 3.3 ps channels and 65 ns on one
with 32 ps channels. When you apply windows to another measurement, convert them:

.. code-block:: python

   record = tttrlib.setup_micro_time_windows(setup)
   record["micro_time_resolution_ps"]                       # 3.2959

   other = tttrlib.micro_time_windows_at(record, 16e-12)    # 16 ps channels
   other["windows"]["prompt"]                               # [0, 422]

``micro_time_windows`` builds such a record without a setup, and
``micro_time_windows_setup`` puts one back into a setup.

Half-open or inclusive
----------------------

.. warning::

   Ranges of a setup are **half-open**: ``[0, 2048)`` ends at channel 2047. Some
   classes take **inclusive** ranges, where the last channel counts: ``BurstVariance``,
   ``TwoCDE``, ``BurstFeatureExtractor`` and ``CLSMImage.fill``.

``ranges_to_inclusive`` and ``ranges_from_inclusive`` convert:

.. code-block:: python

   tttrlib.ranges_to_inclusive([[0, 2048]])     # [(0, 2047)]
   tttrlib.ranges_from_inclusive([(0, 2047)])   # [[0, 2048]]

Check it
--------

* Plot the micro-time histogram of each detector with the windows on top. A window
  edge must lie in a gap between two decays, not on a rising edge.
* Count the photons per stream. An empty stream usually means a wrong routing channel:
  compare with ``data.get_used_routing_channels()``.

Functions: :ref:`api_reference_core`.
