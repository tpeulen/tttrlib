.. _live_analysis:

Analysis during the measurement
===============================

The streaming classes take photons in chunks and always have a current result. They
give the same numbers as the analysis of the finished file, for any chunk size, so you
can stop a measurement when the live result is good enough.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

A photon source
---------------

An acquisition delivers arrays of macro times, micro times and channels. Here a file
plays that role:

.. code-block:: python

   import numpy as np
   import tttrlib

   data = tttrlib.TTTR("m000.spc")

   def chunks(size=5000):
       for i in range(0, len(data), size):
           yield (data.macro_times[i:i + size],
                  data.micro_times[i:i + size],
                  data.routing_channels[i:i + size])

Bursts, live
------------

``StreamingBurstAnalyzer`` needs a detector setup (:doc:`detector-setup`) and a preset
for the kind of experiment:

.. code-block:: python

   setup = {
       "detectors": {"green": {"chs": [0, 8]}, "red": {"chs": [1, 9]}},
       "windows": {"prompt": [0, 2048], "delayed": [2048, 4096]},
       "tttr_reading": {"macro_time_resolution": 13.5,      # ns
                        "micro_time_resolution": 3.2959},   # ps
   }
   live = tttrlib.StreamingBurstAnalyzer.from_setup(
       setup, preset="pie",
       min_photons=30, window_photons=10, window_time=5e-4,
       trace=(1e-3, 2000),                                  # 1 ms bins, the last 2000
   )

   for macro, micro, channel in chunks():
       live.push_np(macro, micro, channel)
       view = live.snapshot()        # histograms, count rates, background, trace

   live.flush()                      # the measurement ends: close the last burst
   table = live.table()              # {column: NumPy array}, one row per burst
   table["Proximity Ratio"], table["Stoichiometry"]

.. list-table:: Presets
   :header-rows: 1
   :widths: 24 76

   * - Preset
     - What it computes
   * - ``single_color``
     - photons and duration of every burst
   * - ``two_color``
     - proximity ratio, without alternation
   * - ``pie``
     - proximity ratio and stoichiometry from micro-time windows
   * - ``alex``
     - the same from the alternation period (``alex_period`` in seconds)
   * - ``mfd``
     - anisotropy per colour, from the detectors VV and VH
   * - ``three_color_pie``
     - three proximity ratios and two stoichiometries

With ``factors={"gamma": ..., "beta": ..., "alpha": ..., "delta": ...}`` the presets
``pie`` and ``alex`` add the corrected FRET efficiency and stoichiometry
(:doc:`accurate-fret`). ``photon_mle`` adds a lifetime fit of every burst; it needs a
measured response function (:doc:`burst-pipeline`).

The search is a sliding window by default. ``search="maxtree"``, ``"bayesian_blocks"``
or ``"cusum_sprt"`` runs another one on blocks of the stream. A burst then appears up to
0.75 s after it was measured (``block=(0.5, 0.25)``).

A display does not have to redraw after every chunk: ``live.revision()`` changes only
when the result does.

Correlation, trace and decay
----------------------------

.. code-block:: python

   macro_resolution = data.header.macro_time_resolution          # seconds

   fcs = tttrlib.StreamingCorrelator(16, 25, macro_resolution)   # bins, cascades, clock
   trace = tttrlib.StreamingIntensityTrace(1e-3, macro_resolution)
   trace.set_max_bins(1000)                                      # keep the last second
   decay = tttrlib.StreamingDecayHistogram(4096, 1)

   for macro, micro, channel in chunks():
       fcs.push_np(macro)
       trace.push_np(macro)
       decay.push_np(micro)

   fcs.flush()
   lag, g = fcs.x_axis, fcs.correlation_normalized
   seconds, counts = trace.x, trace.y
   histogram = decay.histogram[0]

``StreamingPhasor`` does the same for the phasor and ``StreamingCLSMImage`` for images:
the frame being scanned, or the sum of the finished ones.

``StreamingCorrelator`` needs the photons in the order of their macro times. A chunk with a
photon older than the one before it raises an error, and nothing of this chunk is added.
``StreamingPhasor`` and ``StreamingDecayHistogram`` ignore photons with a micro time beyond
their axis; ``count()`` and ``total_count()`` say how many they hold.

.. note::

   Always push arrays. One call per photon costs about a microsecond in Python, which is
   too slow for a bright sample.

Record and analyse in one pass
------------------------------

``PhotonStreamHub`` gives every photon to several consumers. The file writer is one of
them, so nothing has to be read back:

.. code-block:: python

   class PhotonCounter(tttrlib.PhotonSink):
       """Your own consumer: a class with a submit method."""

       def __init__(self):
           super().__init__()
           self.n = 0

       def submit(self, macro, micro, channel, event_type, n):
           self.n += int((event_type == 0).sum())     # copy what you want to keep
           return True

       def sink_name(self):
           return "photon counter"

   hub = tttrlib.PhotonStreamHub()

   spc130 = 2                                          # the container type of the file
   writer = tttrlib.RecordStreamWriter(spc130)
   writer.create("run.spc", data.header, "run")
   writer.set_auto_checkpoint(100_000)                 # events a crash may cost
   hub.add_sink(writer)
   counter = PhotonCounter()
   hub.add_sink(counter)

   hub.set_header(data.header)
   for i in range(0, len(data), 5000):
       s = slice(i, i + 5000)
       ok = hub.submit_events(data.macro_times[s], data.micro_times[s],
                              data.routing_channels[s], data.event_types[s])
       if not ok:
           print(hub.error(), list(hub.failed_sinks()))
   hub.flush()
   writer.close()

   len(tttrlib.TTTR("run.spc")) == len(data)           # True

A consumer that fails does not stop the others; the hub tells you which one it was. A
slow consumer slows the source down. Photons are never dropped without notice.

:doc:`auto_examples/streaming/index` has complete scripts, also for files that grow
while they are written.

Functions: :ref:`api_reference_streaming`.
