.. _getting_started_detailed:

Getting started
===============

This page goes from a file to a decay, a correlation curve, a list of bursts and
an image. You need to know what a photon stream is, but nothing about tttrlib.
To install it, see :doc:`install`.

Example data
------------

The snippets below use two files of the
`example data <https://www.peulen.xyz/downloads/tttr-data/>`__. Any file of your
own does as well.

.. code-block:: bash

   curl -o measurement.ptu https://www.peulen.xyz/downloads/tttr-data/pq/ptu/pq_ptu_hh_t3.ptu
   curl -o image.ptu https://www.peulen.xyz/downloads/tttr-data/imaging/leica/sp8/da/G-28_C-28_S1_6_1.ptu

The gallery reads all its files from one folder. To run it on your computer,
download the folder (about 1.5 GB) and tell the examples where it is:

.. code-block:: bash

   wget -r -np -nH --cut-dirs=1 -R 'index.html*' https://www.peulen.xyz/downloads/tttr-data/
   export TTTRLIB_DATA=$PWD/tttr-data

.. snippet-setup

   example_data("pq/ptu/pq_ptu_hh_t3.ptu", "measurement.ptu")
   example_data("imaging/leica/sp8/da/G-28_C-28_S1_6_1.ptu", "image.ptu")

Read a file
-----------

.. code-block:: python

   import tttrlib

   data = tttrlib.TTTR("measurement.ptu")

   len(data)                      # number of events
   data.get_used_routing_channels()
   data.acquisition_time          # seconds
   data.header.json               # everything the file says about the measurement

The format is recognised from the content and the name of the file. If that
fails, name it: ``tttrlib.TTTR("measurement.ptu", "PTU")``. The names are in
``tttrlib.TTTR.get_supported_container_names()``, the formats in
:doc:`file-formats`.

A photon has four numbers, and each is a NumPy array over all events:

.. code-block:: python

   data.macro_times        # time since the start, in clock ticks
   data.micro_times        # delay after the laser pulse, in TAC channels
   data.routing_channels   # which detector
   data.event_types        # photon (0) or marker

   seconds = data.macro_times * data.header.macro_time_resolution
   nanoseconds = data.micro_times * data.header.micro_time_resolution * 1e9

.. important::

   Resolutions in the header are always in **seconds**, for every file format.

Select photons
--------------

A selection is an array of indices. Indexing with it gives a new ``TTTR``.

.. code-block:: python

   green = data[data.get_selection_by_channel([0])]
   first_million = data[:1_000_000]

More ways to select (time windows, count rates, masks) are in :doc:`tttr-core`.

Decay histogram
---------------

.. code-block:: python

   counts, time_axis = green.get_microtime_histogram(8)   # 8 TAC channels per bin

Fit it as described in :doc:`fit-guide`.

Correlation curve
-----------------

.. code-block:: python

   correlator = tttrlib.Correlator(channels=([0], [2]), tttr=data)
   tau = correlator.x_axis            # seconds
   g = correlator.correlation

Bursts
------

.. code-block:: python

   # at least L photons; m consecutive photons within T seconds
   bursts = data.burst_search(L=30, m=10, T=1e-3).reshape(-1, 2)
   first, last = bursts[0]            # photon indices, both inclusive

For tables of burst properties see :doc:`burst-pipeline`.

Image
-----

.. code-block:: python

   image_data = tttrlib.TTTR("image.ptu")
   image = tttrlib.CLSMImage(image_data, channels=image_data.get_used_routing_channels())
   image.intensity.shape              # (frames, lines, pixels)

The scan geometry comes from the header of the file. Lifetime images, phasors and
files without such a header are in :doc:`clsm-flim-guide`.

Save
----

.. code-block:: python

   green.write("green.ptu")                       # photons
   store = tttrlib.DataStore("decay")             # a table
   store.add("time", time_axis)
   store.add("counts", counts)
   tttrlib.write_store("decay.pto", store)

Tables, CSV and HDF5: :doc:`saving-tables`.

Where to go next
----------------

* :doc:`workflows`: from the question you have to the guide that answers it.
* :doc:`auto_examples/index`: complete scripts with figures.
* :doc:`reference/index`: every class and function.
* :doc:`troubleshooting`: a file does not load or a result is empty.
