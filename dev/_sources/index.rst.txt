.. _overview:

tttrlib
#######

Fast analysis of time-tagged time-resolved (TTTR) photon data. Free software under the
:doc:`MIT license <license>`.

tttrlib reads photon streams from PicoQuant, Becker & Hickl, Photon-HDF5 and other
files (:doc:`file-formats`) through one interface, analyses them, and writes them
back. The algorithms are C++ and run from **Python, R, Java and JavaScript** and
in an **ImageJ/Fiji plugin**.

.. code-block:: bash

   pip install tttrlib

.. list-table::
   :widths: 40 60
   :header-rows: 0

   * - Install it
     - :doc:`install`
   * - First file, first decay, first image
     - :doc:`getting-started`
   * - Find the guide for your question
     - :doc:`workflows`
   * - Complete scripts with figures
     - :doc:`auto_examples/index`
   * - Look up a class or function
     - :doc:`reference/index`
   * - Come from version 0.26
     - :doc:`whats_new/v0.27.0`
   * - Report a problem
     - `GitHub issues <https://github.com/Fluorescence-Tools/tttrlib/issues>`__
   * - Cite tttrlib
     - `Bioinformatics 41, btaf025 (2025) <https://doi.org/10.1093/bioinformatics/btaf025>`__
   * - License
     - :doc:`MIT <license>`

What it does
------------

* Files: read, write and convert TTTR data; stream it to disk while it is measured.
* Selections by detector, time, micro time, count rate and burst.
* Decays: histograms, reconvolution fits by maximum likelihood, phasors, pattern fits.
* FCS and FCCS, filtered FCS, two-dimensional lifetime correlation, PCH and FIDA.
* Single molecules: burst searches, burst tables, accurate FRET, PDA, burst variance,
  2CDE, photon-by-photon hidden Markov models.
* Images: CLSM and FLIM, image scanning microscopy, super-resolution, localization.
* Live analysis of a running measurement.
* Simulation of photon streams.

.. toctree::
   :hidden:
   :maxdepth: 2

   install
   getting-started
   user_guide
   auto_examples/index
   reference/index
   languages
   whats_new
   about
