.. _troubleshooting:

Troubleshooting and help
========================

Reading files
-------------

The file is not recognised
   Name the type: ``tttrlib.TTTR("file.spc", "SPC-130")``. All names:
   ``tttrlib.TTTR.get_supported_container_names()``. If that fails too, the file is
   damaged or of a format tttrlib does not know.

A stream has no photons
   Check the path. With the type named, a missing file gives an empty stream and a
   warning; ``tttrlib.TTTR("file.spc")`` without the type raises an error.

A selection is empty
   ``data.get_used_routing_channels()`` lists the channels that occur in the file. Card
   and software number the detectors differently: PicoQuant T2 inputs start at 1, and
   Becker & Hickl routers add 8 for the second polarisation.

Lifetimes are wrong by a constant factor
   The file has no micro-time resolution, or a wrong one. Print
   ``data.header.micro_time_resolution``. Becker & Hickl files keep it in the ``.set``
   file next to the ``.spc``.

Analysis
--------

Bursts are at the wrong place in an E-S plot
   Plot the micro-time histogram with your excitation windows (:doc:`detector-setup`),
   or for microsecond alternation the folded macro times (:doc:`alex-alternation-fold`).

An image is empty, sheared or has a wrong size
   The markers are wrong, see :doc:`clsm-flim-guide`.

A fit gives a lifetime at its limit
   Compare the response function and the decay on one plot. They must have the same
   channel width and the same window.

Memory runs out
   Decays per pixel or per burst are large. Coarsen the micro times, stack the frames, or
   use :doc:`burst-pipeline`, which stores only the channels that contain photons.

Files for other programs
------------------------

Another program does not open the file
   Check that the format can hold the data (:doc:`file-formats`). Reading the file back
   with tttrlib shows whether anything was lost.

See more of what happens
------------------------

Set ``TTTRLIB_VERBOSE=1`` before you start Python and tttrlib reports every step
(:doc:`configuration`).

.. _bug_tracker:

Ask or report a bug
-------------------

* Questions: `Discord <https://discord.gg/ghP9QqWUaK>`__.
* Bugs and wishes: `GitHub issues <https://github.com/Fluorescence-Tools/tttrlib/issues>`__.

A report that can be solved quickly contains

#. a short script that shows the problem, with a test file or simulated photons,
#. what you expected and what you got, with the complete error message,
#. the output of ``python -c "import tttrlib; print(tttrlib.__version__)"``, the
   operating system and how you installed tttrlib.

A new file format
~~~~~~~~~~~~~~~~~

Open an issue with the name of the instrument, a small file and what it should contain:
number of photons, channels and clock. Then the reader can be tested. You can also add
one yourself without changing tttrlib: :doc:`plugins`.
