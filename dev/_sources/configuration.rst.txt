.. _configuration:

Configuration
=============

tttrlib reads these environment variables. Set them before Python starts; most are
read once. A switch is off for ``0``, ``false``, ``no`` and ``off``.

.. list-table::
   :header-rows: 1
   :widths: 30 16 54

   * - Variable
     - Default
     - Meaning
   * - ``TTTRLIB_VERBOSE``
     - off
     - Print what readers and algorithms do to the standard error stream. Include
       this output when you report a problem with a file.
   * - ``TTTRLIB_NUM_THREADS``
     - all cores
     - Number of threads; ``OMP_NUM_THREADS`` is used when it is not set. Hidden Markov
       models and the burst variance do not read either: they use all cores.
   * - ``TTTRLIB_USE_OPENMP``
     - on
     - Use several threads at all.
   * - ``TTTRLIB_USE_AVX``, ``TTTRLIB_USE_FMA``, ``TTTRLIB_USE_NEON``
     - on
     - Use the vector instructions of the processor. They are detected at run time;
       switch them off to compare with the plain code.
   * - ``TTTR_COMPRESS_ON_READ``
     - on
     - Keep the macro times of a file compressed in memory.
   * - ``TTTR_RNG_SEED``
     - ``20260731``
     - Seed of the random numbers (simulator, bootstrap). ``0`` takes the clock.
   * - ``TTTR_RNG_ENGINE``
     - ``philox``
     - Random number generator: ``philox``, ``pcg``, ``splitmix64`` or ``mt19937``.
   * - ``TTTR_RND_SEED``
     - ``0``
     - Seed of the micro-time randomisation in ``TTTR.apply_channel_luts``.
   * - ``TTTRLIB_PLUGIN_PATH``, ``TTTRLIB_PLUGINS``
     - unset
     - Where plugins are, and which may load (:doc:`plugins`).

.. code-block:: bash

   export TTTRLIB_VERBOSE=1          # Linux, macOS
   set TTTRLIB_VERBOSE=1             # Windows, cmd
   $env:TTTRLIB_VERBOSE = "1"        # Windows, PowerShell
