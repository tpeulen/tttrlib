.. _tac_linearization:

Linearizing micro times
=======================

The time-to-amplitude converter (TAC) of a counting card does not make all micro-time
channels equally wide. A wide channel collects more photons, so the decay gets ripples
that no model can fit. A **linearization table** per detector puts every photon at its
true time.

You need one reference measurement with the same TAC settings:

.. list-table::
   :header-rows: 1
   :widths: 36 64

   * - Reference
     - Use
   * - Uncorrelated light (room light, a lamp)
     - The best choice: every channel then collects photons in proportion to its width
       [1]_.
   * - A dye with one lifetime (Rhodamine 110)
     - For data without a light measurement. ``ReferenceDecayLinearization`` gets the
       widths from the decay itself.

Widths from a dye decay
-----------------------

After the instrument response, the decay of one dye is an exponential plus background.
What deviates from it is the width of the channels. The model for channel :math:`c` is

.. math::

   \mathrm{counts}_c \sim \mathrm{Poisson}\!\left[
      \Delta\, w_c \left( a\, e^{-t_c/\tau} + b \right) \right], \qquad
   w_c = S(t_c)\, d_c

:math:`\Delta` is the nominal and :math:`w_c` the relative width, :math:`d_c` the fast
channel-to-channel part and :math:`S` a slow trend. The channels before the pulse hold the
tail of the previous pulse. They separate the slow trend from the lifetime, so use them
whenever the TAC window has some.

.. code-block:: python

   import numpy as np
   import tttrlib

   # a simulated dye: 4 ns, laser period 13.6 ns, 3341 channels of 4.07 ps
   n, width, period, tau = 3341, 4.07e-3, 13.6, 4.0      # ns
   channels = np.arange(n)
   true_widths = 1 + 0.08 * np.sin(2 * np.pi * channels / 37)
   true_widths /= true_widths.mean()

   time = np.cumsum(true_widths) * width
   decay = np.exp(-((time - 3.0) % period) / tau) + 0.01
   rng = np.random.default_rng(1)
   counts = rng.poisson(decay * true_widths * 3e4).astype(float)

   peak = int(np.argmax(counts))
   lin = tttrlib.ReferenceDecayLinearization(n, width, period)
   lin.add_decay(0, counts,                 # routing channel 0
                 peak + 150, n - 5,         # after the response
                 5, peak - 150)             # before the pulse
   lin.compute()

   widths = np.array(lin.get_widths(0))
   errors = np.array(lin.get_width_errors(0))
   lin.get_lifetime()                       # a by-product, close to 4 ns

Add one decay per detector; all of them share the lifetime. ``add_flat`` adds a
measurement with uncorrelated light, dark counts or buffer to the same fit.

Apply the table
---------------

.. code-block:: python

   n_bins = 4096                                      # one laser period
   table = lin.get_time_lut(0, n_bins)

   micro = rng.choice(n, size=50_000, p=counts / counts.sum())
   data = tttrlib.TTTR(np.arange(50_000, dtype=np.uint64), micro.astype(np.uint16),
                       np.zeros(50_000, np.int8), np.zeros(50_000, np.int8))

   data.apply_channel_luts({0: table})                # {routing channel: table}
   data.apply_luts_and_shifts(seed=1)                 # changes data.micro_times

   new_width = period / n_bins                        # ns per channel from now on

The second call moves the photons. It distributes the photons of a wide channel randomly
over the true time the channel covers, so the result depends on the seed; pass one to get
the same photons again.

.. warning::

   Apply the table **once**, and to every measurement of a data set: sample, response
   function and background. Afterwards the channel width is ``period / n_bins``, not the
   value in the header.

Check it
--------

* Linearize the reference itself. The residuals of a single-exponential fit must be free
  of ripples.
* Linearize a second reference from the same day that was not used for the table.
* Values of :math:`S` far from 1 at the ends of the range mean that the TAC widens
  there. Cut the range with ``set_range`` or free the edges with ``set_free_edges``.

:doc:`auto_examples/single_molecule/plot_reference_decay_linearization` shows the method
on a TAC with missing channels. Functions: :ref:`api_reference_core`.

.. [1] S. Felekyan *et al.*, *Full correlation from picoseconds to seconds by
   time-resolved and time-correlated single photon detection*, Rev. Sci. Instrum.
   **76**, 083104 (2005), :doi:`10.1063/1.1946088`.
