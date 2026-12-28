.. _fcs_correlation_guide:

Correlation: FCS, FCCS and filtered FCS
=======================================

``Correlator`` computes the correlation function of two photon streams,

.. math::

   G(\tau) = \frac{\langle I_1(t)\, I_2(t + \tau) \rangle}
                  {\langle I_1 \rangle \langle I_2 \rangle},

directly from the arrival times, from nanoseconds to minutes. Without correlation
:math:`G = 1`. The theory and references are in :doc:`modules/correlation`.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

A correlation curve
-------------------

.. code-block:: python

   import numpy as np
   import tttrlib

   data = tttrlib.TTTR("m000.spc")
   correlator = tttrlib.Correlator(
       tttr=data,
       channels=([0], [8]),           # green parallel with green perpendicular
       n_bins=17, n_casc=25,
   )
   lag = correlator.x_axis            # seconds
   g = correlator.correlation         # normalized

The same channel list twice gives an autocorrelation. Two detectors behind a beam
splitter are better for short lag times: a single detector is dead for some time after
each photon and also produces afterpulses.

``n_bins`` lag times lie between two steps, then the spacing doubles, ``n_casc`` times.
More cascades reach longer lag times.

.. list-table:: Methods (``method="..."``)
   :header-rows: 1
   :widths: 18 82

   * - Name
     - Use
   * - ``wahl``
     - The default, fast for all lag times
   * - ``felekyan``
     - A second algorithm; its lag axis has a finer spacing and ends at half the time
   * - ``laurence``
     - Counts photon pairs in every bin; for a lag axis of your own
       (``correlator.set_x_axis([1, 2, 5, 10])``, in clock ticks). Bin k holds the
       lags from entry k up to the next entry; the last entry closes the last bin

Lag times below one clock tick
------------------------------

With ``make_fine=True`` the micro times are used too. The curve then starts at the
micro-time resolution, for rotation, antibunching and fast quenching
(:doc:`auto_examples/correlation/plot_full_correlation`).

Only some of the photons
------------------------

Select the photons first, for example those after the prompt laser pulse:

.. code-block:: python

   gated = data[tttrlib.micro_time_mask(data.micro_times, [(0, 2048)]).nonzero()[0]]
   prompt = tttrlib.Correlator(tttr=gated, channels=([0, 8], [1, 9]), n_bins=17, n_casc=25)

Photons may also have weights. This is the general form, with arrays in clock ticks:

.. code-block:: python

   green = data.get_selection_by_channel([0, 8])
   red = data.get_selection_by_channel([1, 9])

   weighted = tttrlib.Correlator(n_bins=17, n_casc=25)
   weighted.set_events(data.macro_times[green], np.ones(len(green)),
                       data.macro_times[red], np.ones(len(red)))
   lag_ticks, g_gr = weighted.x_axis, weighted.correlation
   lag_seconds = lag_ticks * data.header.macro_time_resolution

Errors
------

Cut the measurement into pieces, correlate each, and take the standard error of the
curves. The pieces also show drift, aggregates and bleaching.

.. code-block:: python

   curves = []
   for part in np.array_split(np.arange(len(data)), 5):
       c = tttrlib.Correlator(tttr=data[part], channels=([0], [8]), n_bins=17, n_casc=20)
       curves.append(c.correlation)
   mean = np.mean(curves, axis=0)
   error = np.std(curves, axis=0, ddof=1) / np.sqrt(len(curves))

The last lag times need pieces that are much longer than the lag
(:doc:`auto_examples/correlation/plot_estimate_noise`).

Filtered FCS
------------

Two species in one sample with different decays can be correlated separately [1]_. Every
photon gets a weight for each species that depends on its micro time. The filters follow
from the decay pattern :math:`p_{ij}` of species :math:`i` in channel :math:`j` and the
total decay :math:`I_j`:

.. math::

   f = \left[ p \, \mathrm{diag}(I)^{-1} p^{\mathsf T} \right]^{-1}
       p \, \mathrm{diag}(I)^{-1}

.. code-block:: python

   n, binning = 128, 16                                 # bins of 16 micro-time channels
   t = np.arange(n) * binning * 3.296e-3                # ns
   photons = data[green]
   total = np.bincount(photons.micro_times // binning, minlength=256)[:n] + 1.0

   # patterns of the two species, here two exponentials after the pulse maximum
   after = np.clip(t - t[np.argmax(total)], 0, None)
   p = np.array([np.exp(-after / 0.6), np.exp(-after / 4.0)]) * (t >= t[np.argmax(total)])
   p /= p.sum(axis=1, keepdims=True)

   weighted_p = p / total
   filters = np.linalg.solve(weighted_p @ p.T, weighted_p)

   ffcs = tttrlib.FfcsFilter(["short", "long"], {0: filters, 8: filters},
                             micro_time_binning=binning,
                             patterns={0: p / 2, 8: p / 2})    # normalized over all detectors
   ffcs.identity_check()                                # the unit matrix
   lag, g = tttrlib.ffcs_correlation([data], ffcs, (0, 1), channel_pairs=[(0, 8)])
   ffcs.save("dna.ffcs.json")

``(0, 0)`` is the autocorrelation of the first species and ``(0, 1)`` the
cross-correlation, which rises where the species interconvert. Use measured patterns of
the pure species when you have them, one per detector. The filters are only as good as
the patterns.

Lifetimes that change: 2D-FDC
-----------------------------

Two-dimensional fluorescence decay correlation shows which lifetime follows which after
a waiting time (:doc:`auto_examples/correlation/plot_fdc_2d`).

Check it
--------

* At long lag times the curve goes to 1.
* The count rate over time has no steps and no trend.
* A peak at the lag times of the detector dead time and below a few microseconds in an
  autocorrelation is afterpulsing. It is absent in the cross-correlation.

Correlate during the measurement: :doc:`live-analysis`. Correlate images:
:doc:`auto_examples/image_correlation/index`.

Examples
--------

* :doc:`auto_examples/correlation/index`

Functions: :ref:`api_reference_fcs`.

.. [1] S. Felekyan, S. Kalinin, H. Sanabria, A. Valeri, C. A. M. Seidel, *Filtered FCS:
   species auto- and cross-correlation functions highlight binding and dynamics in
   biomolecules*, ChemPhysChem **13**, 1036--1053 (2012), :doi:`10.1002/cphc.201100897`.
