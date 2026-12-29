.. _burst_pipeline:

Burst tables: the pipeline and the photon-wise fit
==================================================

``BurstPipeline`` goes from a photon stream to a table of bursts in one pass: it
searches the bursts, counts the photons of every detector and window in them,
collects their decays and, if you ask for it, fits these. ``PhotonMLE`` estimates
lifetime and rotational correlation time of a burst from its single photons.

Use :doc:`burst-analysis` to choose and compare search algorithms, and this page when
the search is settled and you want the numbers.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

A burst table
-------------

The configuration is JSON. Ranges are half-open micro-time channels ``[lo, hi)``.

.. code-block:: python

   import json
   import tttrlib

   data = tttrlib.TTTR("m000.spc")

   config = {
       "detectors": [
           {"name": "green", "chs": [0, 8], "gates": [[0, 2048]]},
           {"name": "red", "chs": [1, 9], "gates": [[0, 2048]]},
           {"name": "yellow", "chs": [1, 9], "gates": [[2048, 4096]]},
       ],
       # at least L photons; m consecutive photons within T seconds
       "search": {"algorithm": "sliding_window", "scope": "all",
                  "parameters": {"L": 30, "m": 10, "T": 5e-4}},
       "selection": {"min_photons": 30},
       "decays": {"binning": 4},
   }

   pipeline = tttrlib.BurstPipeline(json.dumps(config))
   result = pipeline.run(data)
   table = result.columns()              # {name: NumPy array}, one row per burst

   n_green = table["n_photons|green"]
   n_red = table["n_photons|red"]
   proximity_ratio = n_red / (n_green + n_red)

``green`` and ``red`` are donor and acceptor after the donor pulse, ``yellow`` is the
acceptor after its own pulse. :doc:`accurate-fret` turns the three into a FRET
efficiency.

Columns
~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 34 66

   * - Column
     - Content
   * - ``first_photon``, ``last_photon``
     - Photon indices, both inclusive.
   * - ``n_photons``
     - Photons in the burst.
   * - ``duration_ms``, ``mean_macro_time_ms``
     - Duration, and the midpoint of the first and the last photon.
   * - ``count_rate_khz``
     - Photons per millisecond.
   * - ``confidence_sigma``
     - How far the burst stands out of the background, in standard deviations.
   * - ``n_photons|green``, ``duration_ms|green``, ...
     - The same for the photons of one detector.
   * - ``mean_micro_time_ns|green``
     - Mean micro time of the detector's photons, from TAC channel 0.

With ``windows`` in the configuration there are also streams like ``prompt@green``.

.. note::

   A stream without photons in a burst has ``n_photons`` 0 and **-1** in its other
   columns. Remove these rows before you average.

Decays
~~~~~~

Decays are stored sparsely, one matrix per group of routing channels. A burst of 50
photons takes at most 50 entries, not 4096.

.. code-block:: python

   start, bins, counts = result.decays(0)       # CSR arrays of channel group 0
   total = result.decay_sum(0)                  # all bursts together
   first_ten = result.dense_decays(0, range(10))

The first half of a decay is the parallel and the second half the perpendicular
polarisation. ``result.outside_histogram()`` is the micro-time histogram of the photons
between the bursts, a measured background pattern.

Fits
~~~~

``pipeline.fit(result, json.dumps({"fits": [...]}))`` fits the decays in place with a
model of :doc:`fit-guide` and adds columns ``fit|<detector>|...``. The column
``fit|<detector>|reason`` says why a burst has no result:

.. list-table::
   :header-rows: 1
   :widths: 12 88

   * - Code
     - Meaning
   * - 0
     - Accepted.
   * - 1
     - Too few photons.
   * - 2
     - The fit did not converge.
   * - 3
     - A result is not a finite number.
   * - 4
     - Lifetime at or below half a bin.
   * - 5
     - Lifetime longer than the fit window.
   * - 6
     - Background fraction at its limit.

Photon-wise lifetimes: PhotonMLE
--------------------------------

A histogram of 50 photons over 4096 channels is mostly empty. ``PhotonMLE`` uses the
photons themselves. The probability of a photon in polarisation :math:`p` and
micro-time interval :math:`[a, b)` is

.. math::

   P = (1 - \gamma - \sigma) \frac{F_p(a, b)}{Z_F}
       + \gamma \frac{B_p(a, b)}{Z_B} + \sigma \frac{S_p(a, b)}{Z_S}

with the fluorescence

.. math::

   F_{VV} &= \mathrm{IRF}_{VV} \otimes
      \left[ e^{-t/\tau} + r_0 (2 - 3 l_1)\, e^{-t/\tau - t/\rho} \right] \\
   F_{VH} &= \mathrm{IRF}_{VH} \otimes
      \left[ e^{-t/\tau} - r_0 (1 - 3 l_2)\, e^{-t/\tau - t/\rho} \right] / G

Here :math:`\tau` is the lifetime, :math:`\rho` the rotational correlation time,
:math:`r_0` the fundamental anisotropy, :math:`\gamma` the background fraction,
:math:`\sigma` the scatter fraction, :math:`B` the background pattern and :math:`S` the
instrument response function (IRF) as the shape of scattered light. The :math:`Z` are the
sums over the fit window, so the probabilities add up to one.

.. code-block:: python

   import numpy as np

   n_bins, dt, period = 256, 0.05, 12.8              # ns
   t = (np.arange(n_bins) + 0.5) * dt
   irf = np.exp(-0.5 * ((t - 1.0) / 0.1) ** 2)       # your measured IRF goes here

   # 200 simulated bursts of 60 photons: tau 1.5 ns, rho 0.8 ns, r0 0.38
   tau, rho, r0 = 1.5, 0.8, 0.38
   lag = t[:, None] - t[None, :]
   k = np.where(lag >= 0, np.exp(-lag.clip(0) / tau), 0)
   a = np.exp(-lag.clip(0) / rho)
   p = np.concatenate([(k * (1 + 2 * r0 * a)) @ irf, (k * (1 - r0 * a)) @ irf])
   photons = np.random.default_rng(0).choice(2 * n_bins, size=200 * 60, p=p / p.sum())

   micro = (photons % n_bins).astype(np.int32)         # micro time
   polarisation = (photons // n_bins).astype(np.int8)  # 0 parallel, 1 perpendicular
   offsets = np.arange(0, 200 * 60 + 1, 60)            # where each burst starts

   model = tttrlib.PhotonMLE(json.dumps({
       "dt": dt, "period": period, "irf": np.concatenate([irf, irf]).tolist(),
       "g": 1.0, "l1": 0.0, "l2": 0.0,
       "x0": [3.0, 0.0, 0.38, 1.0],                    # tau, gamma, r0, rho
       "link": [0, -1, -1, 0],                         # -1 keeps a value fixed
       "min_photons": 20,
   }))
   fits = model.fit_photons(micro, polarisation, offsets).columns()

   ok = fits["reason"] == 0
   np.median(fits["tau"][ok]), np.median(fits["rho"][ok])

For the bursts of a file use ``model.fit_tttr(data, first, last)`` with the
configuration key ``channels`` (the routing channels of the detectors VV and VH in turn), or
``model.fit_csr`` with the decays of the pipeline.

Background
~~~~~~~~~~

The background fraction :math:`\gamma` and the lifetime are hard to tell apart when the
background pattern looks like fluorescence. If you know the background rate, use it:

``"background_rate_khz"``
   Background counts per millisecond in the fit windows. It sets the start value.

``"background_count_prior": true``
   Also adds it to the likelihood: the :math:`\gamma N` background photons of a burst
   are Poisson distributed around rate times duration (soft BIFL). It needs the duration
   of every burst, which ``fit_tttr`` takes from the photons.

.. warning::

   Leave :math:`\gamma` free **without** this prior only when the background pattern
   differs clearly from the decay. Otherwise :math:`\gamma` comes out too large, and
   with it the scatter-corrected anisotropy ``r_scatter``.

Results
~~~~~~~

``tau``, ``rho``, ``gamma``, ``r0`` and ``sigma``; the anisotropies ``r`` (model),
``r_scatter`` (counts, background corrected) and ``r_experimental`` (raw counts);
``two_istar`` (goodness of fit); ``n_vv`` and ``n_vh`` (photons per polarisation); and
``reason`` with the codes above.

Check it
--------

* ``result.stats()`` says how many photons and bursts were seen and kept.
* Plot the lifetime against the anisotropy: the bursts of one species follow the Perrin
  equation :math:`r = r_0 / (1 + \tau / \rho)`.
* Fit a dye with a known lifetime first. A wrong IRF shows up there.

See also :doc:`detector-setup`, :doc:`live-analysis` and :ref:`api_reference_burst`.
