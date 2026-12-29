.. _fcs_correlation_guide:

Correlation: FCS, FCCS and filtered FCS
=======================================

``Correlator`` computes the correlation function of two photon streams,

.. math::

   G(\tau) = \frac{\langle I_1(t)\, I_2(t + \tau) \rangle}
                  {\langle I_1 \rangle \langle I_2 \rangle},

directly from the arrival times, from nanoseconds to minutes. Without correlation
:math:`G = 1`. The sums and the normalisation of each method are in
:ref:`fcs_what_is_computed`; the use of correlation functions is in
:doc:`modules/correlation`.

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
       channels=([0], [8]),           # green VV with green VH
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

.. _fcs_what_is_computed:

What is computed
----------------

All methods work on two lists of photons. Stream 1 has the times :math:`t_i` and the
weights :math:`w_i`, stream 2 the times :math:`u_j` and the weights :math:`v_j`. Times are
whole numbers of clock ticks. With ``tttr=`` and ``channels=`` the times are the macro
times of the two channel lists and every weight is 1. One tick is then the macro-time
resolution :math:`\delta` (s), and ``x_axis`` is the lag in ticks times :math:`\delta`.
With ``set_events`` the ``x_axis`` stays in ticks.

Every method sums the products :math:`w_i v_j` of the photon pairs of a lag bin
:math:`k`. This sum is :math:`C_k` (``get_corr()``). Divided by the sum expected without
correlation it is :math:`G_k` (``correlation``). Below, a square bracket is 1 when its
condition holds and 0 otherwise, and :math:`\lfloor\,\rfloor` rounds down.

``wahl``
~~~~~~~~

The multiple-tau algorithm of Wahl et al. :cite:`Wahl2003` (:doi:`10.1364/OE.11.003583`).
The lag axis has the entry 0 and then ``n_casc`` cascades of ``n_bins`` bins. Bin
:math:`k = c\,n_\mathrm{bins} + m` is bin :math:`m = 1 \ldots n_\mathrm{bins}` of cascade
:math:`c = 0 \ldots n_\mathrm{casc} - 1`. In cascade :math:`c` every time is divided by
:math:`2^c` and rounded down. Photons that then have the same time become one photon
with the sum of their weights. The lag of the bin (ticks) and its sum are

.. math::

   x_k = 2^c\,(o_c + m), \qquad o_0 = 0, \quad
   o_c = \left\lfloor \frac{o_{c-1} + n_\mathrm{bins}}{2} \right\rfloor ,

.. math::

   C_k = \sum_{i,j} w_i\, v_j
         \left[ \left\lfloor \frac{u_j}{2^c} \right\rfloor
              - \left\lfloor \frac{t_i}{2^c} \right\rfloor = o_c + m \right] .

A bin of cascade :math:`c` is :math:`2^c` ticks wide and :math:`x_k` is its centre: the
bin takes the lags between :math:`x_k - 2^c` and :math:`x_k + 2^c`, the lags near
:math:`x_k` with the largest share. The axis is not the running sum of the bin widths.
For ``n_bins=17`` the second cascade is 18, 20, ..., 50 ticks and the third 52, 56, ...,
116 ticks. The last lag is close to :math:`n_\mathrm{bins}\, 2^{n_\mathrm{casc}}` ticks.
The curve is

.. math::

   G_k = \frac{C_k}{2^c \; \dfrac{W_1}{T_1} \; \dfrac{W_2}{T_2} \; (T - x_k)},
   \qquad W_1 = \sum_i w_i, \quad W_2 = \sum_j v_j .

:math:`T_1` is the time from the first to the last photon of stream 1 (ticks), :math:`T_2`
that of stream 2, and :math:`T` the longer of the two. :math:`W_1 / T_1` is the mean count
rate of stream 1 (per tick), :math:`2^c` the width of the bin (ticks) and
:math:`T - x_k` the time in which a pair with this lag can occur (ticks). The entry for
the lag 0 is 0.

.. code-block:: python

   t = data.macro_times[data.get_selection_by_channel([0])].astype(np.int64)
   u = data.macro_times[data.get_selection_by_channel([8])].astype(np.int64)
   k = np.arange(1, 17 * 25 + 1)                       # all bins but the lag 0
   x = np.asarray(lag)[k] / data.header.macro_time_resolution      # ticks
   T1, T2 = t[-1] - t[0], u[-1] - u[0]
   expected = 2.0 ** ((k - 1) // 17) * (len(t) / T1) * (len(u) / T2) * (max(T1, T2) - x)
   bool(np.allclose(np.asarray(correlator.get_corr())[k] / expected, np.asarray(g)[k]))   # True

``felekyan``
~~~~~~~~~~~~

The algorithm of Felekyan et al. :cite:`felekyan2005full` (:doi:`10.1063/1.1946088`). The
sums and the division are those of ``wahl``; the bins differ. The first
:math:`2\,n_\mathrm{bins}` lags are 1, 2, ..., :math:`2\,n_\mathrm{bins}` ticks, each one
tick wide. From block :math:`b = 2` on (bins :math:`b\,n_\mathrm{bins} + m`) a bin is
:math:`2^{b-1}` ticks wide:

.. math::

   x_k = 2^{b-1}\,(n_\mathrm{bins} + m), \qquad
   C_k = \sum_{i,j} w_i\, v_j
         \left[ \left\lfloor \frac{u_j}{2^{b-1}} \right\rfloor
              - \left\lfloor \frac{t_i}{2^{b-1}} \right\rfloor = n_\mathrm{bins} + m \right] .

In :math:`G_k` the width :math:`2^{b-1}` takes the place of :math:`2^c`. The axis ends at
:math:`n_\mathrm{bins}\, 2^{n_\mathrm{casc} - 1}` ticks, about half of the ``wahl`` axis.
The entry for the lag 0 is filled. In an autocorrelation it holds every photon paired
with itself, so leave it out of a fit.

``laurence``
~~~~~~~~~~~~

The pair counting of Laurence et al. :cite:`Laurence2006`. The times are not rounded.
Bin :math:`k` holds the pairs with a lag from :math:`x_k` up to, but not including,
:math:`x_{k+1}`:

.. math::

   C_k = \sum_{i,j} w_i\, v_j \left[ x_k \le u_j - t_i < x_{k+1} \right] ,
   \qquad
   G_k = \frac{C_k \, (S - \tau_k)}{n_k \; W_1(\tau_k) \; W_2(\tau_k)} .

:math:`S` is the time from the first photon of stream 1 to the last photon of stream 2
(ticks). :math:`n_k = \min(x_{k+1}, S + 1) - x_k` is the number of whole lags in the bin
and :math:`\tau_k = x_k + (n_k - 1)/2` their mean (ticks). :math:`W_1(\tau)` is the sum of
the weights of stream 1 up to the time :math:`\tau` before the last photon of stream 2,
and :math:`W_2(\tau)` the sum of the weights of stream 2 from the time :math:`\tau` after
the first photon of stream 1. So only photons that can have a partner at this lag count.
This is the symmetric normalisation of Schätzel et al. :cite:`schatzel1988photon` for
lags that are not short against the measurement. Laurence et al. write it for photon
pairs; the code adds the weights and the number of lags :math:`n_k` in the bin, and takes
all terms at the mean lag :math:`\tau_k`.

Without ``set_x_axis`` the lags :math:`x_k` are those of ``wahl``. ``x_axis`` holds the
lower edge :math:`x_k` of each bin, and the value belongs to :math:`\tau_k`: for wide bins
plot it there. The last entry of ``correlation`` is 0, because the last lag only closes
the last bin. A bin that starts at a lag of 0 or below is 0 too.

Lag times below one clock tick
------------------------------

With ``make_fine=True`` the micro times are used too. The curve then starts at the
micro-time resolution, for rotation, antibunching and fast quenching
(:doc:`auto_examples/correlation/plot_full_correlation`).

The time of a photon is then :math:`t = n \cdot \text{macro time} + \text{micro time}`,
with :math:`n` the number of micro-time channels of the file, and one tick is
:math:`\delta / n` (s). This is a true time when :math:`n` micro-time channels fill one
tick of the macro time, as they do when the macro time counts laser pulses.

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

``ffcs_correlation(files, ffcs, (a, b), channel_pairs=[(d1, d2)])`` computes the
:math:`G_k` of :ref:`fcs_what_is_computed`. Stream 1 has the photons of detector ``d1``
with the weights :math:`w_i = f_{a,\lfloor c_i / \text{binning} \rfloor}`, where
:math:`c_i` is the micro-time channel of the photon. Stream 2 has the photons of detector
``d2`` with the filter of species ``b``. A photon beyond the last filter bin has the
weight 0. Weights can be negative, so can :math:`G_k`.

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
