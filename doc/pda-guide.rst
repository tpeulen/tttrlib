.. _pda_guide:

Photon distribution analysis (PDA)
==================================

A histogram of proximity ratios is broad for two reasons: the few photons per molecule
(shot noise), and real differences between the molecules. PDA calculates the shot noise
exactly, so what remains is real. The theory is in :doc:`modules/pda`.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

What is calculated
------------------

A time window holds :math:`S_1` photons in channel 1 and :math:`S_2` photons in channel 2.
Each number is fluorescence plus background. ``Pda`` calculates the probability of every
pair :math:`(S_1, S_2)`:

.. math::

   P(S_1, S_2) = \sum_{F_1 = 0}^{S_1} \sum_{F_2 = 0}^{S_2}
       P(F_1 + F_2) \left[ \sum_j a_j \binom{F_1 + F_2}{F_1}\, p_j^{F_1} (1 - p_j)^{F_2} \right]
       \mathrm{Pois}(S_1 - F_1; \langle B_1 \rangle)\,
       \mathrm{Pois}(S_2 - F_2; \langle B_2 \rangle)

.. list-table::
   :widths: 28 72

   * - :math:`F_1`, :math:`F_2` (photons)
     - Fluorescence photons in channel 1 and 2. The rest, :math:`S_1 - F_1` and
       :math:`S_2 - F_2`, is background.
   * - :math:`P(F)`
     - ``pF``: distribution of the number of fluorescence photons :math:`F = F_1 + F_2`
       in a time window
   * - :math:`a_j`, :math:`p_j`
     - Species :math:`j`: its amplitude, and the probability that one of its fluorescence
       photons is registered in channel 1
   * - :math:`\langle B_1 \rangle`, :math:`\langle B_2 \rangle` (photons)
     - ``background_ch1``, ``background_ch2``: mean number of background photons in a time
       window
   * - :math:`\mathrm{Pois}(k; \lambda)`
     - Poisson distribution, :math:`\lambda^k e^{-\lambda} / k!`

The term in square brackets is a binomial distribution: every fluorescence photon of
species :math:`j` goes to channel 1 with the probability :math:`p_j`. All species have the
same :math:`P(F)`. In a FRET experiment :math:`p_j` follows from the FRET efficiency
(:doc:`modules/pda`); the library takes :math:`p_j` as it is given.

The histogram that is compared with the measurement is a projection. Bin :math:`k` is the
sum of all elements whose value :math:`f(S_1, S_2)`, for example the proximity ratio,
falls into the bin:

.. math::

   y_k = \sum_{f(S_1, S_2)\, \in\, \mathrm{bin}\ k} P(S_1, S_2),
   \qquad N_{min} \le S_1 + S_2 \le N_{max}

:math:`N_{min}` and :math:`N_{max}` (photons) are ``hist2d_nmin`` and ``hist2d_nmax``.
Elements with more than :math:`N_{max}` photons are 0. The library normalises neither
the matrix nor the histogram: both have the unit of ``pF``.

The method is from Antonik et al. :cite:`antonik2006separating`
(`doi:10.1021/jp057257+ <https://doi.org/10.1021/jp057257+>`__) and Kalinin et al.
:cite:`kalinin2007probability`
(`doi:10.1021/jp072293p <https://doi.org/10.1021/jp072293p>`__).
:ref:`pda_what_is_computed` gives the bins, the time windows, the likelihood of single
bursts and the differences from the publications.

The model
---------

.. code-block:: python

   import numpy as np
   import tttrlib

   n_max, n_min = 80, 20                        # photons per time window
   p_f = np.exp(-0.5 * ((np.arange(n_max + 1) - 40) / 10.0) ** 2)
   p_f /= p_f.sum()                             # distribution of the photon number

   pda = tttrlib.Pda(
       hist2d_nmax=n_max, hist2d_nmin=n_min,
       pF=p_f,
       background_ch1=1.5, background_ch2=0.8,  # mean counts per window
   )
   pda.append(0.6, 0.35)                        # species: amplitude, probability of channel 1
   pda.append(0.4, 0.75)

   matrix = pda.s1s2                            # probability of (channel 1, channel 2)

``pF`` needs ``hist2d_nmax + 1`` values. It is the distribution of the *fluorescence*
photons; with little background the measured distribution of all photons is a good
approximation.

.. _pda_index_convention:

.. warning::

   The **row** of every matrix is channel 1, the **column** is channel 2:
   ``matrix[n1, n2]``. A transposed matrix gives a mirrored histogram that fits just as
   well, with :math:`1 - p` instead of :math:`p`.

The histogram you compare with is a projection of the matrix:

.. code-block:: python

   pda.histogram_function = lambda n1, n2: n2 / max(1, n1 + n2)     # proximity ratio
   x, y = pda.get_1dhistogram(x_min=0.0, x_max=1.0, n_bins=41, log_x=False)

The experiment
--------------

.. code-block:: python

   data = tttrlib.TTTR("m000.spc")
   s1s2, p_s, windows = tttrlib.Pda.compute_experimental_histograms(
       tttr_data=data,
       channels_1=[0, 8],                       # green detectors
       channels_2=[1, 9],                       # red detectors
       minimum_number_of_photons=n_min,
       maximum_number_of_photons=n_max,
       minimum_time_window_length=1.0e-3,       # seconds
   )
   x, measured = pda.get_1dhistogram(
       s1s2=s1s2.flatten(), x_min=0.0, x_max=1.0, n_bins=41, log_x=False)

``s1s2``
   Number of windows with ``n1`` photons in channel 1 and ``n2`` in channel 2.
``p_s``
   Number of windows with ``n`` photons in both channels together, for ``n`` from 0 to
   ``maximum_number_of_photons``. Divided by its sum it is a start for ``pF``.
``windows``
   Start and stop index of the windows used, one after the other. The photons of window
   ``w`` are ``data[windows[2 * w]:windows[2 * w + 1]]``.

A window starts at an event and ends before the first event that is at least
``minimum_time_window_length`` (seconds) later. The next window starts there, so the
windows are not on a fixed time grid.

``s1s2`` and ``measured`` are numbers of windows, the model is in the unit of ``pF``.
Scale the model before you compare the two:

.. code-block:: python

   model = y * measured.sum() / y.sum()

With ``skip_zero_photon=True`` (the default of ``get_1dhistogram``) windows without a
photon in one of the two channels are left out, in the model and in the measurement.

For pulsed interleaved excitation, select the photons after donor excitation first
(:doc:`detector-setup`).

Fit
---

The histogram of a mixture is the sum of the histograms of its species. If only the
amplitudes change, calculate the species once:

.. code-block:: python

   x, rows = pda.get_1dhistogram_per_species(
       x_min=0.0, x_max=1.0, n_bins=41, log_x=False)        # one row per species
   y = np.array([0.6, 0.4]) @ rows                          # the histogram of the mixture

Calculate the rows again when a probability, ``pF`` or the background changes. A complete
fit is in :doc:`auto_examples/single_molecule/plot_single_molecule_pda_1`.

If the fitted peaks are narrower than the measured ones, the molecules differ or change
within a window. Compare window lengths of 1, 2 and 3 ms: a histogram that changes shows
dynamics.

Three and more channels
-----------------------

``PdaBurstLikelihood`` calculates the likelihood of every burst itself, without a
histogram, for any number of detection channels:

.. code-block:: python

   counts = np.array([[12, 9, 4], [20, 3, 7]], dtype=np.int32)   # bursts x channels
   likelihood = tttrlib.PdaBurstLikelihood(
       counts,
       [1.5, 1.0, 0.8],                         # mean background counts per channel
       p_f,                                     # may be left out
   )
   per_burst = likelihood.log_likelihood(np.array([0.45, 0.35, 0.20]))

   grid = np.array([[0.45, 0.35, 0.20], [0.6, 0.2, 0.2]])
   likelihood.total_log_likelihood(grid)        # one value per row, summed over the bursts

The likelihood of a burst is a sum over all numbers of background photons in the
channels: a Poisson distribution for the background of each channel, times a multinomial
distribution for the fluorescence photons (formula: :ref:`pda_what_is_computed`). The mean
background is one value per channel for all bursts, so use bursts or time windows of
similar length.

The probabilities of the channels come from your model. With three dyes the transfer
paths compete, so they are not three independent pairs.
``tttrlib.transfer_matrix_3c`` and ``tttrlib.channel_probabilities_3c`` calculate them
from distances (:ref:`pda_what_is_computed`).

Speed
-----

* Keep ``hist2d_nmax`` as small as the data allow; the time grows with its square.
* Use one ``Pda`` object for all steps of a fit.
* ``implementation=tttrlib.PDA_OPTIMIZED`` calculates several species in parallel. It
  gives the same matrix as ``PDA_DEFAULT``, except when ``pF[0]`` is above 0 and below
  1e-15. Then it calculates the model for two or more molecules at a time, with two or
  more times the photons of ``pF`` (:ref:`pda_what_is_computed`). A Poisson distribution
  with a mean above 34.5 photons is such a ``pF``. Set ``pF[0] = 0`` to get the same
  matrix as with ``PDA_DEFAULT``.

Report
------

A PDA result can be compared only with the photon limits, the window length, the
background, the source of ``pF``, and amplitude and probability of every species. Say
whether the probability is a proximity ratio or a corrected efficiency
(:doc:`accurate-fret`).

Examples
--------

* :doc:`auto_examples/single_molecule/plot_pda_synthetic`
* :doc:`auto_examples/single_molecule/plot_single_molecule_pda_1`
* :doc:`auto_examples/single_molecule/plot_single_molecule_pda_2`

Functions: :ref:`api_reference_pda`.
