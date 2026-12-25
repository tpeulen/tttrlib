.. _pda_guide:

Photon distribution analysis (PDA)
==================================

A histogram of proximity ratios is broad for two reasons: the few photons per molecule
(shot noise), and real differences between the molecules. PDA calculates the shot noise
exactly, so what remains is real. The theory is in :doc:`modules/pda`.

.. snippet-setup

   example_data("bh/bh_spc132_sm_dna/m000.spc", "m000.spc")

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
   Histogram of the total photon number: normalized, a start for ``pF``.
``windows``
   Start and stop index of the windows used, one after the other. The photons of window
   ``w`` are ``data[windows[2 * w]:windows[2 * w + 1]]``.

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

The probabilities of the channels come from your model. With three dyes the transfer
paths compete, so they are not three independent pairs.

Speed
-----

* Keep ``hist2d_nmax`` as small as the data allow; the time grows with its square.
* Use one ``Pda`` object for all steps of a fit.
* ``implementation=tttrlib.PDA_OPTIMIZED`` calculates several species in parallel. It
  gives the same result, except when ``pF[0]`` is practically zero: then it also accounts
  for several molecules at a time. Compare with ``PDA_DEFAULT`` once.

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
