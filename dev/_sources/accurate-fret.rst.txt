.. _accurate_fret:

Accurate FRET efficiencies
==========================

Counting donor and acceptor photons gives a proximity ratio. It depends on filters,
detectors and lasers, so two instruments give two numbers for one molecule. Four
correction factors and the background turn it into a FRET efficiency :math:`E` that can
be compared and converted to a distance. tttrlib determines the factors from the
measurement itself, following Hellenkamp *et al.* [1]_.

You need the counts per burst:

.. list-table::
   :widths: 14 86

   * - ``i_dd``
     - donor photons after donor excitation,
   * - ``i_da``
     - acceptor photons after donor excitation,
   * - ``i_aa``
     - acceptor photons after acceptor excitation (PIE or ALEX).

:doc:`burst-pipeline` makes them: ``n_photons|green``, ``n_photons|red`` and
``n_photons|yellow``.

The corrections
---------------

.. math::

   F_{DD} &= I_{DD} - B_{DD}, \qquad F_{AA} = I_{AA} - B_{AA} \\
   F_{DA} &= I_{DA} - B_{DA} - \alpha F_{DD} - \delta F_{AA} \\
   E &= \frac{F_{DA}}{F_{DA} + \gamma F_{DD}} \\
   S &= \frac{\gamma F_{DD} + F_{DA}}{\gamma F_{DD} + F_{DA} + F_{AA} / \beta}

.. list-table::
   :header-rows: 1
   :widths: 10 45 45

   * - Factor
     - Corrects
     - Found from
   * - :math:`\alpha`
     - donor light in the acceptor channel
     - donor-only bursts, where :math:`E` must be 0
   * - :math:`\delta`
     - acceptor excited by the donor laser
     - acceptor-only bursts, where :math:`S` must be 0
   * - :math:`\gamma`
     - different quantum yields and detection efficiencies
     - FRET populations: :math:`S` must not depend on :math:`E`
   * - :math:`\beta`
     - different excitation of donor and acceptor
     - FRET populations: :math:`S` must be 0.5
   * - :math:`B`
     - background of each channel
     - you give it (counts per burst)

Calibrate
---------

The example simulates bursts with known factors. Replace the arrays by your own.

.. code-block:: python

   import numpy as np
   import tttrlib

   rng = np.random.default_rng(1)

   def simulate(n, E, S, gamma=0.8, beta=1.2, alpha=0.06, delta=0.10):
       size = rng.gamma(4.0, 30.0, n)
       f_dd = size * S * (1 - E) / gamma
       f_aa = size * (1 - S) * beta
       f_da = size * S * E + alpha * f_dd + delta * f_aa
       return rng.poisson(f_dd), rng.poisson(f_da), rng.poisson(f_aa)

   samples = [simulate(1500, 0.25, 0.5),     # two FRET populations
              simulate(1500, 0.75, 0.5),
              simulate(600, 0.0, 1.0),       # donor only
              simulate(400, 0.0, 0.0)]       # acceptor only
   i_dd, i_da, i_aa = (np.concatenate(c).astype(float) for c in zip(*samples))

   calibration = tttrlib.auto_calibrate(
       {"i_dd": i_dd, "i_da": i_da, "i_aa": i_aa},
       constants={"r0": 52.0},               # Foerster radius in Angstrom
       options={"n_bootstrap": 50},          # errors of the factors
   )
   print(tttrlib.calibration_report(calibration))

.. code-block:: text

   Automatic FRET calibration
   ==========================
     alpha  = 0.0588 ± 0.0009
     delta  = 0.0981 ± 0.0013
     gamma  = 0.7929 ± 0.0129
     beta   = 1.1977 ± 0.0111
     bursts: 600 donor-only, 389 acceptor-only, 2996 FRET in 2 population(s)
     stoichiometry cuts (mixture): 0.250 / 0.750
     ...
     population 0: n = 1500, E = 0.251 ± 0.004, R = 62.4 Å
     population 1: n = 1496, E = 0.751 ± 0.003, R = 43.2 Å

``auto_calibrate`` finds the donor-only, acceptor-only and FRET bursts by itself,
estimates the factors, corrects, and repeats this until nothing changes.
``calibration["estimated"]`` says which factors the data determined. A factor that is
``False`` there kept its start value. The acceptor-only bursts are chosen by their low
:math:`S`, and :math:`S` contains the photons that :math:`\delta` counts; the
calibration corrects :math:`\delta` for this choice.

One FRET population only
~~~~~~~~~~~~~~~~~~~~~~~~

:math:`\gamma` and :math:`\beta` come from a line through at least two FRET populations.
With one population, also give the donor lifetime ``tau_f`` (ns) per burst:
:math:`\gamma` then follows from the static FRET line. Prior knowledge from spectra and
filters goes into ``constants={"priors": {"gamma": (mean, sigma)}}``.

Apply
-----

.. code-block:: python

   result = tttrlib.accurate_fret(
       i_dd, i_da, i_aa,
       factors=calibration["factors"],
       uncertainties={**calibration["uncertainties"], "r0": 1.0},
       labels=calibration["split"]["fret_labels"],
   )
   E, S = result["E"], result["S"]           # per burst
   for population in result["populations"]:
       if population["label"] >= 0:          # -1: not in a FRET population
           print(population["E"], population["sigma_E"],
                 population["distance"], population["sigma_distance"])

``tttrlib.corrected_es`` applies the four equations alone, when you know the factors.

Errors and distances
--------------------

The uncertainty of the factors is a systematic error; it does not get smaller with more
bursts:

.. math::

   \frac{\partial E}{\partial \gamma} = -\frac{E (1 - E)}{\gamma}, \qquad
   \frac{\partial E}{\partial \alpha} = -\frac{(1 - E)^2}{\gamma}, \qquad
   \frac{\partial E}{\partial \delta} = -\frac{(1 - E)^2}{\gamma} \frac{F_{AA}}{F_{DD}}

``efficiency_uncertainty`` returns the three terms and their sum. The distance is

.. math::

   R = R_0 \left( \frac{1}{E} - 1 \right)^{1/6}

.. code-block:: python

   tttrlib.distance_from_efficiency(0.75, 52.0, sigma_efficiency=0.02, sigma_r0=1.0)

.. note::

   This is the distance that belongs to the mean efficiency,
   :math:`R_{\langle E \rangle}`. The dyes move on their linkers, so it is not the
   distance between the mean dye positions. Comparing with a structure needs a model of
   the linkers, for example the accessible volumes of IMP.bff.

Check it
--------

* Plot :math:`S` against :math:`E`. After correction all FRET populations lie at
  :math:`S = 0.5`, donor-only at :math:`E = 0` and acceptor-only at :math:`S = 0`.
* Plot :math:`E` against the donor lifetime. Static molecules lie on the static FRET
  line. A constant offset points to a wrong :math:`\gamma`; bursts to the right of the
  line are dynamic (:doc:`hmm-bva`).
* Select the bursts by all their photons, those after acceptor excitation included. A
  minimum number of photons after donor excitation keeps the bursts that have by chance many
  of them: in a simulation with at least 30 such photons per burst :math:`\gamma` came out
  1.4 % and :math:`\beta` 7.5 % off; the acceptor-only bursts are lost, and with them
  :math:`\delta`.
* Molecules that change between states must not enter the calibration of :math:`\gamma`.
* Take the background from a measurement of the buffer, or from the photons between the
  bursts.

Functions: :ref:`api_reference_fret`.

.. [1] B. Hellenkamp *et al.*, *Precision and accuracy of single-molecule FRET
   measurements -- a multi-laboratory benchmark study*, Nat. Methods **15**, 669--676
   (2018), :doi:`10.1038/s41592-018-0085-0`.
